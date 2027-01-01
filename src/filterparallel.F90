! MPI ownership by contiguous latitude bands. Input fields are replicated.
module filterparallel
    use kinds
    use mpiwrapper
    use gridModule
    use fields
    use configurationMod
    use direct_filter
    implicit none
    integer :: num_filterlengths
    real(real_kind), allocatable :: arr_filterlengths(:)
    integer, allocatable :: arr_numcols_inallprocs(:), arr_startcolindex_inallprocs(:)
    logical, private :: periodic,top_hat,legacy
    real(real_kind), allocatable :: center_width_km(:),corner_width_km(:)
    real(real_kind), private :: dlon
    real(real_kind), parameter, private :: pi_filter=acos(-1.0_real_kind)
contains
    subroutine init_filtering()
        ! The complete namelist, including lengths, has already been broadcast.
        num_filterlengths=config%nfilter
        if (num_filterlengths<1) error stop 'Filtering needs at least one diameter'
        arr_filterlengths=config%list_filterLength
        if (.not.all(arr_filterlengths>0)) error stop 'Filter diameters must be positive (km)'
        periodic=config%domain_type=='global'
        top_hat=config%filter_kernel=='top_hat'
        legacy=config%filter_transition=='legacy'
        if (periodic) then
            dlon=2*pi_filter/nxu
        else
            dlon=(grid_lon(nxu,1)-grid_lon(1,1))/(nxu-1)
        endif
        call init_transition()
    end subroutine

    subroutine init_transition()
        ! The full solver metrics have already been broadcast. Derive widths
        ! before partitioning rows, so they are independent of MPI ownership.
        real(real_kind) :: width,dx
        integer :: j
        allocate(center_width_km(nyu),corner_width_km(nyu-1))
        center_width_km=0
        corner_width_km=0
        if (top_hat) return
        select case (config%filter_transition)
        case ('auto')
            ! Finest local coarser-axis spacing: polar convergence of dx
            ! alone must not collapse the transition on the entire sphere.
            width=config%transition_factor*minval(max(grid_dx,grid_dy))/1000
        case ('minimum')
            ! Ignore the artificial nonzero dx used by the solver at poles.
            dx=minval(grid_dx,mask=abs(grid_lat)<pi_filter/2-64*epsilon(pi_filter))
            width=config%transition_factor*min(dx,minval(grid_dy))/1000
        case ('fixed')
            width=config%transition_km
        case ('legacy')
            width=10
        case ('latitude')
            do j=1,nyu
                center_width_km(j)=latitude_width(grid_lat(1,j))
            enddo
            do j=1,nyu-1
                corner_width_km(j)=latitude_width((grid_lat(1,j)+grid_lat(1,j+1))/2)
            enddo
        case default
            error stop 'Unknown filter transition'
        end select
        if (config%filter_transition/='latitude') then
            center_width_km=width
            corner_width_km=width
        endif
        if (any(center_width_km<=0).or.any(corner_width_km<=0)) error stop 'Invalid grid transition width'
        if (taskid==MASTER.and.config%verbose) then
            print *, 'Tanh transition: ',trim(config%filter_transition), &
                     ' center min/max km:',minval(center_width_km),maxval(center_width_km)
        endif
    contains
        real(real_kind) function latitude_width(lat)
            real(real_kind), intent(in) :: lat
            real(real_kind) :: zonal,meridional
            ! RMS of physical spacings, using the solver's uniform dlat.
            zonal=radius*dlon*cos(lat)
            meridional=grid_dy(1,1)
            latitude_width=config%transition_factor*sqrt((zonal**2+meridional**2)/2)/1000
        end function
    end subroutine

    subroutine dividework()
        real(real_kind) :: work(nyu),total,done
        integer :: p,j
        allocate(arr_numcols_inallprocs(numtasks),arr_startcolindex_inallprocs(numtasks))
        work=row_costs(grid_lat(1,:),nxu,dlon,arr_filterlengths,center_width_km,legacy)
        total=sum(work)
        done=0
        j=1
        do p=1,numtasks
            arr_startcolindex_inallprocs(p)=j
            do while (j<=nyu)
                if (p<numtasks.and.done+0.5_real_kind*work(j)>total*p/numtasks) exit
                done=done+work(j)
                j=j+1
            enddo
            arr_numcols_inallprocs(p)=j-arr_startcolindex_inallprocs(p)
        enddo
    end subroutine

    subroutine deallocate_filtervars()
        if (allocated(arr_filterlengths)) deallocate(arr_filterlengths)
        if (allocated(center_width_km)) deallocate(center_width_km,corner_width_km)
        if (allocated(arr_numcols_inallprocs)) deallocate(arr_numcols_inallprocs,arr_startcolindex_inallprocs)
    end subroutine

    subroutine filter_allvars()
        real(real_kind), allocatable :: area(:,:),xq(:,:),yq(:,:)
        real(real_kind) :: south(nxu),north(nxu)
        integer :: m,n,j
        logical :: staggered,regular
        staggered=config%output_grid=='C'.and.(num_vector2D_fields+num_vector3D_fields>0)
        area=grid_cell_area
        if (periodic) then
            ! The outer edges of a global grid are the poles. This covers
            ! both pole-inclusive centers and half-step V faces read as scalars.
            south=-1
            do j=1,nyu
                if (j<nyu) then
                    north=sin((grid_lat(:,j)+grid_lat(:,j+1))/2)
                else
                    north=1
                endif
                area(:,j)=radius**2*dlon*(north-south)
                south=north
            enddo
        endif
        regular=regular_rows(grid_lon,grid_lat,area,dlon, &
                            periodic.and..not.top_hat.and.config%coordinate_units=='degrees')
        call filter_layout(grid_lon,grid_lat,area,center_width_km,.false.,staggered,regular)
        if (.not.staggered) return

        ! Only physical corners participate. Leave the padded rim zero for
        ! the regional boundary conditions of the FV velocity operator.
        m=merge(nxu,nxu-1,periodic)
        n=nyu-1
        allocate(xq(m,n),yq(m,n))
        xq(:nxu-1,:)=(grid_lon(:nxu-1,:n)+grid_lon(2:,:n))/2
        if (periodic) xq(m,:)=grid_lon(m,:n)+dlon/2
        yq=(grid_lat(:m,:n)+grid_lat(:m,2:))/2
        area(:m,:n)=radius**2*dlon*(sin(grid_lat(:m,2:))-sin(grid_lat(:m,:n)))
        if (allocated(OL_psi2D_fields)) then
            OL_psi2D_fields(:,nyu,:,:)=0
            if (.not.periodic) OL_psi2D_fields(nxu,:,:,:)=0
        endif
        if (allocated(OL_psi3D_fields)) then
            OL_psi3D_fields(:,nyu,:,:,:)=0
            if (.not.periodic) OL_psi3D_fields(nxu,:,:,:,:)=0
        endif
        ! A shift of the center grid shifts its midpoint grid by the same amount.
        call filter_layout(xq,yq,area(:m,:n),corner_width_km,.true.,staggered,regular)
    end subroutine

    subroutine filter_layout(x,y,area,widths,corners,staggered,regular)
        real(real_kind), intent(in) :: x(:,:),y(:,:),area(:,:),widths(:)
        logical, intent(in) :: corners,staggered,regular
        type(stencil) :: plan
        real(real_kind) :: cutoff,largest,step,cmin,angle,core
        real(real_kind), allocatable :: ymin(:),ymax(:)
        integer :: nx,js,je,i,j,l,first,last,f,z,span
        nx=size(x,1)
        js=arr_startcolindex_inallprocs(taskid+1)
        je=min(size(x,2),js+arr_numcols_inallprocs(taskid+1)-1)
        largest=maxval(arr_filterlengths)
        if (.not.regular) then
            ymin=minval(y,dim=1)
            ymax=maxval(y,dim=1)
            ! Rounded regional axes (ROMS) need exact point weights, but
            ! not a full longitude scan. Bound the haversine longitude term
            ! using the smallest cos(latitude) and longitude spacing.
            span=nx
            if (.not.periodic.and.nx>1.and.maxval(x)-minval(x)<=pi_filter) then
                step=minval(x(2:,1)-x(:nx-1,1))
                cmin=cos(maxval(abs(y)))
                angle=support_km(largest,maxval(widths),legacy)*1000/radius
                if (step>0.and.cmin>0.and.angle<pi_filter.and. &
                    all(x==spread(x(:,1),2,size(x,2)))) then
                    span=min(nx,1+ceiling(2*asin(min(1.0_real_kind,sin(angle/2)/cmin))/step))
                endif
            endif
        endif
        if (taskid==MASTER.and.config%verbose) print *, 'Direct filter: corners, reusable rows = ',corners,regular
        do j=js,je
            cutoff=support_km(largest,widths(j),legacy)
            do i=1,nx,merge(nx,1,regular)
                first=i
                last=merge(nx,i,regular)
                if (regular) then
                    ! Beyond 20 transition widths inside the cap, tanh rounds
                    ! to -1 in double precision. Sum that common interior by
                    ! row prefixes and retain the exact radial transition.
                    core=0
                    if (.not.periodic.and..not.legacy.and..not.top_hat.and.(nx-1)*dlon<=pi_filter) &
                        core=max(0.0_real_kind,min(minval(arr_filterlengths)/2-20*widths(j),pi_filter*radius/1000))
                    call plan%build_row(j,nx,y(1,:),area(1,:),dlon,periodic,cutoff,core)
                else
                    call plan%build_point(i,j,x,y,area,ymin,ymax,cutoff,span)
                endif
                do l=1,num_filterlengths
                    call plan%prepare(arr_filterlengths(l),widths(j),legacy,first,last)
                    if (.not.corners) then
                        do f=1,num_scalar2D_fields
                            call plan%apply(scalar2D_fields(:,:,f),OL_scalar2D_fields(:,j,f,l),first,last)
                        enddo
                        do f=1,num_scalar3D_fields
                            do z=1,nzu
                                call plan%apply(scalar3D_fields(:,:,z,f),OL_scalar3D_fields(:,j,z,f,l),first,last)
                            enddo
                        enddo
                    endif
                    do f=1,num_vector2D_fields
                        if (.not.corners) call plan%apply(phi2D_fields(:,:,f),OL_phi2D_fields(:,j,f,l),first,last)
                        if (corners.eqv.staggered) call plan%apply(psi2D_fields(:,:,f),OL_psi2D_fields(:,j,f,l),first,last)
                    enddo
                    do f=1,num_vector3D_fields
                        do z=1,nzu
                            if (.not.corners) then
                                call plan%apply(phi3D_fields(:,:,z,f),OL_phi3D_fields(:,j,z,f,l),first,last)
                                call plan%apply(vector3DZ_fields(:,:,z,f),OL_vector3DZ_fields(:,j,z,f,l),first,last)
                            endif
                            if (corners.eqv.staggered) then
                                call plan%apply(psi3D_fields(:,:,z,f),OL_psi3D_fields(:,j,z,f,l),first,last)
                            endif
                        enddo
                    enddo
                enddo
            enddo
        enddo
    end subroutine
end module
