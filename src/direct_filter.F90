! Direct spherical convolution. Geometry, radial weights and field application
! are separate: a regular grid needs one stencil per row, not a matrix per grid.
module direct_filter
    use iso_fortran_env, only: real32
    use kinds, only: dp => real_kind
    use constants, only: radius
    implicit none
    private
    real(dp), parameter :: pi=acos(-1.0_dp), earth_km=radius/1000
    public :: stencil, radial_weight, distance_km, regular_rows, row_costs, support_km

    ! One entry updates targets first:last from source(first+shift:last+shift,k).
    ! A single-target entry can also represent an arbitrary neighbor pair.
    type :: entry
        integer :: first,last,shift,k
        real(dp) :: distance,area
    end type

    type :: stencil
        private
        type(entry), allocatable :: neighbors(:)
        integer :: count=0, used=0, width=0
        integer, allocatable :: active(:)
        real(dp), allocatable :: weight(:), norm(:)
        ! Constant unit-weight interior on wide regional filters.
        integer, allocatable :: half_width(:)
        real(dp), allocatable :: row_area(:)
    contains
        procedure :: build_row
        procedure :: build_point
        procedure :: prepare
        procedure :: apply
        procedure, private :: append
    end type
contains
    elemental real(dp) function distance_km(y,z,dlon) result(r)
        real(dp), intent(in) :: y,z,dlon
        real(dp) :: a
        ! Haversine is well conditioned at short range. At either pole all
        ! longitudes coincide, including for an impulse on a single meridian.
        a=sin((y-z)/2)**2
        if (max(abs(y),abs(z)) < pi/2) a=a+cos(y)*cos(z)*sin(dlon/2)**2
        r=2*earth_km*asin(sqrt(min(1.0_dp,a)))
    end function

    ! The same radius must govern MPI cost estimates, candidate search
    ! and weights. A zero width denotes the exact top hat.
    elemental real(dp) function support_km(ell,width,legacy) result(cutoff)
        real(dp), intent(in) :: ell,width
        logical, intent(in) :: legacy
        cutoff=ell/2+4*width
        if (legacy.and.width>0) cutoff=0.55_dp*ell
    end function

    elemental real(dp) function radial_weight(r,ell,width,cutoff) result(w)
        real(dp), intent(in) :: r,ell,width,cutoff
        w=0
        if (r>cutoff) return
        if (width==0) then
            w=1
        else
            w=0.5_dp*(1-tanh((r-ell/2)/width))
        endif
    end function

    logical function regular_rows(x,y,area,dlon,allow_rounded_degrees) result(ok)
        real(dp), intent(in) :: x(:,:),y(:,:),area(:,:),dlon
        logical, intent(in) :: allow_rounded_degrees
        integer :: i,j
        real(dp), parameter :: tol=64*epsilon(1.0_dp), degree=pi/180
        real(dp) :: expected
        ok=.false.
        if (dlon<=0) return
        ! GLORYS stores its uniform longitude axis as single-precision
        ! degrees. Require a match to the rounded ideal axis, not just
        ! "nearly uniform" increments. Never snap a sharp top-hat cutoff.
        do i=1,size(x,1)
            expected=x(1,1)+(i-1)*dlon
            if (abs(x(i,1)-expected)<=tol) cycle
            if (.not.allow_rounded_degrees) return
            if (abs(x(i,1)-real(expected/degree,real32)*degree)>tol) return
        enddo
        do j=1,size(x,2)
            do i=1,size(x,1)
                if (abs(x(i,j)-x(i,1))>tol .or. &
                    abs(y(i,j)-y(1,j))>tol .or. abs(area(i,j)-area(1,j))>tol*area(1,j)) return
            enddo
        enddo
        ok=.true.
    end function

    subroutine append(self,first,last,shift,k,distance,area)
        class(stencil), intent(inout) :: self
        integer, intent(in) :: first,last,shift,k
        real(dp), intent(in) :: distance,area
        type(entry), allocatable :: tmp(:)
        if (.not.allocated(self%neighbors)) allocate(self%neighbors(128))
        if (self%count==size(self%neighbors)) then
            allocate(tmp(2*self%count))
            tmp(:self%count)=self%neighbors
            call move_alloc(tmp,self%neighbors)
        endif
        self%count=self%count+1
        self%neighbors(self%count)=entry(first,last,shift,k,distance,area)
    end subroutine

    subroutine build_row(self,j,nx,y,area,dlon,periodic,cutoff,core)
        class(stencil), intent(inout) :: self
        integer, intent(in) :: j,nx
        real(dp), intent(in) :: y(:),area(:),dlon,cutoff
        logical, intent(in) :: periodic
        real(dp), intent(in) :: core
        integer :: k,m,limit,start
        real(dp) :: r,h
        self%count=0
        self%width=nx
        limit=merge(nx/2,nx-1,periodic)
        if (core>0) then
            if (.not.allocated(self%half_width)) allocate(self%half_width(size(y)),self%row_area(size(y)))
            self%half_width=-1
            self%row_area=area
        else if (allocated(self%half_width)) then
            deallocate(self%half_width,self%row_area)
        endif
        do k=1,size(y)
            if (earth_km*abs(y(k)-y(j))>cutoff) cycle
            start=0
            if (core>earth_km*abs(y(k)-y(j))) then
                h=(sin(core/(2*earth_km))**2-sin((y(k)-y(j))/2)**2)/(cos(y(j))*cos(y(k)))
                start=min(nx,1+floor(2*asin(sqrt(max(0.0_dp,min(h,1.0_dp))))/dlon))
                self%half_width(k)=start-1
            endif
            do m=start,limit
                r=distance_km(y(j),y(k),m*dlon)
                ! Distance increases up to the antipodal meridian.
                if (r>cutoff) then
                    if (periodic.or.limit*dlon<=pi) exit
                    cycle
                endif
                ! Split at the seam so the application loop has unit stride.
                call self%append(1,nx-m,m,k,r,area(k))
                if (m==0) cycle
                if (periodic) then
                    call self%append(nx-m+1,nx,m-nx,k,r,area(k))
                    if (2*m==nx) cycle ! even nx: half a turn is unique
                    call self%append(1,m,nx-m,k,r,area(k))
                endif
                call self%append(m+1,nx,-m,k,r,area(k))
            enddo
        enddo
    end subroutine

    subroutine build_point(self,i,j,x,y,area,ymin,ymax,cutoff,span)
        ! Non-translatable geometry: reuse the workspace, distances and
        ! weights across scales and fields, but never shift an irregular row.
        class(stencil), intent(inout) :: self
        integer, intent(in) :: i,j,span
        real(dp), intent(in) :: x(:,:),y(:,:),area(:,:),ymin(:),ymax(:),cutoff
        integer :: p,k
        real(dp) :: r
        self%count=0
        self%width=size(x,1)
        do k=1,size(y,2)
            if (max(ymin(k)-y(i,j),y(i,j)-ymax(k))*earth_km>cutoff) cycle
            do p=max(1,i-span),min(size(y,1),i+span)
                r=distance_km(y(i,j),y(p,k),x(i,j)-x(p,k))
                if (r<=cutoff) call self%append(i,i,p-i,k,r,area(p,k))
            enddo
        enddo
    end subroutine

    subroutine prepare(self,ell,width,legacy,first,last)
        class(stencil), intent(inout) :: self
        real(dp), intent(in) :: ell,width
        logical, intent(in) :: legacy
        integer, intent(in) :: first,last
        integer :: n,i,k,m
        real(dp) :: w,cutoff
        cutoff=support_km(ell,width,legacy)
        if (allocated(self%active)) then
            if (size(self%active)<self%count) deallocate(self%active,self%weight)
        endif
        if (.not.allocated(self%active).and.self%count>0) &
            allocate(self%active(size(self%neighbors)),self%weight(size(self%neighbors)))
        if (allocated(self%norm)) then
            if (size(self%norm)<self%width) deallocate(self%norm)
        endif
        if (.not.allocated(self%norm)) allocate(self%norm(self%width))
        self%norm(first:last)=0
        if (allocated(self%half_width)) then
            do k=1,size(self%half_width)
                m=self%half_width(k)
                if (m<0) cycle
                do i=first,last
                    self%norm(i)=self%norm(i)+self%row_area(k)*(min(last,i+m)-max(first,i-m)+1)
                enddo
            enddo
        endif
        self%used=0
        do n=1,self%count
            associate(e=>self%neighbors(n))
                w=radial_weight(e%distance,ell,width,cutoff)*e%area
                if (w==0) cycle
                self%used=self%used+1
                self%active(self%used)=n
                self%weight(self%used)=w
                self%norm(e%first:e%last)=self%norm(e%first:e%last)+w
            end associate
        enddo
        if (any(self%norm(first:last)<=0)) error stop 'Empty spherical filter support'
        self%norm(first:last)=1/self%norm(first:last)
    end subroutine

    subroutine apply(self,field,out,first,last)
        class(stencil), intent(in) :: self
        real(dp), intent(in) :: field(:,:)
        real(dp), intent(inout) :: out(:)
        integer, intent(in) :: first,last
        integer :: n,i,k,m
        real(dp), allocatable :: prefix(:)
        out(first:last)=0
        if (allocated(self%half_width)) then
            allocate(prefix(0:last))
            prefix(0)=0
            do k=1,size(self%half_width)
                m=self%half_width(k)
                if (m<0) cycle
                do i=1,last
                    prefix(i)=prefix(i-1)+field(i,k)
                enddo
                do i=1,last
                    out(i)=out(i)+self%row_area(k)*(prefix(min(last,i+m))-prefix(max(0,i-m-1)))
                enddo
            enddo
        endif
        do n=1,self%used
            associate(e=>self%neighbors(self%active(n)))
                do i=e%first,e%last
                    out(i)=out(i)+self%weight(n)*field(i+e%shift,e%k)
                enddo
            end associate
        enddo
        out(first:last)=out(first:last)*self%norm(first:last)
    end subroutine

    function row_costs(y,nx,dlon,lengths,widths,legacy) result(cost)
        ! Estimate the cap width in each source row for contiguous MPI bands.
        real(dp), intent(in) :: y(:),dlon,lengths(:),widths(:)
        integer, intent(in) :: nx
        logical, intent(in) :: legacy
        real(dp) :: cost(size(y)),alpha,t,c
        integer :: j,k,l
        cost=0
        do l=1,size(lengths)
            do j=1,size(y)
                alpha=min(pi,support_km(lengths(l),widths(j),legacy)/earth_km)
                do k=1,size(y)
                    if (abs(y(j)-y(k))>alpha) cycle
                    c=cos(y(j))*cos(y(k))
                    t=-1
                    if (c>epsilon(c)) t=(cos(alpha)-sin(y(j))*sin(y(k)))/c
                    cost(j)=cost(j)+min(real(nx,dp),1+2*acos(max(-1.0_dp,min(1.0_dp,t)))/dlon)
                enddo
            enddo
        enddo
    end function
end module
