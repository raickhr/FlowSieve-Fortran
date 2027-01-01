! Independent all-cell quadrature for checking selected production results.
! Use the spherical law of cosines, not the optimized haversine stencils.
program filter_reference
    use iso_fortran_env, only: dp => real64
    use constants, only: radius
    implicit none
    real(dp), parameter :: degree = acos(-1.0_dp)/180
    real(dp), allocatable :: x(:), y(:), area(:), widths(:), field(:,:)
    real(dp) :: length, cutoff, cosine, distance, weight, total, norm
    integer :: nx, ny, n, i, j, p, k, unit, sample
    logical :: legacy
    character(4096) :: path

    call get_command_argument(1, path)
    read(*,*) nx, ny, n, length, legacy
    allocate(x(nx), y(ny), area(ny), widths(ny), field(nx,ny))
    open(newunit=unit, file=trim(path), access='stream', form='unformatted', status='old', action='read')
    read(unit) x, y, area, widths, field
    close(unit)
    x = x*degree
    y = y*degree
    do sample = 1, n
        read(*,*) i, j
        cutoff = length/2 + 4*widths(j)
        if (legacy) cutoff = 0.55_dp*length
        total = 0
        norm = 0
        do k = 1, ny
            do p = 1, nx
                cosine = sin(y(j))*sin(y(k)) + cos(y(j))*cos(y(k))*cos(x(i)-x(p))
                distance = radius/1000 * acos(max(-1.0_dp, min(1.0_dp, cosine)))
                if (i == p .and. j == k) distance = 0
                if (distance > cutoff) cycle
                weight = area(k)*(1-tanh((distance-length/2)/widths(j)))/2
                total = total + weight*field(p,k)
                norm = norm + weight
            end do
        end do
        if (norm <= 0) error stop 'empty reference filter'
        write(*,'(ES26.17E3)') total/norm
    end do
end program
