module mathmod
implicit none

real(8), parameter :: pi = acos(-1.d0)
real(8), parameter :: twopi = 2.d0 * acos(-1.d0)
real(8), parameter :: c = 2.99792458d8
real(8), parameter :: h = 6.62607015d-34
real(8), parameter :: q = 1.602176634d-19
real(8), parameter :: u0 = 1.25663706127d-6
real(8), parameter :: e0 = 8.8541878188d-12
real(8), parameter :: me = 9.1093837139d-31
real(8), parameter :: mp = 1.67262192595d-27
real(8), parameter :: alpha = 7.2973525643d-3
real(8), parameter :: Ryd = 1.0973731568160d7

contains
! ================================================== !
subroutine count_line( inpf, header, L )
implicit none

character(*), intent(in) :: inpf
integer, intent(in)  :: header
integer, intent(out) :: L
integer :: ios=1, i
L=0

open( 2001, file=inpf, status="old", action="read" )

    do i = 1, header
        read(2001,*)
    end do

    i=0; do
        read(2001,*,iostat=ios)
        if( ios<0 ) exit
        L=L+1
    end do

close(2001)
end subroutine count_line
! ================================================== !
subroutine linear_comp( xi, yo, x, y )
implicit none

real(8), intent(in)  :: xi, x(:), y(:)
real(8), intent(out) :: yo
integer :: N, i
logical :: found = .false.

N = size( x )
if( size(x) /= size(y) ) stop "error 1 : [linear_comp]"
if( xi .gt. x(N) )       stop "error 2 : [linear_comp]"
if( xi .lt. x(1) )       stop "error 3 : [linear_comp]"

do i = 1, N-1
    if( xi.gt.x(i) .and. xi.lt.x(i+1) ) then
        yo = ( ( y(i+1)-y(i) )/(( x(i+1)-x(i) )) ) * (xi-x(i)) + y(i)
        found = .true.
        exit
    else if( xi == x(i) ) then
        yo = y(i)
        found = .true.
        exit
    end if
end do

if( xi == x(N) ) then
    yo = y(N)
    found = .true.
end if

if( .not. found ) stop "error 4 : [linear_comp]"

end subroutine linear_comp
! ================================================== !
subroutine rd_2colmn_data( inpf, header, x, y, xcoef, ycoef )
implicit none
character(*), intent(in) :: inpf
integer, intent(in)  :: header
real(8), intent(out) :: x(:), y(:)
real(8), intent(in)  :: xcoef, ycoef
integer :: i, N

if( size(x) /= size(y) ) stop "array error"
N = size(x)

print*, "input file : ", trim( inpf )

open( 1001, file=inpf, status="old", action="read" )
    do i = 1, header
        read(1001,*)
    end do

    do i = 1, N
        read(1001,*) x(i), y(i)
    end do
close(1001)

x = x * xcoef
y = y * ycoef

end subroutine rd_2colmn_data
! ================================================== !
real(8) function reduced_mass(m1,m2)
implicit none
real(8), intent(in) :: m1, m2

reduced_mass = (m1*m2)/(m1+m2)

end function reduced_mass
! ================================================== !
real(8) function ratecoef( EeV, sigma, Te, m1, m2 )
implicit none
real(8), intent(in) :: EeV(:), sigma(:), Te, m1, m2

ratecoef = trapz( EeV*q, sqrt(8.d0/(pi*((m1*m2)/(m1+m2))*(Te*q)**3)) * sigma*EeV*q*exp(-EeV/Te) )

end function ratecoef
! ================================================== !
real(8) function trapz(x,y)
implicit none
real(8), intent(in) :: x(:), y(:)
integer :: i, N

    N = size(x)
    trapz = 0.d0
    if( size(x) /= size(y) ) stop "error : trapz"

    do i = 1, N-1
        trapz = trapz + 0.5d0 * (y(i) + y(i+1)) * (x(i+1) - x(i))
    end do

end function trapz
! ================================================== !
subroutine gauss_sample( x, ave, std )
implicit none
real(8), intent(out) :: x(:)
real(8), intent(in)  :: ave, std
real(8) :: u1, u2, z
integer :: i, N

    N = size(x)
    call random_seed()

    do i = 1, N
        call random_number(u1)
        call random_number(u2)
        z = sqrt( -2.d0 * log(u1) ) * cos(twopi * u2)
        x(i) = ave + std * z
    end do

end subroutine gauss_sample
! ================================================== !
real(8) function stat_ave( x )
implicit none
real(8), intent(in) :: x(:)

stat_ave = sum( x ) / dble(size(x))

end function stat_ave
! ================================================== !
real(8) function stat_var(x)
implicit none
real(8), intent(in) :: x(:)

if( size(x) <= 1 ) stop "stat error"
stat_var = sum( (x - stat_ave(x))**2 ) / dble(size(x)-1)

end function stat_var
! ================================================== !
real(8) function stat_std(x)
implicit none
real(8), intent(in) :: x(:)

stat_std = sqrt( stat_var(x) )

end function stat_std
! ================================================== !
subroutine linspace( xmin, xmax, x )
implicit none
real(8), intent(in) :: xmin, xmax
real(8), intent(inout) :: x(:)
real(8) :: dx
integer :: i, N

    N = size( x )
    dx = (xmax-xmin)/dble(N-1)

    do i = 1, N
        if(i==1) x(i) = xmin
        if(i/=1) x(i) = x(i-1) + dx
    end do

end subroutine linspace
! ================================================== !
subroutine logspace( xmin, xmax, x )
implicit none
real(8), intent(in) :: xmin, xmax
real(8), intent(inout) :: x(:)
real(8) :: dx
integer :: i, N

    N = size( x )
    dx = ( log10(xmax)-log10(xmin) ) / dble(N-1)

    do i = 1, N
        x(i) = 10.d0 ** ( log10(xmin) + dble(i-1)*dx )
    end do

end subroutine logspace
! ================================================== !
subroutine help_mathmod
implicit none

print*, repeat("=",75)
print*, "グリッド作成 : call linspace (0.d0, 100.d0, X)"
print*, "グリッド作成 : call logspace (1d-5, 1d3, X)"
print*, repeat("=",75)
print*, "解析 : integral = trapz(x,y)"
print*, "解析 : ratecoef = ratecoef( エネルギー配列(eV), sigma(m2), Te(eV), m1, m2 )"
print*, "線形補完 : call linear_comp( xi, yo, x, y )"
print*, repeat("=",75)
print*, "統計 : ave = stat_ave(X)"
print*, "統計 : var = stat_var(X), note (N-1) used instead of N"
print*, "統計 : std = stat_std(X), note (N-1) used instead of N"
print*, "統計 : call gauss_sample( x, ave, std ) : 配列 x をガウシアンで埋める"
print*, repeat("=",75)
print*, "ファイル行数 : call count_line( inpf, header, L )"
print*, "ファイル読込 : call rd_2colmn_data( inpf, header, x, y, xcoef, ycoef )"
print*, repeat("=",75)

end subroutine help_mathmod
! ================================================== !
real(8) function ionz_W(q)
implicit none
integer, intent(in) :: q
real(8) :: E(0:73)

E(0) = 7.86403d0   ; E(1) = 16.37d0     ; E(2) = 26.0d0    ; E(3) = 38.2d0
E(4) = 51.6d0      ; E(5) = 64.77d0     ; E(6) = 122.01d0  ; E(7) = 141.2d0
E(8) = 160.2d0     ; E(9) = 179.0d0     ; E(10) = 208.9d0  ; E(11) = 231.6d0
E(12) = 258.3d0    ; E(13) = 290.7d0    ; E(14) = 325.3d0  ; E(15) = 361.9d0
E(16) = 387.9d0    ; E(17) = 420.7d0    ; E(18) = 462.1d0  ; E(19) = 502.6d0
E(20) = 543.4d0    ; E(21) = 594.5d0    ; E(22) = 640.6d0  ; E(23) = 685.6d0
E(24) = 734.1d0    ; E(25) = 784.4d0    ; E(26) = 833.4d0  ; E(27) = 881.4d0
E(28) = 1132.2d0   ; E(29) = 1180.0d0   ; E(30) = 1230.4d0 ; E(31) = 1283.4d0
E(32) = 1335.1d0   ; E(33) = 1386.8d0   ; E(34) = 1459.9d0 ; E(35) = 1512.4d0
E(36) = 1569.1d0   ; E(37) = 1621.7d0   ; E(38) = 1829.8d0 ; E(39) = 1882.9d0
E(40) = 1940.6d0   ; E(41) = 1994.8d0   ; E(42) = 2149.1d0 ; E(43) = 2210.0d0
E(44) = 2354.5d0   ; E(45) = 2414.1d0   ; E(46) = 4057d0   ; E(47) = 4180d0
E(48) = 4309d0     ; E(49) = 4446d0     ; E(50) = 4578d0   ; E(51) = 4709d0
E(52) = 4927d0     ; E(53) = 5063d0     ; E(54) = 5209d0   ; E(55) = 5348d0
E(56) = 5719d0     ; E(57) = 5840d0     ; E(58) = 5970d0   ; E(59) = 6093d0
E(60) = 6596d0     ; E(61) = 6735d0     ; E(62) = 7000d0   ; E(63) = 7130d0
E(65) = 15896d0    ; E(64) = 15566d0    ; E(66) = 16252d0  ; E(67) = 16588d0
E(68) = 18476d0    ; E(69) = 18872d0    ; E(70) = 19362d0  ; E(71) = 19686.74d0
E(72) = 79181.94d0 ; E(73) = 80755.91d0
if( q<=0 .and. q<=73 ) ionz_W = E(q)

end function ionz_W
! ================================================== !
end module mathmod
