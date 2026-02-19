module geometry
implicit none
    ! magnet
    real(8), parameter :: D = 52d-3  ! diameter of line-cusp
    real(8), parameter :: a = 4d-3   ! distance of N-S pole "x0.5"
    real(8), parameter :: b = 3d-3	 ! width of magnet "x0.5"
    real(8), parameter :: c = 300d-3 ! length of magnet "x1"
    real(8), parameter :: Bres = 0.7d0		! Bres
    integer, parameter :: NL = 300!6000		! 磁石長さ方向分割数
    integer, parameter :: NT = 12			! 磁石幅方向分割数
    integer, parameter :: Nmag = 12			! 磁石数
    integer, parameter :: NLT = NL * NT
    real(8), parameter :: R = D/2.d0
    real(8), parameter :: dS = c/dble(NL-1) * 2.d0*b/dble(NT-1)

    ! calculation area (x,y,z) system
    integer, parameter :: Nx = 50, Ny = 50, Nz = 30, Nxyz = (Nx+1)*(Ny+1)*(Nz+1)
    real(8), parameter :: xini = -30d-3, xend = 30d-3!, dx = 1d-3
    real(8), parameter :: yini = -30d-3, yend = 30d-3!, dy = 1d-3
    real(8), parameter :: zini = 0.d0, zend = 300d-3!, dz = 10d-3
    real(8), parameter :: dx = (xend-xini)/dble(Nx)
    real(8), parameter :: dy = (yend-yini)/dble(Ny)
    real(8), parameter :: dz = (zend-zini)/dble(Nz)
    real(8) :: xyz(Nxyz, 3)
end module geometry

program calc_cusp
use mathmod, only: pi, twopi, u0, linspace
use geometry
implicit none

real(8) :: Arg(Nmag)
integer :: i

! magnet
real(8) :: Mpos_f(4,3)  ! magnet corner position (x,y,z) near-side
real(8) :: Mpos_b(4,3)  ! magnet corner position (x,y,z) far-side
real(8), allocatable :: Mmesh_f(:,:)    ! 2D-mesh of magnet surface
real(8), allocatable :: Mmesh_b(:,:)    !
real(8), allocatable :: Bc(:,:)
character(64) :: File_Mpos, File_Mmesh

allocate( Mmesh_f(NLT,3), Mmesh_b(NLT,3), Bc(Nxyz,3) )
Bc = 0.d0

! main
call set_calculation_area
call linspace( 0.d0, twopi*(1.d0-1.d0/dble(Nmag)), Arg )

do i = 1, Nmag ! 磁石数 (Nmag) の数だけ磁場計算をループ

    print*, "magnet / arg : ", i, Arg(i)*57.3d0
    write(File_Mpos,  '("Mpos"     , i2.2, ".dat")') i  ! 磁石の角の座標を記録
    write(File_Mmesh, '("Mag_mesh" , i2.2, ".dat")') i  ! 磁石の極表面のメッシュ座標を記録

    call set_magnet_position(Arg(i), Mpos_f, Mpos_b, File_Mpos)        ! 磁石の角の座標を計算
    call set_surface_mesh(Mpos_f, Mpos_b, Mmesh_f, Mmesh_b, File_Mmesh) ! 角の座標からメッシュ生成
    call calc_B(Mmesh_f,Mmesh_b,Bc,i)

end do

! output
Bc = Bc * dS/(4.d0*pi)
open(124, file="B.dat", status="replace")
    do i = 1, Nxyz
        write(124,'(6ES12.3)') xyz(i,1:3), Bc(i,1:3)
    end do
close(124)

call make_colormap
call plotdata_mpos

contains
! ================================================================================================== !
subroutine make_colormap
implicit none

integer :: i, j, u
real(8) :: x, y, z, Bx, By, Bz, absB

open( newunit=u, file="B.dat", status="old", action="read" )
    do i = 1, Nz+1
        do j = 1, (Nx+1)*(Ny+1)
            read(u,*) x, y, z, Bx, By, Bz

            if( i == Nz/2 ) then
                write(201,'(4ES12.2)') x, y, z, sqrt(Bx**2+By**2+Bz**2)
                if( mod(j,Ny+1)==0 ) write(201,*) ""
            end if

            if( i == Nz/2 ) then
                if( y == 0.d0 ) then
                    write(202,'(2ES12.2)') x, sqrt(Bx**2+By**2+Bz**2)
                end if
            end if

        end do
    end do
close(u)

end subroutine make_colormap
! ================================================================================================== !
subroutine set_magnet_position(Arg, Mpos_f, Mpos_b, File_Mpos)
implicit none
real(8), intent(in)  :: Arg
real(8), intent(out) :: Mpos_f(:,:), Mpos_b(:,:)
character(*), intent(in) :: File_Mpos

    ! 円筒容器に接する側(Forward)の磁極面の角の座標
    Mpos_f(1,1) = R*cos(Arg)-b*sin(Arg) ; Mpos_f(1,2) = R*sin(Arg)+b*cos(Arg); Mpos_f(1,3) = 0.d0
    Mpos_f(2,1) = R*cos(Arg)-b*sin(Arg) ; Mpos_f(2,2) = R*sin(Arg)+b*cos(Arg); Mpos_f(2,3) = 1.d0*c
    Mpos_f(3,1) = R*cos(Arg)+b*sin(Arg) ; Mpos_f(3,2) = R*sin(Arg)-b*cos(Arg); Mpos_f(3,3) = 1.d0*c
    Mpos_f(4,1) = R*cos(Arg)+b*sin(Arg) ; Mpos_f(4,2) = R*sin(Arg)-b*cos(Arg); Mpos_f(4,3) = 0.d0

    ! 反対側(Back)磁極面の角の座標
    Mpos_b(1,1) = Mpos_f(1,1) + 2.d0*a*cos(Arg) ; Mpos_b(1,2) = Mpos_f(1,2) + 2.d0*a*sin(Arg) ; Mpos_b(1,3) = Mpos_f(1,3)
    Mpos_b(2,1) = Mpos_f(2,1) + 2.d0*a*cos(Arg) ; Mpos_b(2,2) = Mpos_f(2,2) + 2.d0*a*sin(Arg) ; Mpos_b(2,3) = Mpos_f(2,3)
    Mpos_b(3,1) = Mpos_f(3,1) + 2.d0*a*cos(Arg) ; Mpos_b(3,2) = Mpos_f(3,2) + 2.d0*a*sin(Arg) ; Mpos_b(3,3) = Mpos_f(3,3)
    Mpos_b(4,1) = Mpos_f(4,1) + 2.d0*a*cos(Arg) ; Mpos_b(4,2) = Mpos_f(4,2) + 2.d0*a*sin(Arg) ; Mpos_b(4,3) = Mpos_f(4,3)
 
    open(15, file=File_Mpos, status="replace")
        write(15,'(6e15.4)') Mpos_f(1,1), Mpos_f(1,2), Mpos_f(1,3), Mpos_b(1,1), Mpos_b(1,2), Mpos_b(1,3)
        write(15,'(6e15.4)') Mpos_f(2,1), Mpos_f(2,2), Mpos_f(2,3), Mpos_b(2,1), Mpos_b(2,2), Mpos_b(2,3)
        write(15,'(6e15.4)') Mpos_f(3,1), Mpos_f(3,2), Mpos_f(3,3), Mpos_b(3,1), Mpos_b(3,2), Mpos_b(3,3)
        write(15,'(6e15.4)') Mpos_f(4,1), Mpos_f(4,2), Mpos_f(4,3), Mpos_b(4,1), Mpos_b(4,2), Mpos_b(4,3)
        write(15,'(6e15.4)') Mpos_f(1,1), Mpos_f(1,2), Mpos_f(1,3), Mpos_b(1,1), Mpos_b(1,2), Mpos_b(1,3)
    close(15)

end subroutine set_magnet_position
! ================================================================================================== !
subroutine set_surface_mesh(Mpos_f, Mpos_b, Mmesh_f, Mmesh_b, File_Mmesh)
    implicit none
    real(8), intent(in)  :: Mpos_f(:,:), Mpos_b(:,:)
    real(8), intent(out) :: Mmesh_f(:,:), Mmesh_b(:,:)
    real(8)              :: Xi_f, Yi_f, Zi_f, Xe_f, Ye_f, Ze_f
    real(8)              :: Xi_b, Yi_b, Zi_b, Xe_b, Ye_b, Ze_b, dx, dy, dz
    integer              :: i, j, L
    character(*), intent(in) :: File_Mmesh

    ! 磁極面(Forward・Back)の磁極面の対角線上の角座標を取得
    Xi_f = Mpos_f(4,1) ; Yi_f = Mpos_f(4,2) ; Zi_f = Mpos_f(4,3)    ! 基準点
    Xe_f = Mpos_f(2,1) ; Ye_f = Mpos_f(2,2) ; Ze_f = Mpos_f(2,3)    ! 対向点
    Xi_b = Mpos_b(4,1) ; Yi_b = Mpos_b(4,2) ; Zi_b = Mpos_b(4,3)    ! 基準点
    Xe_b = Mpos_b(2,1) ; Ye_b = Mpos_b(2,2) ; Ze_b = Mpos_b(2,3)    ! 対向点

    ! 磁極面の分割数 (長さ方向 NL、幅方向 NT) で磁極表面のメッシュ生成
    dx = (Xe_f-Xi_f)/dble(NT-1)
    dy = (Ye_f-Yi_f)/dble(NT-1)
    dz = (Ze_f-Zi_f)/dble(NL-1)

    L=1
    !open(15, file=File_Mmesh, status="replace")
        do i = 1, NL
            do j = 1, NT
                Mmesh_f(L,1) = Xi_f + dble(j-1) * dx
                Mmesh_f(L,2) = Yi_f + dble(j-1) * dy
                Mmesh_f(L,3) = Zi_f + dble(i-1) * dz
                Mmesh_b(L,1) = Xi_b + dble(j-1) * dx
                Mmesh_b(L,2) = Yi_b + dble(j-1) * dy
                Mmesh_b(L,3) = Zi_b + dble(i-1) * dz
                L=L+1
                !write(15,'(6es15.4)') Mmesh_f(L,1:3), Mmesh_b(L,1:3)
            end do
        end do
    !close(15)

end subroutine set_surface_mesh
! ================================================================================================== !
subroutine calc_B(Mmesh_f,Mmesh_b,Bc,sig)
    implicit none
    real(8), intent(in) :: Mmesh_f(:,:), Mmesh_b(:,:)
    real(8), intent(inout) :: Bc(:,:)
    integer, intent(in) :: sig
    real(8) :: distf, distb, B0
    integer :: i, j, k, L
    real(8) :: Rx_f, Ry_f, Rz_f, Rx_b, Ry_b, Rz_b

    if ( mod(sig,2) == 0 ) B0 =  Bres
    if ( mod(sig,2) == 1 ) B0 = -Bres

    do i = 1, Nxyz
        do j = 1, NLT
            Rx_f = xyz(i,1)-Mmesh_f(j,1) ; Rx_b = xyz(i,1)-Mmesh_b(j,1)         ! ベクトルBのX成分を求める係数
            Ry_f = xyz(i,2)-Mmesh_f(j,2) ; Ry_b = xyz(i,2)-Mmesh_b(j,2)         ! ベクトルBのY成分を求める係数
            Rz_f = xyz(i,3)-Mmesh_f(j,3) ; Rz_b = xyz(i,3)-Mmesh_b(j,3)         ! ベクトルBのZ成分を求める係数
            distf   = sqrt( Rx_f**2 + Ry_f**2 + Rz_f**2 )                       ! 磁極表面の点から計算領域の点までの距離
            distb   = sqrt( Rx_b**2 + Ry_b**2 + Rz_b**2 )                       ! 磁極裏面の点から計算領域の点までの距離
            Bc(i,1) = Bc(i,1) + B0/distf**3*Rx_f - B0/distb**3*Rx_b ! 2磁極で足し合わせ
            Bc(i,2) = Bc(i,2) + B0/distf**3*Ry_f - B0/distb**3*Ry_b
            Bc(i,3) = Bc(i,3) + B0/distf**3*Rz_f - B0/distb**3*Rz_b
        end do
    end do

end subroutine calc_B
! ================================================================================================== !
subroutine set_calculation_area
implicit none
integer :: i, j, k, L=1
    do i = 0, Nz
        do j = 0, Ny
            do k = 0, Nx
                xyz(L,1) = xini + dble(k) * dx
                xyz(L,2) = yini + dble(j) * dy
                xyz(L,3) = zini + dble(i) * dz
                L = L+1
            end do
        end do
    end do
end subroutine set_calculation_area
! ================================================== !
subroutine plotdata_mpos
implicit none
real(8) :: F(5,3,Nmag), B(5,3,Nmag)
character(64) :: inpf, outf
integer :: i, u

do i = 1, Nmag

    write(inpf, "('Mpos',      i2.2, '.dat')") i
    write(outf, "('Mpos_plot', i2.2, '.dat')") i

    open( newunit=u, file=inpf, status="old", action="read" )
        read(u,*) F(1,1,i), F(1,2,i), F(1,3,i), B(1,1,i), B(1,2,i), B(1,3,i) 
        read(u,*) F(2,1,i), F(2,2,i), F(2,3,i), B(2,1,i), B(2,2,i), B(2,3,i)
        read(u,*) F(3,1,i), F(3,2,i), F(3,3,i), B(3,1,i), B(3,2,i), B(3,3,i) 
        read(u,*) F(4,1,i), F(4,2,i), F(4,3,i), B(4,1,i), B(4,2,i), B(4,3,i) 
        read(u,*) F(5,1,i), F(5,2,i), F(5,3,i), B(5,1,i), B(5,2,i), B(5,3,i)
    close(u)

    open( newunit=u, file=outf )
        write(u,*) F(1,1,i), F(1,2,i), F(1,3,i)
        write(u,*) F(2,1,i), F(2,2,i), F(2,3,i)
        write(u,*) F(3,1,i), F(3,2,i), F(3,3,i)
        write(u,*) F(4,1,i), F(4,2,i), F(4,3,i)
        write(u,*) F(1,1,i), F(1,2,i), F(1,3,i)
        write(u,*) B(1,1,i), B(1,2,i), B(1,3,i)
        write(u,*) B(2,1,i), B(2,2,i), B(2,3,i)
        write(u,*) F(2,1,i), F(2,2,i), F(2,3,i)
        write(u,*) B(2,1,i), B(2,2,i), B(2,3,i)
        write(u,*) B(3,1,i), B(3,2,i), B(3,3,i) 
        write(u,*) F(3,1,i), F(3,2,i), F(3,3,i)
        write(u,*) B(3,1,i), B(3,2,i), B(3,3,i)
        write(u,*) B(4,1,i), B(4,2,i), B(4,3,i)
        write(u,*) F(4,1,i), F(4,2,i), F(4,3,i)
        write(u,*) B(4,1,i), B(4,2,i), B(4,3,i)
        write(u,*) B(1,1,i), B(1,2,i), B(1,3,i)
    close(u)

end do

end subroutine plotdata_mpos
! ================================================== !
end program calc_cusp
