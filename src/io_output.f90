module io_output
    use mhd_constants
    implicit none

contains

    subroutine write_vtk(U, r_coords, theta_coords, phi_coords, step)
        double precision, dimension(Nr, Ntheta, Nphi, 8), intent(in) :: U
        double precision, dimension(Nr),     intent(in) :: r_coords
        double precision, dimension(Ntheta), intent(in) :: theta_coords
        double precision, dimension(Nphi),   intent(in) :: phi_coords
        integer, intent(in) :: step

        character(len=64) :: filename
        integer :: funit, i, k, n
        integer, parameter :: N_pts = Nr * Ntheta * Nphi

        double precision :: r, theta, phi
        double precision :: st, ct, sp, cp
        double precision :: vr, vt, vp, br, bt, bp

        write(filename, '("out/mhd_step_", I6.6, ".vtk")') step

        open(newunit=funit, file=trim(filename), status='replace', action='write')

        write(funit, '(A)')          '# vtk DataFile Version 3.0'
        write(funit, '(A,I6)')       'MHD SyXB step ', step
        write(funit, '(A)')          'ASCII'
        write(funit, '(A)')          'DATASET STRUCTURED_GRID'
        write(funit, '(A,3I6)')      'DIMENSIONS ', Nphi, Ntheta, Nr
        write(funit, '(A,I12,A)')    'POINTS ', N_pts, ' double'

        ! Cartesian positions: phi innermost so it varies fastest (VTK i-index)
        do i = 1, Nr
            do k = 1, Ntheta
                do n = 1, Nphi
                    r = r_coords(i); theta = theta_coords(k); phi = phi_coords(n)
                    st = sin(theta); ct = cos(theta)
                    sp = sin(phi);   cp = cos(phi)
                    write(funit, '(3ES18.8)') r*st*cp, r*st*sp, r*ct
                end do
            end do
        end do

        write(funit, '(A,I12)') 'POINT_DATA ', N_pts

        ! --- Scalars ---
        write(funit, '(A)') 'SCALARS density double 1'
        write(funit, '(A)') 'LOOKUP_TABLE default'
        do i = 1, Nr
            do k = 1, Ntheta
                do n = 1, Nphi
                    write(funit, '(ES18.8)') U(i,k,n,i_rho)
                end do
            end do
        end do

        write(funit, '(A)') 'SCALARS energy double 1'
        write(funit, '(A)') 'LOOKUP_TABLE default'
        do i = 1, Nr
            do k = 1, Ntheta
                do n = 1, Nphi
                    write(funit, '(ES18.8)') U(i,k,n,i_eng)
                end do
            end do
        end do

        ! --- Vectors (spherical -> Cartesian) ---
        write(funit, '(A)') 'VECTORS velocity double'
        do i = 1, Nr
            do k = 1, Ntheta
                do n = 1, Nphi
                    theta = theta_coords(k); phi = phi_coords(n)
                    st = sin(theta); ct = cos(theta)
                    sp = sin(phi);   cp = cos(phi)
                    vr = U(i,k,n,i_v1); vt = U(i,k,n,i_v2); vp = U(i,k,n,i_v3)
                    write(funit, '(3ES18.8)') &
                        vr*st*cp + vt*ct*cp - vp*sp, &
                        vr*st*sp + vt*ct*sp + vp*cp, &
                        vr*ct    - vt*st
                end do
            end do
        end do

        write(funit, '(A)') 'VECTORS B_field double'
        do i = 1, Nr
            do k = 1, Ntheta
                do n = 1, Nphi
                    theta = theta_coords(k); phi = phi_coords(n)
                    st = sin(theta); ct = cos(theta)
                    sp = sin(phi);   cp = cos(phi)
                    br = U(i,k,n,i_b1); bt = U(i,k,n,i_b2); bp = U(i,k,n,i_b3)
                    write(funit, '(3ES18.8)') &
                        br*st*cp + bt*ct*cp - bp*sp, &
                        br*st*sp + bt*ct*sp + bp*cp, &
                        br*ct    - bt*st
                end do
            end do
        end do

        close(funit)
        print *, "Wrote ", trim(filename)

    end subroutine write_vtk

end module io_output
