module io_output
    use mhd_constants
    implicit none

contains

    ! Write coordinate arrays once at simulation start (one value per line, ASCII).
    ! Python:
    !   r     = np.loadtxt('out/grid_r.dat')
    !   theta = np.loadtxt('out/grid_theta.dat')
    !   phi   = np.loadtxt('out/grid_phi.dat')
    subroutine write_grid(r_coords, theta_coords, phi_coords)
        double precision, dimension(Nr),     intent(in) :: r_coords
        double precision, dimension(Ntheta), intent(in) :: theta_coords
        double precision, dimension(Nphi),   intent(in) :: phi_coords

        integer :: funit, i

        open(newunit=funit, file='out/grid_r.dat', status='replace', action='write')
        do i = 1, Nr
            write(funit, '(ES22.14)') r_coords(i)
        end do
        close(funit)

        open(newunit=funit, file='out/grid_theta.dat', status='replace', action='write')
        do i = 1, Ntheta
            write(funit, '(ES22.14)') theta_coords(i)
        end do
        close(funit)

        open(newunit=funit, file='out/grid_phi.dat', status='replace', action='write')
        do i = 1, Nphi
            write(funit, '(ES22.14)') phi_coords(i)
        end do
        close(funit)

        print *, "Wrote grid coordinate files to out/"
    end subroutine write_grid

    ! Write U as raw binary (stream I/O, no Fortran record markers).
    ! Data order: column-major (Fortran default) — first index varies fastest.
    ! Python:
    !   U = np.fromfile('out/mhd_step_000100.dat', dtype='<f8') \
    !         .reshape((Nr, Ntheta, Nphi, 8), order='F')
    !   # U[i, k, n, :] = [rho, vr, vtheta, vphi, Br, Btheta, Bphi, energy]
    !   #                  at (r[i], theta[k], phi[n])
    subroutine write_dat(U, step)
        double precision, dimension(Nr, Ntheta, Nphi, 8), intent(in) :: U
        integer, intent(in) :: step

        character(len=64) :: filename
        integer :: funit

        write(filename, '("out/mhd_step_", I6.6, ".dat")') step

        open(newunit=funit, file=trim(filename), status='replace', action='write', &
             access='stream', form='unformatted')
        write(funit) U
        close(funit)

        print *, "Wrote ", trim(filename)
    end subroutine write_dat

end module io_output
