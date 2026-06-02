module boundary_conditions
    use mhd_constants
    use spherical_harmonics
    implicit none

contains

    subroutine set_outer_boundary(U)
        ! U: State vector [Nr, Ntheta, Nphi, 8]
        double precision, dimension(Nr, Ntheta, Nphi, 8), intent(inout) :: U
        
        ! Local Loop Iterators
        integer :: k, n
        
        ! Wind Parameters (M-giant characteristics)
        ! v_wind is negative to represent inflow toward the center (NS)
        double precision, parameter :: rho_wind = 1.0d-14 
        double precision, parameter :: v_wind   = -3.0d6 ! 30 km/s in cm/s
        
        ! Apply Inflow at the furthest radial shell (Nr)
        do k = 1, Ntheta
            do n = 1, Nphi
                U(Nr, k, n, i_rho) = rho_wind
                U(Nr, k, n, i_v1)  = v_wind  ! Radial velocity
                U(Nr, k, n, i_v2)  = 0.0d0   ! Theta velocity
                U(Nr, k, n, i_v3)  = 0.0d0   ! Phi velocity
                
                ! Magnetic field at outer boundary (usually negligible)
                U(Nr, k, n, i_b1)  = 0.0d0
                U(Nr, k, n, i_b2)  = 0.0d0
                U(Nr, k, n, i_b3)  = 0.0d0
                
                ! Initial Energy (Simple kinetic + internal guess)
                U(Nr, k, n, i_eng) = 0.5d0 * rho_wind * v_wind**2
            end do
        end do
    end subroutine set_outer_boundary

    subroutine set_inner_boundary(U, r_coords, theta_coords)
        ! U: State vector
        double precision, dimension(Nr, Ntheta, Nphi, 8), intent(inout) :: U
        ! Coordinate arrays passed from main
        double precision, dimension(Nr), intent(in) :: r_coords
        double precision, dimension(Ntheta), intent(in) :: theta_coords
        
        ! Local variables
        integer :: k, n
        double precision, dimension(3) :: b_fixed
        
        ! Apply Sink/Source at the first radial shell (1)
        do k = 1, Ntheta
            do n = 1, Nphi
                ! 1. Density Sink (Outflow/Copy condition)
                U(1, k, n, i_rho) = U(2, k, n, i_rho)
                
                ! 2. The "Diode" Velocity Condition
                ! Only allow gas to fall into the NS (v_r < 0)
                if (U(2, k, n, i_v1) > 0.0d0) then
                    U(1, k, n, i_v1) = 0.0d0
                else
                    U(1, k, n, i_v1) = U(2, k, n, i_v1)
                end if

                ! 3. Magnetic Anchor (Force the Dipole)
                ! We pass the actual coordinate values for r(1) and theta(j)
                call get_dipole_field(r_coords(1), theta_coords(k), b_fixed)
                U(1, k, n, i_b1) = b_fixed(1)
                U(1, k, n, i_b2) = b_fixed(2)
                U(1, k, n, i_b3) = b_fixed(3)
            end do
        end do
    end subroutine set_inner_boundary

end module boundary_conditions