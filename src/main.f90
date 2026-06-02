program mhd_main
    use mhd_constants
    use spherical_harmonics
    !use hll_solver
    use boundary_conditions
    use io_output
    implicit none

    ! State vector U: [r, theta, phi, 8 components]
    ! 8 components: rho, vx, vy, vz, Bx, By, Bz, Energy
    double precision, dimension(Nr, Ntheta, Nphi, 8) :: U
    
    ! Coordinate arrays
    double precision, dimension(Nr) :: r_coords
    double precision, dimension(Ntheta) :: theta_coords
    double precision, dimension(Nphi) :: phi_coords
    
    ! Simulation Control
    integer :: i, k, n, step
    integer, parameter :: max_steps = 1000
    double precision :: dt = 1.0d-3 ! This should be calculated via CFL later
    
    print *, "--- Initializing Delta-type SyXB Solver ---"

    ! 1. Initialize Grid Coordinates (Log-spaced or Linear)
    ! Using linear for simplicity here
    do i = 1, Nr
        r_coords(i) = 10.0d0 + dble(i-1) * 0.5d0 ! From 10km outward
    end do
    do k = 1, Ntheta
        theta_coords(k) = dble(k-1) * (PI / dble(Ntheta-1))
    end do
    do n = 1, Nphi
        phi_coords(n) = dble(n-1) * (2.0d0 * PI / dble(Nphi-1))
    end do

    ! 2. Set Initial Conditions
    ! Start with the Wind-only state
    U(:,:,:,i_rho) = 1.0d-15
    U(:,:,:,i_v1)  = -3.0d6 ! Uniform inflow
    U(:,:,:,i_v2)  = 0.0d0
    U(:,:,:,i_v3)  = 0.0d0
    
    ! Initialize B-field with Dipole throughout the grid
    do i = 1, Nr
        do k = 1, Ntheta
            do n = 1, Nphi
                call get_dipole_field(r_coords(i), theta_coords(k), U(i,k,n,i_b1:i_b3))
            end do
        end do
    end do

    ! 3. Main Time-Stepping Loop
    print *, "--- Starting Time Evolution ---"
    call write_vtk(U, r_coords, theta_coords, phi_coords, 0)
    do step = 1, max_steps
        
        ! A. Apply Boundary Conditions
        call set_inner_boundary(U, r_coords, theta_coords)
        call set_outer_boundary(U)
        
        ! B. Periodic Boundary in Phi
        U(:,:,1,:) = U(:,:,Nphi-1,:)
        U(:,:,Nphi,:) = U(:,:,2,:)

        ! C. Compute Fluxes and Update State
        ! (This is where you'd call your hll_solver for each interface)
        ! For now, we'll just print progress
        !if (mod(step, 100) == 0) then
        !    print *, "Step: ", step, " | Max Density: ", maxval(U(:,:,:,i_rho))
        !end if
        ! 3. Check for "Drift"
        if (mod(step, 10) == 0) then
            print *, "Step:", step, " B_radial at pole:", U(1, 1, 1, i_b1)
        end if

        if (mod(step, 100) == 0) then
            call write_vtk(U, r_coords, theta_coords, phi_coords, step)
        end if

    end do

    print *, "--- Simulation Complete ---"

end program mhd_main