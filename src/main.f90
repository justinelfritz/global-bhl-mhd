program mhd_main
    use mhd_constants
    use spherical_harmonics
    use hll_solver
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
    double precision :: dt
    
    print *, "--- Initializing Delta-type SyXB Solver ---"

    ! Code units: r=1 is the NS surface (R_NS), v=1 is the wind speed,
    ! B=1 is the surface dipole field, rho=1 is the wind density.
    ! Alfven speed at surface: vA = B/sqrt(4*pi*rho) = 1/sqrt(4*pi) ~ 0.28 (sub-sonic inflow).
    do i = 1, Nr
        r_coords(i) = 1.0d0 + dble(i-1) * 0.05d0  ! r = 1 to ~7.35 R_NS
    end do
    do k = 1, Ntheta
        theta_coords(k) = dble(k-1) * (PI / dble(Ntheta-1))
    end do
    do n = 1, Nphi
        phi_coords(n) = dble(n-1) * (2.0d0 * PI / dble(Nphi-1))
    end do

    ! 2. Set Initial Conditions (code units)
    U(:,:,:,i_rho) = 1.0d0   ! wind density
    U(:,:,:,i_v1)  = -1.0d0  ! uniform inflow (super-Alfvenic: M_A ~ 3.5)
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

    ! Initialize energy: E = 0.5*rho*v^2 + B^2/(2*MU0) + P/(gamma-1)
    ! Start with P=0 (cold wind); magnetic term dominates near the NS.
    do i = 1, Nr
        do k = 1, Ntheta
            do n = 1, Nphi
                U(i,k,n,i_eng) = 0.5d0 * U(i,k,n,i_rho) * &
                    (U(i,k,n,i_v1)**2 + U(i,k,n,i_v2)**2 + U(i,k,n,i_v3)**2) + &
                    (U(i,k,n,i_b1)**2 + U(i,k,n,i_b2)**2 + U(i,k,n,i_b3)**2) / &
                    (2.0d0 * MU0)
            end do
        end do
    end do

    ! 3. Main Time-Stepping Loop
    print *, "--- Starting Time Evolution ---"
    call write_grid(r_coords, theta_coords, phi_coords)
    call write_dat(U, 0)
    do step = 1, max_steps
        
        ! A. Apply Boundary Conditions
        call set_inner_boundary(U, r_coords, theta_coords)
        call set_outer_boundary(U)
        
        ! B. Periodic Boundary in Phi
        U(:,:,1,:) = U(:,:,Nphi-1,:)
        U(:,:,Nphi,:) = U(:,:,2,:)

        ! C. Compute CFL time step and advance the state
        call compute_cfl_dt(U, r_coords, theta_coords, phi_coords, dt)
        call advance_state(U, r_coords, theta_coords, phi_coords, dt)

        if (mod(step, 10) == 0) then
            print *, "Step:", step, " dt:", dt, " rho_max:", maxval(U(:,:,:,i_rho))
        end if

        if (mod(step, 100) == 0) then
            call write_dat(U, step)
        end if

    end do

    print *, "--- Simulation Complete ---"

end program mhd_main