module hll_solver
    use mhd_constants
    implicit none

    ! Conservative work array allocated once at first call to advance_state.
    ! Storing it at module level avoids 64 MB alloc/dealloc every time step.
    double precision, dimension(Nr, Ntheta, Nphi, 8), save :: Q_work

contains

    ! Conservative MHD flux in direction dir (1=r, 2=theta, 3=phi).
    ! W: primitive state [rho, vr, vt, vp, Br, Bt, Bp, E].
    ! F: conservative flux in the same component order.
    subroutine mhd_flux(W, F, dir)
        implicit none
        double precision, dimension(8), intent(in)  :: W
        double precision, dimension(8), intent(out) :: F
        integer,          intent(in)  :: dir

        double precision :: rho, vr, vt, vp, Br, Bt, Bp, E
        double precision :: v2, B2, e_int, P, Ptot, vdotB
        double precision :: vd, Bd

        rho = max(W(i_rho), 1.0d-30)
        vr  = W(i_v1);  vt = W(i_v2);  vp = W(i_v3)
        Br  = W(i_b1);  Bt = W(i_b2);  Bp = W(i_b3)
        E   = W(i_eng)

        v2    = vr**2 + vt**2 + vp**2
        B2    = Br**2 + Bt**2 + Bp**2
        e_int = E - 0.5d0*rho*v2 - B2/(2.0d0*MU0)
        P     = (GAMMA - 1.0d0) * max(e_int, 0.0d0)
        Ptot  = P + B2/(2.0d0*MU0)
        vdotB = vr*Br + vt*Bt + vp*Bp

        ! Select the normal velocity and field component for this sweep direction.
        ! All cases are covered so vd/Bd are always set before use.
        vd = vr;  Bd = Br          ! defaults for dir=1
        if (dir == 2) then; vd = vt;  Bd = Bt; end if
        if (dir == 3) then; vd = vp;  Bd = Bp; end if

        ! Off-diagonal fluxes (same pattern for all directions)
        F(i_rho) = rho * vd
        F(i_v1)  = rho*vd*vr - Bd*Br/MU0
        F(i_v2)  = rho*vd*vt - Bd*Bt/MU0
        F(i_v3)  = rho*vd*vp - Bd*Bp/MU0
        F(i_b1)  = vd*Br - vr*Bd
        F(i_b2)  = vd*Bt - vt*Bd
        F(i_b3)  = vd*Bp - vp*Bd
        F(i_eng) = (E + Ptot)*vd - Bd*vdotB/MU0

        ! Add total pressure to the normal momentum; zero the normal B flux (div B = 0).
        if (dir == 1) then
            F(i_v1) = F(i_v1) + Ptot
            F(i_b1) = 0.0d0
        else if (dir == 2) then
            F(i_v2) = F(i_v2) + Ptot
            F(i_b2) = 0.0d0
        else
            F(i_v3) = F(i_v3) + Ptot
            F(i_b3) = 0.0d0
        end if
    end subroutine mhd_flux

    ! HLL Riemann solver — Davis wave-speed estimate.
    ! UL/UR: primitive left/right states; FL/FR: corresponding fluxes.
    subroutine hll_flux(UL, UR, FL, FR, flux_hll, axis_idx)
        implicit none
        double precision, dimension(8), intent(in)  :: UL, UR, FL, FR
        double precision, dimension(8), intent(out) :: flux_hll
        integer,          intent(in)  :: axis_idx

        double precision :: SL, SR, cL, cR, vL, vR

        call get_fast_speed(UL, cL, axis_idx)
        call get_fast_speed(UR, cR, axis_idx)

        vL = UL(axis_idx + 1)
        vR = UR(axis_idx + 1)

        SL = min(vL - cL, vR - cR, 0.0d0)
        SR = max(vL + cL, vR + cR, 0.0d0)

        if (SL >= 0.0d0) then
            flux_hll = FL
        else if (SR <= 0.0d0) then
            flux_hll = FR
        else
            flux_hll = (SR*FL - SL*FR + SL*SR*(UR - UL)) / (SR - SL)
        end if
    end subroutine hll_flux

    ! Fast magnetosonic speed: cf = sqrt(cs^2 + vA^2).
    subroutine get_fast_speed(U, cf, axis_idx)
        implicit none
        double precision, dimension(8), intent(in)  :: U
        double precision, intent(out) :: cf
        integer,          intent(in)  :: axis_idx

        double precision :: rho, v2, B2, e_int, P, cs2, vA2
        integer :: dummy

        dummy = axis_idx  ! cf is isotropic; axis_idx is not used in the formula

        rho = max(U(i_rho), 1.0d-30)
        v2  = U(i_v1)**2 + U(i_v2)**2 + U(i_v3)**2
        B2  = U(i_b1)**2 + U(i_b2)**2 + U(i_b3)**2

        e_int = U(i_eng) - 0.5d0*rho*v2 - B2/(2.0d0*MU0)
        P     = (GAMMA - 1.0d0) * max(e_int, 0.0d0)

        cs2 = GAMMA * P / rho
        vA2 = B2 / (MU0 * rho)
        cf  = sqrt(cs2 + vA2)
    end subroutine get_fast_speed

    ! CFL-stable time step: dt = CFL * min_over_interfaces(dx / (|v| + cf)).
    subroutine compute_cfl_dt(U, r_coords, theta_coords, phi_coords, dt)
        implicit none
        double precision, dimension(Nr, Ntheta, Nphi, 8), intent(in) :: U
        double precision, dimension(Nr),     intent(in) :: r_coords
        double precision, dimension(Ntheta), intent(in) :: theta_coords
        double precision, dimension(Nphi),   intent(in) :: phi_coords
        double precision, intent(out) :: dt

        double precision, parameter :: CFL = 0.4d0
        double precision :: cf, inv_dt_max, dr, dtheta, dphi, sintheta
        integer :: i, k, n

        inv_dt_max = 0.0d0

        ! R-direction: loop over interfaces i <-> i+1
        do i = 1, Nr-1
            dr = r_coords(i+1) - r_coords(i)
            do k = 1, Ntheta
                do n = 1, Nphi
                    call get_fast_speed(U(i,k,n,:), cf, 1)
                    inv_dt_max = max(inv_dt_max, (cf + abs(U(i,k,n,i_v1))) / dr)
                end do
            end do
        end do

        ! Theta-direction: loop over interfaces k <-> k+1
        do k = 1, Ntheta-1
            dtheta = theta_coords(k+1) - theta_coords(k)
            do i = 1, Nr
                do n = 1, Nphi
                    call get_fast_speed(U(i,k,n,:), cf, 2)
                    inv_dt_max = max(inv_dt_max, (cf + abs(U(i,k,n,i_v2))) / (r_coords(i)*dtheta))
                end do
            end do
        end do

        ! Phi-direction: skip polar axis (k=1 and k=Ntheta) where sin(theta)=0
        ! and the phi cell width vanishes, which would otherwise pin dt to ~0.
        do n = 1, Nphi-1
            dphi = phi_coords(n+1) - phi_coords(n)
            do k = 2, Ntheta-1
                sintheta = abs(sin(theta_coords(k)))
                do i = 1, Nr
                    call get_fast_speed(U(i,k,n,:), cf, 3)
                    inv_dt_max = max(inv_dt_max, &
                        (cf + abs(U(i,k,n,i_v3))) / (r_coords(i)*sintheta*dphi))
                end do
            end do
        end do

        dt = CFL / max(inv_dt_max, 1.0d-300)
    end subroutine compute_cfl_dt

    ! First-order Godunov update: r, theta, phi flux sweeps with prim<->cons conversion.
    subroutine advance_state(U, r_coords, theta_coords, phi_coords, dt)
        implicit none
        double precision, dimension(Nr, Ntheta, Nphi, 8), intent(inout) :: U
        double precision, dimension(Nr),     intent(in) :: r_coords
        double precision, dimension(Ntheta), intent(in) :: theta_coords
        double precision, dimension(Nphi),   intent(in) :: phi_coords
        double precision, intent(in) :: dt

        double precision, dimension(8) :: WL, WR, FL, FR, F_hll
        double precision :: dr, dtheta, dphi, r, sintheta, rho_new
        integer :: i, k, n

        ! Primitive -> conservative
        do n = 1, Nphi
            do k = 1, Ntheta
                do i = 1, Nr
                    Q_work(i,k,n,i_rho) = U(i,k,n,i_rho)
                    Q_work(i,k,n,i_v1)  = U(i,k,n,i_rho) * U(i,k,n,i_v1)
                    Q_work(i,k,n,i_v2)  = U(i,k,n,i_rho) * U(i,k,n,i_v2)
                    Q_work(i,k,n,i_v3)  = U(i,k,n,i_rho) * U(i,k,n,i_v3)
                    Q_work(i,k,n,i_b1)  = U(i,k,n,i_b1)
                    Q_work(i,k,n,i_b2)  = U(i,k,n,i_b2)
                    Q_work(i,k,n,i_b3)  = U(i,k,n,i_b3)
                    Q_work(i,k,n,i_eng) = U(i,k,n,i_eng)
                end do
            end do
        end do

        ! --- R-direction sweep ---
        do n = 1, Nphi
            do k = 1, Ntheta
                do i = 1, Nr-1
                    WL = U(i,   k, n, :)
                    WR = U(i+1, k, n, :)
                    call mhd_flux(WL, FL, 1)
                    call mhd_flux(WR, FR, 1)
                    call hll_flux(WL, WR, FL, FR, F_hll, 1)
                    dr = r_coords(i+1) - r_coords(i)
                    Q_work(i,   k, n, :) = Q_work(i,   k, n, :) - (dt/dr) * F_hll
                    Q_work(i+1, k, n, :) = Q_work(i+1, k, n, :) + (dt/dr) * F_hll
                end do
            end do
        end do

        ! --- Theta-direction sweep ---
        do n = 1, Nphi
            do i = 1, Nr
                r = r_coords(i)
                do k = 1, Ntheta-1
                    WL = U(i, k,   n, :)
                    WR = U(i, k+1, n, :)
                    call mhd_flux(WL, FL, 2)
                    call mhd_flux(WR, FR, 2)
                    call hll_flux(WL, WR, FL, FR, F_hll, 2)
                    dtheta = theta_coords(k+1) - theta_coords(k)
                    Q_work(i, k,   n, :) = Q_work(i, k,   n, :) - (dt/(r*dtheta)) * F_hll
                    Q_work(i, k+1, n, :) = Q_work(i, k+1, n, :) + (dt/(r*dtheta)) * F_hll
                end do
            end do
        end do

        ! --- Phi-direction sweep (skip polar axis where sin(theta)=0) ---
        do k = 2, Ntheta-1
            sintheta = abs(sin(theta_coords(k)))
            do i = 1, Nr
                r = r_coords(i)
                do n = 1, Nphi-1
                    WL = U(i, k, n,   :)
                    WR = U(i, k, n+1, :)
                    call mhd_flux(WL, FL, 3)
                    call mhd_flux(WR, FR, 3)
                    call hll_flux(WL, WR, FL, FR, F_hll, 3)
                    dphi = phi_coords(n+1) - phi_coords(n)
                    Q_work(i, k, n,   :) = Q_work(i, k, n,   :) - (dt/(r*sintheta*dphi)) * F_hll
                    Q_work(i, k, n+1, :) = Q_work(i, k, n+1, :) + (dt/(r*sintheta*dphi)) * F_hll
                end do
            end do
        end do

        ! Conservative -> primitive, floor density
        do n = 1, Nphi
            do k = 1, Ntheta
                do i = 1, Nr
                    rho_new        = max(Q_work(i,k,n,i_rho), 1.0d-30)
                    U(i,k,n,i_rho) = rho_new
                    U(i,k,n,i_v1)  = Q_work(i,k,n,i_v1) / rho_new
                    U(i,k,n,i_v2)  = Q_work(i,k,n,i_v2) / rho_new
                    U(i,k,n,i_v3)  = Q_work(i,k,n,i_v3) / rho_new
                    U(i,k,n,i_b1)  = Q_work(i,k,n,i_b1)
                    U(i,k,n,i_b2)  = Q_work(i,k,n,i_b2)
                    U(i,k,n,i_b3)  = Q_work(i,k,n,i_b3)
                    U(i,k,n,i_eng) = Q_work(i,k,n,i_eng)
                end do
            end do
        end do

    end subroutine advance_state

end module hll_solver
