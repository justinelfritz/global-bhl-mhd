module hll_solver
    use mhd_constants
    use spherical_harmonics
    implicit none

contains

    subroutine hll_flux(UL, UR, FL, FR, flux_hll, axis_idx)
        use mhd_constants
        implicit none
        
        ! UL, UR: Left and Right state vectors [rho, vx, vy, vz, Bx, By, Bz, Energy]
        double precision, dimension(8), intent(in) :: UL, UR
        double precision, dimension(8), intent(in) :: FL, FR
        double precision, dimension(8), intent(out) :: flux_hll
        integer, intent(in) :: axis_idx ! 1=r, 2=theta, 3=phi
        
        double precision :: SL, SR, cL, cR, vL, vR
        
        ! 1. Estimate Signal Speeds (Simple Davis Estimate)
        ! For MHD, c is the Fast Magnetosonic Speed
        call get_fast_speed(UL, cL, axis_idx)
        call get_fast_speed(UR, cR, axis_idx)
        
        vL = UL(axis_idx + 1) ! Extract velocity component for the current axis
        vR = UR(axis_idx + 1)
        
        SL = min(vL - cL, vR - cR, 0.0d0)
        SR = max(vL + cL, vR + cR, 0.0d0)

        ! 2. Compute HLL Flux
        if (SL >= 0.0d0) then
            flux_hll = FL
        else if (SR <= 0.0d0) then
            flux_hll = FR
        else
            flux_hll = (SR*FL - SL*FR + SL*SR*(UR - UL)) / (SR - SL)
        end if

    end subroutine hll_flux

    ! Fast magnetosonic speed: cf = sqrt(cs^2 + vA^2)
    ! Used as the Davis wave-speed estimate in hll_flux.
    subroutine get_fast_speed(U, cf, axis_idx)
        use mhd_constants
        implicit none
        double precision, dimension(8), intent(in) :: U
        double precision, intent(out) :: cf
        integer, intent(in) :: axis_idx

        double precision :: rho, v2, B2, e_int, P, cs2, vA2

        rho = max(U(i_rho), 1.0d-30)
        v2  = U(i_v1)**2 + U(i_v2)**2 + U(i_v3)**2
        B2  = U(i_b1)**2 + U(i_b2)**2 + U(i_b3)**2

        e_int = U(i_eng) - 0.5d0*rho*v2 - B2/(2.0d0*MU0)
        P     = (GAMMA - 1.0d0) * max(e_int, 0.0d0)

        cs2 = GAMMA * P / rho
        vA2 = B2 / (MU0 * rho)
        cf  = sqrt(cs2 + vA2)

    end subroutine get_fast_speed

end module hll_solver