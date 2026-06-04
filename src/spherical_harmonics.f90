module spherical_harmonics
    use mhd_constants, only: PI,j
    implicit none
contains

    subroutine get_dipole_field(r, theta, b_vec)
        double precision, intent(in) :: r, theta
        double precision, dimension(3), intent(out) :: b_vec
        ! Code units: B0 = 1 (= B_surface), R_ns = 1 (= inner boundary radius)
        double precision, parameter :: B0   = 1.0d0
        double precision, parameter :: R_ns = 1.0d0
        
        b_vec(1) = B0 * (R_ns/r)**3 * cos(theta)      ! B_r
        b_vec(2) = (B0/2.0d0) * (R_ns/r)**3 * sin(theta) ! B_theta
        b_vec(3) = 0.0d0                               ! B_phi
    end subroutine get_dipole_field

    pure function factorial(k) result(fact)
        implicit none
        integer, intent(in) :: k
        double precision :: fact
        integer :: i

        fact = 1.0d0
        
        ! If k is 0 or 1, the loop is skipped and 1.0d0 is returned.
        do i = 2, k
            fact = fact * dble(i)
        end do
    end function factorial


    pure function assoc_legendre(l, m, x) result(plm)
        implicit none
        integer, intent(in) :: l, m
        double precision, intent(in) :: x
        double precision :: plm
        
        integer :: abs_m, i
        double precision :: p_mm, p_mm1, somx2
        
        abs_m = abs(m)
        
        ! 1. Boundary Checks
        if (abs_m > l .or. abs(x) > 1.0d0) then
            plm = 0.0d0
            return
        end if
    
        ! 2. Compute P_mm (The starting point of the recurrence)
        p_mm = 1.0d0
        if (abs_m > 0) then
            ! somx2 = sqrt(1 - x^2)
            somx2 = sqrt((1.0d0 - x) * (1.0d0 + x))
            do i = 1, abs_m
                p_mm = -p_mm * dble(2*i - 1) * somx2
            end do
        end if
    
        ! 3. Recurrence Logic
        if (l == abs_m) then
            plm = p_mm
        else
            p_mm1 = x * dble(2 * abs_m + 1) * p_mm
            if (l == abs_m + 1) then
                plm = p_mm1
            else
                do i = abs_m + 2, l
                    plm = (x * dble(2*i - 1) * p_mm1 - dble(i + abs_m - 1) * p_mm) / dble(i - abs_m)
                    p_mm = p_mm1
                    p_mm1 = plm
                end do
            end if
        end if
    
        ! 4. Handle Negative m (Condon-Shortley Phase / Normalization)
        if (m < 0) then
            plm = ((-1.0d0)**abs_m) * (factorial(l - abs_m) / factorial(l + abs_m)) * plm
        end if
        
    end function assoc_legendre

    pure function ssh(l, m, theta, phi) result(y_lm)
        use mhd_constants, only: j, PI
        implicit none
        integer, intent(in) :: l, m
        double precision, intent(in) :: theta, phi
        double precision :: norm, p_lm
        complex(8) :: y_lm
        
        ! 1. Calculate the Normalization Factor
        ! Using your factorial function from the same module
        norm = sqrt(((2.0d0 * dble(l) + 1.0d0) * factorial(l - m)) / &
                    ((4.0d0 * PI) * factorial(l + m)))
        
        ! 2. Get the Associated Legendre Polynomial
        ! cos(theta) is the standard input for these polynomials
        p_lm = assoc_legendre(l, m, cos(theta))
        
        ! 3. Combine into the Spherical Harmonic
        ! Y_lm = Norm * P_lm(cos theta) * exp(i * m * phi)
        y_lm = norm * p_lm * exp(j * dble(m) * phi)
    end function ssh

end module spherical_harmonics