module mhd_constants
    implicit none
    save

    ! Physical Constants (Gaussian CGS units throughout)
    double precision, parameter :: PI = 3.141592653589793d0
    double precision, parameter :: MU0 = 4.0d0 * 3.141592653589793d0  ! = 4pi (Gaussian CGS: B^2/(8pi) = magnetic pressure)
    double precision, parameter :: G_CONST = 6.67430d-8  ! cm^3 g^-1 s^-2

    ! Imaginary Unit
    ! (0.0d0, 1.0d0) is the standard Fortran constructor for complex
    complex(8), parameter :: j = (0.0d0, 1.0d0)
    
    ! Grid Dimensions — lower resolution for fast runs; increase for production
    integer, parameter :: Nr = 64, Ntheta = 32, Nphi = 64
    
    ! Adiabatic index
    double precision, parameter :: GAMMA = 5.0d0 / 3.0d0

    ! Indexing helpers for the State Vector U
    integer, parameter :: i_rho = 1, i_v1 = 2, i_v2 = 3, i_v3 = 4
    integer, parameter :: i_b1 = 5, i_b2 = 6, i_b3 = 7, i_eng = 8
    
end module mhd_constants