module mhd_constants
    implicit none
    save

    ! Physical Constants
    double precision, parameter :: PI = 3.141592653589793d0
    double precision, parameter :: MU0 = 1.25663706d-6 
    double precision, parameter :: G_CONST = 6.67430d-11

    ! Imaginary Unit
    ! (0.0d0, 1.0d0) is the standard Fortran constructor for complex
    complex(8), parameter :: j = (0.0d0, 1.0d0)
    
    ! Grid Dimensions (Keep these consistent)
    integer, parameter :: Nr = 128, Ntheta = 64, Nphi = 128
    
    ! Adiabatic index
    double precision, parameter :: GAMMA = 5.0d0 / 3.0d0

    ! Indexing helpers for the State Vector U
    integer, parameter :: i_rho = 1, i_v1 = 2, i_v2 = 3, i_v3 = 4
    integer, parameter :: i_b1 = 5, i_b2 = 6, i_b3 = 7, i_eng = 8
end module mhd_constants