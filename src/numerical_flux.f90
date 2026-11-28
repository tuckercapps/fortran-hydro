module numerical_flux
  implicit none
  
  ! This module contains (or will contrain) functions 
  ! that are used for flux calculation
contains

  ! Rusanov numerical flux
  pure function rusanov(u_L, u_R) result(flux)

    real, intent(in) :: u_L, u_R
    real :: flux
    real :: a
    a = abs(u) + sqrt((gamma*pressure)/rho)

    flux = 0.5*a*((u_L + u_R) - (u_R - u_L)) 

  end function rusanov
  
end module numerical_flux 
