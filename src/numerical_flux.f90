module numerical_flux
  use parameters
  use euler_physics
  implicit none
  
  ! This module contains (or will contrain) functions 
  ! that are used for flux calculation
contains

  ! Rusanov numerical flux
  pure function rusanov(u_L, u_R) result(flux)

    real, dimension(:), intent(in) :: u_L, u_R
    real, dimension(size(u_L, 1)) :: flux_L, flux_R, flux
    real :: a, c_L, c_R, vel_L, vel_R

    vel_L = u_L(2)/u_L(1)
    vel_R = u_R(2)/u_R(1)
    c_L = calculate_sound_speed(u_L)
    c_R = calculate_sound_speed(u_R)

    a = max(abs(vel_L) + c_L, abs(vel_R) + c_R)

    flux_L = calculate_physical_flux(u_L)
    flux_R = calculate_physical_flux(u_R)

    flux = 0.5*((flux_L + flux_R) - a*(u_R - u_L)) 

  end function rusanov
  
end module numerical_flux 
