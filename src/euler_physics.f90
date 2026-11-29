module euler_physics
    use parameters
    implicit none
    
contains

! Function to calculate the pressure from the 
! conserved variables
pure function calculate_pressure(U) result(pressure)
    real, dimension(:), intent(in) :: U
    real :: pressure
    real :: int_e

    ! calculate internal energy
    int_e = U(3)/U(1) - 0.5*((U(2)/U(1)))**2

    ! use int_e to calculate pressure
    pressure = (gamma - 1)*U(1)*int_e

end function calculate_pressure

! Function to caluclate the physical flux from the
! conserved variables
! flux functions F = [u*rho, rho*u**2 + p, u*(E + p)]
! U = [rho, u*rho, E]
pure function calculate_physical_flux(U) result(phys_flux)
    real, dimension(:), intent(in) :: U
    real, dimension(size(U, 1)) :: phys_flux
    real :: pressure
    real :: vel

    ! call pressure function
    pressure = calculate_pressure(U)
    vel = U(2)/U(1)

    phys_flux(1) = U(2)
    phys_flux(2) = (U(2)*vel) + pressure
    phys_flux(3) = vel*(U(3) + pressure)

end function calculate_physical_flux

pure function calculate_sound_speed(U) result(sound_speed)
    real, dimension(:), intent(in) :: U
    real :: sound_speed
    real :: pressure

    ! call pressure function
    pressure = calculate_pressure(U)
    
    ! calcualte the sound speed
    sound_speed = sqrt((gamma*pressure)/U(1))

end function calculate_sound_speed

    
end module euler_physics