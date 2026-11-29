program euler_1d
  use parameters
  use euler_physics
  use reconstruction
  use numerical_flux
  implicit none

  ! 1D Euler equations
  ! rho_t + u*rho_x = 0
  ! u_t + p_x/rho = 0
  ! e_t + u*e_x = 0
  ! We can write it in the usual form, u_t + F_x = 0
  ! Where u = [rho, u*rho, E]
  ! the flux functions F = [u*rho, rho*u**2 + p, u*(e + p)]
  ! the pressure is given by, p = (gamma - 1)*e*rho
  ! Start with periodic boundary conditions [0, 1]
  ! the number of elements will be decided by delta_x

  real, parameter :: delta_x = 0.01
  integer, parameter :: length = int(1.0/delta_x) + 2

  ! Time stepping parameters
  real :: delta_t
  real :: t = 0.0
  real :: final_t = 0.2
  !real, dimension(length-2) :: local_c_speed
  !real, dimension(length-2) :: local_vel
  real, dimension(length-2) :: local_wave_speed
  !real :: max_wave_speed
  integer, parameter :: num_steps = 500

  ! Advection speed
  real, parameter :: a_x = 1.0
  real, parameter :: a_y = 0.5

  ! Gaussian parameters
  real, parameter :: mean = 0.5
  real, parameter :: std = 0.05

  integer :: i
  integer :: j = 1

  integer :: u
  character(len=32) :: fname
  
  ! Define the 1D grid
  real, dimension(3, length) :: uold = 0.0
  real, dimension(3, length) :: unew = 0.0

  real, dimension(3, length-1) :: uL
  real, dimension(3, length-1) :: uR
  real, dimension(3, length-1) :: flux_array

  ! Initialize uold 
  ! u = [rho, u*rho, E]
  do i=1, length
      if ((i-1)*delta_x <= 0.5) then
        uold(1,i) = 1.0
        uold(2,i) = 0.0
        uold(3,i) = 1.5
      else
        uold(1,i) = 0.125
        uold(2,i) = 0.0
        uold(3,i) = 0.15
      end if
  end do

  ! Initialize ghost cells
  uold(:, 1) = uold(:, 2)  ! ghost cells
  uold(:, length) = uold(:, length-1)  ! ghost cells

  ! Time stepping loop
  do while (t <= final_t)

    ! calculate dt based on CFL condition
    do i=2, length-1
      local_wave_speed(i-1) = abs(uold(2,i)/uold(1,i)) + calculate_sound_speed(uold(:,i))
    end do
    delta_t = 0.25*(delta_x/maxval(local_wave_speed))

    ! Write outputs
    write(fname, '(a,i4.4,a)') 'u_', j, '.dat'   
    open(newunit=u, file=fname, status='replace')
    do i = 2, length-1
      write(u, '(*(es12.4))') [(i-2)*delta_x, uold(1,i),uold(2,i)/uold(1,i),calculate_pressure(uold(:,i))]
    end do
    close(u)

    call piecewise_constant(uold, uL, uR)

    ! First loop calculates fluxes at each interface
    do i=1, length-1
      flux_array(:, i) = rusanov(uL(:,i), uR(:,i))
    end do

    ! Update unew using the calculated flux
    do i=1, length-2
      unew(:, i+1) = uold(:, i+1) - (delta_t/delta_x)*(flux_array(:,i+1) - flux_array(:,i))
    end do

    ! Update ghost cells
    unew(:,1) = unew(:,2)  ! the first ghost column is equal to the last physical column
    unew(:,length) = unew(:,length-1)    ! the last ghost column is equal to the first physical column

    ! Update uold for the next time step
    uold = unew
    t = t + delta_t
    j = j + 1
  end do  


end program euler_1d

