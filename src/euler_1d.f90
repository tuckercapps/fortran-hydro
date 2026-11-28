program euler_1d
  implicit none

  ! 1D Euler equations
  ! rho_t + u*rho_x = 0
  ! u_t + p_x/rho = 0
  ! e_t + u*e_x = 0
  ! We can write it in the usual form, u_t + F_x = 0
  ! Where u = [rho, u*rho, e]
  ! the flux functions F = [u*rho, rho*u**2 + p, u*(e + p)]
  ! the pressure is given by, p = (gamma - 1)*e*rho
  ! Start with periodic boundary conditions [0, 1]
  ! the number of elements will be decided by delta_x

  real, parameter :: delta_x = 0.01
  integer, parameter :: length = int(1.0/delta_x) + 2

  ! Time stepping parameters
  real :: delta_t
  real :: c_sound
  integer, parameter :: num_steps = 500

  ! Advection speed
  real, parameter :: a_x = 1.0
  real, parameter :: a_y = 0.5

  ! Gaussian parameters
  real, parameter :: PI = 4*atan(1.0)
  real, parameter :: mean = 0.5
  real, parameter :: std = 0.05

  integer :: i
  !integer :: j
  integer :: t

  !integer :: u
  character(len=32) :: fname
  
  ! Define the 1D grid
  real, dimension(length) :: uold = 0.0
  real, dimension(length) :: unew = 0.0

  ! Initialize uold with a Gaussian
  do i=1, length
      uold(i) = 1/(std**2*2*PI)*exp(-(((i-1)*delta_x - mean)**2))
  end do

  ! Initialize ghost cells
  uold(1) = uold(length-1)  ! ghost cells
  uold(length) = uold(2)  ! ghost cells

  ! Time stepping loop
  do t=1, num_steps

    ! Write outputs
    write(fname, '(a,i4.4,a)') 'u_', t, '.dat'   
    open(newunit=u, file=fname, status='replace')
    do i = 2, length-1
      write(u, '(*(es12.4))') uold(i, 2:length-1)
    end do
    close(u)

    

    unew(2:length-1, 2:length-1) = uold(2:length-1, 2:length-1) &
        - a_x*delta_t/delta_x*(uold(2:length-1, 2:length-1) - uold(2:length-1, 1:length-2)) &
        - a_y*delta_t/delta_x*(uold(2:length-1, 2:length-1) - uold(1:length-2, 2:length-1))

    ! Update ghost cells
    unew(1) = unew(length-1)  ! the first ghost column is equal to the last physical column
    unew(length) = unew(2)    ! the last ghost column is equal to the first physical column

    ! Update uold for the next time step
    uold = unew
  end do  


end program euler_1d

