!program sho_phase_eigen
 !   implicit none

  !  real, parameter :: omega = 1.0
   ! complex :: lambda1, lambda2
    !complex :: c1, c2
    !complex :: x_complex, v_complex
    !real :: t, dt
    !integer :: i, nsteps

    !dt = 0.01
    !nsteps = 5000

    ! Eigenvalues
 !lambda1 = cmplx(0.0,  omega)
!lambda2 = cmplx(0.0, -omega)

    ! Initial conditions: x(0)=1, v(0)=0
 !   c1 = (0.5, 0.0)
  !  c2 = (0.5, 0.0)

   ! open(unit=10, file="phase_eigen.dat", status="replace")

    !do i = 1, nsteps
     !   t = i * dt

      !  x_complex = c1*exp(lambda1*t) + c2*exp(lambda2*t)
       ! v_complex = lambda1*c1*exp(lambda1*t) + lambda2*c2*exp(lambda2*t)

        ! Phase space output
        !write(10,*) real(x_complex), real(v_complex)

    !end do

    !close(10)

    !print *, "Phase space data written to phase_eigen.dat"

!end program sho_phase_eigen
program SHO_RK4_METHOD
	implicit none
	real, parameter :: omega = 1.0
	real, parameter :: dt = 0.01
	integer, parameter :: n = 50000
	
	real :: t, x, v, k1x, k2x, k3x, k4x, k1v, k2v, k3v, k4v
	integer :: counter
	x = 1.0
        v = 0.0
        t = 0.0
        open(unit=10, file="phase_space_RK_4.dat", status="replace")
	do counter = 1, n
		 k1x =  v
		 k1v =  (-omega**2 * x)
		 
		 k2x = (v + 0.5 * dt * k1v)
		 k2v = (-omega**2 * (x + 0.5 * dt *k1x))
		 
                 k3x = (v + 0.5*dt* k2v)
                 k3v =  (-omega**2 * (x + 0.5*dt *k2x))

                 k4x = (v + k3v * dt)
                 k4v = (-omega**2 * (x + k3x * dt))

                 x = x + ((k1x + 2.0*k2x + 2.0*k3x + k4x)/6.0)*dt
                 v = v + ((k1v + 2.0*k2v + 2.0*k3v + k4v)/6.0)*dt
                 t = t + dt
                 write(10,*) x, v
       	end do
	close(10)
end program SHO_RK4_METHOD
