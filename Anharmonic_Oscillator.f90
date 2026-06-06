program rk4_anharmonic_schrodinger
    implicit none

    integer, parameter :: dp = selected_real_kind(15, 300)

    real(dp) :: x, dx, E, V
    real(dp) :: psi, dpsi
    real(dp) :: k1_psi, k2_psi, k3_psi, k4_psi
    real(dp) :: k1_dpsi, k2_dpsi, k3_dpsi, k4_dpsi
    real(dp) :: psi_temp, dpsi_temp
    integer :: i, n

    open(1, file="rk4_wavefunction.dat", status="replace")

    ! grid
    dx = 0.001_dp
    n = 20000

    ! energy guess
    E = 1.8_dp

    ! initial conditions
    psi = 0.0_dp
    dpsi = 1.0e-6_dp
    x = -real(n,dp)*dx

    do i = -n, n

        ! potential
        V = 0.5_dp*x*x + 0.25_dp*x*x*x

     
        k1_psi  = dpsi
        k1_dpsi = 2.0_dp*(V - E)*psi

        
        psi_temp  = psi  + 0.5_dp*dx*k1_psi
        dpsi_temp = dpsi + 0.5_dp*dx*k1_dpsi

        k2_psi  = dpsi_temp
        k2_dpsi = 2.0_dp*(V - E)*psi_temp


        psi_temp  = psi  + 0.5_dp*dx*k2_psi
        dpsi_temp = dpsi + 0.5_dp*dx*k2_dpsi

        k3_psi  = dpsi_temp
        k3_dpsi = 2.0_dp*(V - E)*psi_temp

      
        psi_temp  = psi  + dx*k3_psi
        dpsi_temp = dpsi + dx*k3_dpsi

        k4_psi  = dpsi_temp
        k4_dpsi = 2.0_dp*(V - E)*psi_temp

    
        psi  = psi  + (dx/6.0_dp)*(k1_psi + 2.0_dp*k2_psi + 2.0_dp*k3_psi + k4_psi)
        dpsi = dpsi + (dx/6.0_dp)*(k1_dpsi + 2.0_dp*k2_dpsi + 2.0_dp*k3_dpsi + k4_dpsi)

        write(1,*) x, dpsi, V

        x = x + dx

       
        if (abs(psi) > 1.0e6_dp) exit

    end do

    close(1)

end program rk4_anharmonic_schrodinger
