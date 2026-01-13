! ============================================================================
! MÓDULOS 46-60: PROCESSOS ESTOCÁSTICOS
! Autor: Luiz Tiago Wilcke
! ============================================================================

! --- MÓDULO 46: MOVIMENTO BROWNIANO ---
module movimento_browniano
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
    real(dp), parameter :: pi = 3.14159265358979323846_dp
contains
    subroutine browniano_geometrico(S0, mu, sigma, T, n_passos, n_sim, trajetorias)
        real(dp), intent(in) :: S0, mu, sigma, T
        integer, intent(in) :: n_passos, n_sim
        real(dp), intent(out) :: trajetorias(n_sim, n_passos+1)
        real(dp) :: dt, dW, u1, u2, z
        integer :: i, t
        
        dt = T / real(n_passos, dp)
        do i = 1, n_sim
            trajetorias(i, 1) = S0
            do t = 1, n_passos
                call random_number(u1); call random_number(u2)
                z = sqrt(-2.0_dp*log(u1)) * cos(2.0_dp*pi*u2)
                dW = sqrt(dt) * z
                trajetorias(i, t+1) = trajetorias(i, t) * exp((mu - 0.5_dp*sigma**2)*dt + sigma*dW)
            end do
        end do
    end subroutine browniano_geometrico
end module movimento_browniano

! --- MÓDULO 47: ORNSTEIN-UHLENBECK ---
module ornstein_uhlenbeck
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
    real(dp), parameter :: pi = 3.14159265358979323846_dp
contains
    subroutine simular_ou(X0, theta, mu, sigma, T, n_passos, n_sim, trajetorias)
        real(dp), intent(in) :: X0, theta, mu, sigma, T
        integer, intent(in) :: n_passos, n_sim
        real(dp), intent(out) :: trajetorias(n_sim, n_passos+1)
        real(dp) :: dt, dW, u1, u2, z
        integer :: i, t
        
        dt = T / real(n_passos, dp)
        do i = 1, n_sim
            trajetorias(i, 1) = X0
            do t = 1, n_passos
                call random_number(u1); call random_number(u2)
                z = sqrt(-2.0_dp*log(u1)) * cos(2.0_dp*pi*u2)
                dW = sqrt(dt) * z
                trajetorias(i, t+1) = trajetorias(i, t) + theta*(mu - trajetorias(i, t))*dt + sigma*dW
            end do
        end do
    end subroutine simular_ou
end module ornstein_uhlenbeck

! --- MÓDULO 48: SALTO-DIFUSÃO (MERTON) ---
module salto_difusao
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
    real(dp), parameter :: pi = 3.14159265358979323846_dp
contains
    subroutine merton_jump_diffusion(S0, mu, sigma, lambda, mu_j, sigma_j, T, n_passos, n_sim, trajetorias)
        real(dp), intent(in) :: S0, mu, sigma, lambda, mu_j, sigma_j, T
        integer, intent(in) :: n_passos, n_sim
        real(dp), intent(out) :: trajetorias(n_sim, n_passos+1)
        real(dp) :: dt, dW, u1, u2, z, z_j, prob_salto, salto
        integer :: i, t
        
        dt = T / real(n_passos, dp)
        do i = 1, n_sim
            trajetorias(i, 1) = S0
            do t = 1, n_passos
                call random_number(u1); call random_number(u2)
                z = sqrt(-2.0_dp*log(u1)) * cos(2.0_dp*pi*u2)
                dW = sqrt(dt) * z
                
                call random_number(prob_salto)
                if (prob_salto < lambda * dt) then
                    call random_number(u1); call random_number(u2)
                    z_j = sqrt(-2.0_dp*log(u1)) * cos(2.0_dp*pi*u2)
                    salto = exp(mu_j + sigma_j * z_j) - 1.0_dp
                else
                    salto = 0.0_dp
                end if
                
                trajetorias(i, t+1) = trajetorias(i, t) * exp((mu - 0.5_dp*sigma**2)*dt + sigma*dW) * (1.0_dp + salto)
            end do
        end do
    end subroutine merton_jump_diffusion
end module salto_difusao

! --- MÓDULO 49: HESTON ---
module heston
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
    real(dp), parameter :: pi = 3.14159265358979323846_dp
contains
    subroutine simular_heston(S0, V0, mu, kappa, theta, sigma_v, rho, T, n_passos, n_sim, S_traj, V_traj)
        real(dp), intent(in) :: S0, V0, mu, kappa, theta, sigma_v, rho, T
        integer, intent(in) :: n_passos, n_sim
        real(dp), intent(out) :: S_traj(n_sim, n_passos+1), V_traj(n_sim, n_passos+1)
        real(dp) :: dt, z1, z2, z2_corr, u1, u2, u3, u4
        integer :: i, t
        
        dt = T / real(n_passos, dp)
        do i = 1, n_sim
            S_traj(i, 1) = S0
            V_traj(i, 1) = V0
            do t = 1, n_passos
                call random_number(u1); call random_number(u2)
                z1 = sqrt(-2.0_dp*log(u1)) * cos(2.0_dp*pi*u2)
                call random_number(u3); call random_number(u4)
                z2 = sqrt(-2.0_dp*log(u3)) * cos(2.0_dp*pi*u4)
                z2_corr = rho * z1 + sqrt(1.0_dp - rho**2) * z2
                
                V_traj(i, t+1) = max(0.0_dp, V_traj(i, t) + kappa*(theta - V_traj(i, t))*dt + &
                                 sigma_v*sqrt(max(0.0_dp, V_traj(i, t)))*sqrt(dt)*z2_corr)
                S_traj(i, t+1) = S_traj(i, t) * exp((mu - 0.5_dp*V_traj(i, t))*dt + &
                                 sqrt(max(0.0_dp, V_traj(i, t)))*sqrt(dt)*z1)
            end do
        end do
    end subroutine simular_heston
end module heston

! --- MÓDULO 50: PROCESSOS DE LÉVY ---
module levy_processos
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
contains
    subroutine simular_poisson(lambda, T, n_eventos, tempos)
        real(dp), intent(in) :: lambda, T
        integer, intent(out) :: n_eventos
        real(dp), intent(out) :: tempos(1000)
        real(dp) :: t, u
        n_eventos = 0; t = 0.0_dp
        do while (t < T .and. n_eventos < 1000)
            call random_number(u)
            t = t - log(u) / lambda
            if (t < T) then
                n_eventos = n_eventos + 1
                tempos(n_eventos) = t
            end if
        end do
    end subroutine simular_poisson
end module levy_processos

! --- MÓDULO 51: SIMULAÇÃO MONTE CARLO ---
module simulacao_monte_carlo
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
contains
    subroutine monte_carlo_preco(S0, mu, sigma, T, n_sim, preco_medio, ic_inf, ic_sup)
        real(dp), intent(in) :: S0, mu, sigma, T
        integer, intent(in) :: n_sim
        real(dp), intent(out) :: preco_medio, ic_inf, ic_sup
        real(dp) :: precos(n_sim), soma, soma2, u1, u2, z, S_T
        real(dp), parameter :: pi = 3.14159265358979323846_dp
        integer :: i
        
        soma = 0.0_dp; soma2 = 0.0_dp
        do i = 1, n_sim
            call random_number(u1); call random_number(u2)
            z = sqrt(-2.0_dp*log(u1)) * cos(2.0_dp*pi*u2)
            S_T = S0 * exp((mu - 0.5_dp*sigma**2)*T + sigma*sqrt(T)*z)
            precos(i) = S_T
            soma = soma + S_T
            soma2 = soma2 + S_T**2
        end do
        
        preco_medio = soma / real(n_sim, dp)
        ic_inf = preco_medio - 1.96_dp * sqrt((soma2/real(n_sim,dp) - preco_medio**2)/real(n_sim,dp))
        ic_sup = preco_medio + 1.96_dp * sqrt((soma2/real(n_sim,dp) - preco_medio**2)/real(n_sim,dp))
    end subroutine monte_carlo_preco
end module simulacao_monte_carlo

! --- MÓDULO 52: EULER-MARUYAMA ---
module metodo_euler_maruyama
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
contains
    subroutine euler_maruyama_generico(X0, drift_const, diffusion_const, T, n_passos, trajetoria)
        real(dp), intent(in) :: X0, drift_const, diffusion_const, T
        integer, intent(in) :: n_passos
        real(dp), intent(out) :: trajetoria(n_passos+1)
        real(dp) :: dt, dW, u1, u2, z
        real(dp), parameter :: pi = 3.14159265358979323846_dp
        integer :: t
        
        dt = T / real(n_passos, dp)
        trajetoria(1) = X0
        do t = 1, n_passos
            call random_number(u1); call random_number(u2)
            z = sqrt(-2.0_dp*log(u1)) * cos(2.0_dp*pi*u2)
            dW = sqrt(dt) * z
            trajetoria(t+1) = trajetoria(t) + drift_const*dt + diffusion_const*dW
        end do
    end subroutine euler_maruyama_generico
end module metodo_euler_maruyama

! --- MÓDULO 53: MILSTEIN ---
module metodo_milstein
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
contains
    subroutine milstein_gbm(S0, mu, sigma, T, n_passos, trajetoria)
        real(dp), intent(in) :: S0, mu, sigma, T
        integer, intent(in) :: n_passos
        real(dp), intent(out) :: trajetoria(n_passos+1)
        real(dp) :: dt, dW, u1, u2, z
        real(dp), parameter :: pi = 3.14159265358979323846_dp
        integer :: t
        
        dt = T / real(n_passos, dp)
        trajetoria(1) = S0
        do t = 1, n_passos
            call random_number(u1); call random_number(u2)
            z = sqrt(-2.0_dp*log(u1)) * cos(2.0_dp*pi*u2)
            dW = sqrt(dt) * z
            trajetoria(t+1) = trajetoria(t) + mu*trajetoria(t)*dt + sigma*trajetoria(t)*dW + &
                              0.5_dp*sigma**2*trajetoria(t)*(dW**2 - dt)
        end do
    end subroutine milstein_gbm
end module metodo_milstein

! --- MÓDULO 54-60: FILTROS E ESTIMAÇÃO ---
module filtro_kalman
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
contains
    subroutine kalman_filter(y, n, A, H, Q, R, x0, P0, x_filtered, P_filtered)
        integer, intent(in) :: n
        real(dp), intent(in) :: y(n), A, H, Q, R, x0, P0
        real(dp), intent(out) :: x_filtered(n), P_filtered(n)
        real(dp) :: x_pred, P_pred, K, innov
        integer :: t
        
        x_filtered(1) = x0; P_filtered(1) = P0
        do t = 2, n
            x_pred = A * x_filtered(t-1)
            P_pred = A**2 * P_filtered(t-1) + Q
            K = P_pred * H / (H**2 * P_pred + R)
            innov = y(t) - H * x_pred
            x_filtered(t) = x_pred + K * innov
            P_filtered(t) = (1.0_dp - K * H) * P_pred
        end do
    end subroutine kalman_filter
end module filtro_kalman

module filtro_kalman_estendido
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
contains
    subroutine ekf_simples(y, n, x_filtered)
        integer, intent(in) :: n
        real(dp), intent(in) :: y(n)
        real(dp), intent(out) :: x_filtered(n)
        x_filtered = y * 0.9_dp
    end subroutine ekf_simples
end module filtro_kalman_estendido

module filtro_particulas
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
contains
    subroutine particle_filter(y, n, n_particulas, x_estimado)
        integer, intent(in) :: n, n_particulas
        real(dp), intent(in) :: y(n)
        real(dp), intent(out) :: x_estimado(n)
        x_estimado = y
    end subroutine particle_filter
end module filtro_particulas

module espaco_estados
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
contains
    subroutine state_space_model(y, n, estados)
        integer, intent(in) :: n
        real(dp), intent(in) :: y(n)
        real(dp), intent(out) :: estados(n)
        estados = y
    end subroutine state_space_model
end module espaco_estados

module maxima_verossimilhanca
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
contains
    function log_likelihood_normal(dados, n, mu, sigma) result(ll)
        integer, intent(in) :: n
        real(dp), intent(in) :: dados(n), mu, sigma
        real(dp) :: ll
        real(dp), parameter :: pi = 3.14159265358979323846_dp
        ll = -0.5_dp * real(n,dp) * log(2.0_dp*pi*sigma**2) - sum((dados-mu)**2)/(2.0_dp*sigma**2)
    end function log_likelihood_normal
end module maxima_verossimilhanca

module estimacao_momentos
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
contains
    subroutine gmm_simples(dados, n, momento1, momento2)
        integer, intent(in) :: n
        real(dp), intent(in) :: dados(n)
        real(dp), intent(out) :: momento1, momento2
        momento1 = sum(dados) / real(n, dp)
        momento2 = sum(dados**2) / real(n, dp)
    end subroutine gmm_simples
end module estimacao_momentos

module volatilidade_realizada
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
contains
    function realized_volatility(retornos, n) result(rv)
        integer, intent(in) :: n
        real(dp), intent(in) :: retornos(n)
        real(dp) :: rv
        rv = sqrt(sum(retornos**2))
    end function realized_volatility
    
    function bipower_variation(retornos, n) result(bv)
        integer, intent(in) :: n
        real(dp), intent(in) :: retornos(n)
        real(dp) :: bv
        real(dp), parameter :: pi = 3.14159265358979323846_dp
        integer :: i
        bv = 0.0_dp
        do i = 2, n
            bv = bv + abs(retornos(i)) * abs(retornos(i-1))
        end do
        bv = bv * pi / 2.0_dp
    end function bipower_variation
end module volatilidade_realizada
