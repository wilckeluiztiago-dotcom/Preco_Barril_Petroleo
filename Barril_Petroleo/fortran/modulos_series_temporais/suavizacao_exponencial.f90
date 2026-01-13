! ============================================================================
! MÓDULO 24: SUAVIZAÇÃO EXPONENCIAL
! Autor: Luiz Tiago Wilcke
! ============================================================================
module suavizacao_exponencial
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
    
contains

    subroutine suavizacao_simples(dados, n, alpha, suavizado)
        integer, intent(in) :: n
        real(dp), intent(in) :: dados(n), alpha
        real(dp), intent(out) :: suavizado(n)
        integer :: t
        
        suavizado(1) = dados(1)
        do t = 2, n
            suavizado(t) = alpha * dados(t) + (1.0_dp - alpha) * suavizado(t-1)
        end do
    end subroutine suavizacao_simples

    subroutine holt_winters(dados, n, alpha, beta_param, gamma_param, periodo, suavizado, previsoes, h)
        integer, intent(in) :: n, periodo, h
        real(dp), intent(in) :: dados(n), alpha, beta_param, gamma_param
        real(dp), intent(out) :: suavizado(n), previsoes(h)
        real(dp) :: nivel(n), tendencia(n), sazonal(n + periodo)
        integer :: t, m
        
        ! Inicialização
        nivel(1) = dados(1)
        tendencia(1) = 0.0_dp
        do t = 1, periodo
            sazonal(t) = dados(t) / (sum(dados(1:periodo)) / real(periodo, dp))
        end do
        
        ! Holt-Winters
        do t = 2, n
            m = mod(t - 1, periodo) + 1
            nivel(t) = alpha * (dados(t) / sazonal(m)) + (1.0_dp - alpha) * (nivel(t-1) + tendencia(t-1))
            tendencia(t) = beta_param * (nivel(t) - nivel(t-1)) + (1.0_dp - beta_param) * tendencia(t-1)
            sazonal(m + periodo) = gamma_param * (dados(t) / nivel(t)) + (1.0_dp - gamma_param) * sazonal(m)
            suavizado(t) = nivel(t) * sazonal(m)
        end do
        suavizado(1) = dados(1)
        
        ! Previsões
        do t = 1, h
            m = mod(n + t - 1, periodo) + 1
            previsoes(t) = (nivel(n) + real(t, dp) * tendencia(n)) * sazonal(m + periodo)
        end do
    end subroutine holt_winters

end module suavizacao_exponencial
