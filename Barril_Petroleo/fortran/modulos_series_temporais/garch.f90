! ============================================================================
! MÓDULO 18: GARCH (Generalized Autoregressive Conditional Heteroskedasticity)
! Autor: Luiz Tiago Wilcke
! ============================================================================
module garch
    use estatistica_descritiva
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
    
contains

    subroutine estimar_garch(retornos, n, p, q, omega, alpha, beta, loglik)
        integer, intent(in) :: n, p, q
        real(dp), intent(in) :: retornos(n)
        real(dp), intent(out) :: omega, alpha(q), beta(p), loglik
        real(dp) :: sigma2(n), eps2(n), m, var_inc
        real(dp), parameter :: pi = 3.14159265358979323846_dp
        integer :: t, i
        
        m = media(retornos, n)
        var_inc = variancia(retornos, n)
        
        ! Inicialização
        omega = var_inc * 0.1_dp
        alpha = 0.1_dp
        beta = 0.8_dp
        
        ! Calcular eps²
        do t = 1, n
            eps2(t) = (retornos(t) - m)**2
        end do
        
        ! Calcular variância condicional
        sigma2(1) = var_inc
        do t = 2, n
            sigma2(t) = omega
            do i = 1, min(q, t-1)
                sigma2(t) = sigma2(t) + alpha(i) * eps2(t - i)
            end do
            do i = 1, min(p, t-1)
                sigma2(t) = sigma2(t) + beta(i) * sigma2(t - i)
            end do
            if (sigma2(t) < 1.0e-10_dp) sigma2(t) = var_inc
        end do
        
        ! Log-verossimilhança
        loglik = 0.0_dp
        do t = 1, n
            loglik = loglik - 0.5_dp * (log(2.0_dp * pi) + log(sigma2(t)) + eps2(t) / sigma2(t))
        end do
    end subroutine estimar_garch

    subroutine prever_volatilidade_garch(sigma2_atual, eps2_ultimo, p, q, omega, alpha, beta, h, previsoes)
        real(dp), intent(in) :: sigma2_atual, eps2_ultimo, omega, alpha(q), beta(p)
        integer, intent(in) :: p, q, h
        real(dp), intent(out) :: previsoes(h)
        real(dp) :: sigma2_prev, var_longo_prazo
        integer :: t
        
        var_longo_prazo = omega / (1.0_dp - sum(alpha) - sum(beta))
        
        previsoes(1) = omega + alpha(1) * eps2_ultimo + beta(1) * sigma2_atual
        
        do t = 2, h
            sigma2_prev = previsoes(t - 1)
            previsoes(t) = omega + (sum(alpha) + sum(beta)) * sigma2_prev
        end do
    end subroutine prever_volatilidade_garch

    function calcular_vix_estimado(sigma2, n) result(vix)
        integer, intent(in) :: n
        real(dp), intent(in) :: sigma2(n)
        real(dp) :: vix, vol_media
        vol_media = sqrt(sum(sigma2) / real(n, dp))
        vix = vol_media * sqrt(252.0_dp) * 100.0_dp
    end function calcular_vix_estimado

end module garch
