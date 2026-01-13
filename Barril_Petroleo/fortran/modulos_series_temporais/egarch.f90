! ============================================================================
! MÓDULO 19: EGARCH (Exponential GARCH)
! Autor: Luiz Tiago Wilcke
! ============================================================================
module egarch
    use estatistica_descritiva
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
    real(dp), parameter :: pi = 3.14159265358979323846_dp
    
contains

    subroutine estimar_egarch(retornos, n, p, q, omega, alpha, gamma_param, beta, loglik)
        integer, intent(in) :: n, p, q
        real(dp), intent(in) :: retornos(n)
        real(dp), intent(out) :: omega, alpha(q), gamma_param(q), beta(p), loglik
        real(dp) :: log_sigma2(n), z(n), m, var_inc
        integer :: t, i
        
        m = media(retornos, n)
        var_inc = variancia(retornos, n)
        
        omega = log(var_inc) * 0.1_dp
        alpha = 0.1_dp
        gamma_param = -0.05_dp  ! Efeito de alavancagem
        beta = 0.9_dp
        
        log_sigma2(1) = log(var_inc)
        z(1) = 0.0_dp
        
        do t = 2, n
            z(t-1) = (retornos(t-1) - m) / sqrt(exp(log_sigma2(t-1)))
            
            log_sigma2(t) = omega
            do i = 1, min(q, t-1)
                log_sigma2(t) = log_sigma2(t) + alpha(i) * (abs(z(t-i)) - sqrt(2.0_dp/pi)) + &
                                gamma_param(i) * z(t-i)
            end do
            do i = 1, min(p, t-1)
                log_sigma2(t) = log_sigma2(t) + beta(i) * log_sigma2(t-i)
            end do
        end do
        
        loglik = 0.0_dp
        do t = 1, n
            loglik = loglik - 0.5_dp * (log(2.0_dp*pi) + log_sigma2(t) + &
                     (retornos(t) - m)**2 / exp(log_sigma2(t)))
        end do
    end subroutine estimar_egarch

end module egarch
