! ============================================================================
! MÓDULO 26: AUTOCORRELAÇÃO
! Autor: Luiz Tiago Wilcke
! ============================================================================
module autocorrelacao_modulo
    use estatistica_descritiva
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
    
contains

    subroutine calcular_acf_completo(dados, n, max_lag, acf, limites_conf)
        integer, intent(in) :: n, max_lag
        real(dp), intent(in) :: dados(n)
        real(dp), intent(out) :: acf(0:max_lag), limites_conf(2)
        real(dp) :: m, gamma0, soma
        integer :: lag, t
        
        m = media(dados, n)
        gamma0 = sum((dados - m)**2) / real(n, dp)
        
        do lag = 0, max_lag
            soma = 0.0_dp
            do t = 1, n - lag
                soma = soma + (dados(t) - m) * (dados(t + lag) - m)
            end do
            acf(lag) = soma / (real(n, dp) * gamma0)
        end do
        
        limites_conf(1) = -1.96_dp / sqrt(real(n, dp))
        limites_conf(2) = 1.96_dp / sqrt(real(n, dp))
    end subroutine calcular_acf_completo

    subroutine teste_ljung_box(acf, n, max_lag, estatistica_q, valor_p)
        integer, intent(in) :: n, max_lag
        real(dp), intent(in) :: acf(0:max_lag)
        real(dp), intent(out) :: estatistica_q, valor_p
        integer :: k
        
        estatistica_q = 0.0_dp
        do k = 1, max_lag
            estatistica_q = estatistica_q + acf(k)**2 / real(n - k, dp)
        end do
        estatistica_q = real(n, dp) * real(n + 2, dp) * estatistica_q
        
        ! Valor-p aproximado com Chi²
        valor_p = exp(-estatistica_q / (2.0_dp * real(max_lag, dp)))
    end subroutine teste_ljung_box

    subroutine durbin_watson(residuos, n, estatistica_dw)
        integer, intent(in) :: n
        real(dp), intent(in) :: residuos(n)
        real(dp), intent(out) :: estatistica_dw
        real(dp) :: soma_diff2, soma_res2
        integer :: t
        
        soma_diff2 = 0.0_dp
        soma_res2 = sum(residuos**2)
        
        do t = 2, n
            soma_diff2 = soma_diff2 + (residuos(t) - residuos(t-1))**2
        end do
        
        estatistica_dw = soma_diff2 / soma_res2
    end subroutine durbin_watson

end module autocorrelacao_modulo
