! ============================================================================
! MÓDULO 17: SARIMA (ARIMA Sazonal)
! Autor: Luiz Tiago Wilcke
! ============================================================================
module sarima
    use arima
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
    
contains

    subroutine diferenciar_sazonal(dados, n, D, s, dados_diff, n_diff)
        integer, intent(in) :: n, D, s
        real(dp), intent(in) :: dados(n)
        real(dp), intent(out) :: dados_diff(n - D * s)
        integer, intent(out) :: n_diff
        real(dp) :: temp(n), temp2(n)
        integer :: i, ordem
        
        temp = dados
        n_diff = n
        
        do ordem = 1, D
            do i = 1, n_diff - s
                temp2(i) = temp(i + s) - temp(i)
            end do
            n_diff = n_diff - s
            temp(1:n_diff) = temp2(1:n_diff)
        end do
        
        dados_diff = temp(1:n - D * s)
    end subroutine diferenciar_sazonal

    subroutine estimar_sarima(dados, n, p, d, q, P, D, Q, s, coef_ar, coef_ma, coef_sar, coef_sma)
        integer, intent(in) :: n, p, d, q, P, D, Q, s
        real(dp), intent(in) :: dados(n)
        real(dp), intent(out) :: coef_ar(p), coef_ma(q), coef_sar(P), coef_sma(Q)
        real(dp) :: dados_diff(n), sigma2
        integer :: n_diff
        
        ! Diferenciação regular
        if (d > 0) then
            call diferenciar(dados, n, d, dados_diff(1:n-d), n_diff)
        else
            dados_diff = dados
            n_diff = n
        end if
        
        ! Diferenciação sazonal
        if (D > 0) then
            call diferenciar_sazonal(dados_diff(1:n_diff), n_diff, D, s, dados_diff(1:n_diff-D*s), n_diff)
        end if
        
        ! Estimar componentes AR regulares
        if (p > 0) then
            call estimar_ar(dados_diff(1:n_diff), n_diff, p, coef_ar, sigma2)
        end if
        
        ! Estimativas simplificadas para outros componentes
        coef_ma = 0.1_dp
        coef_sar = 0.1_dp
        coef_sma = 0.1_dp
    end subroutine estimar_sarima

end module sarima
