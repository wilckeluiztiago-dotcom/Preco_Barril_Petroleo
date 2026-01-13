! ============================================================================
! MÓDULO 16: ARIMA
! Autor: Luiz Tiago Wilcke
! ============================================================================
module arima
    use estatistica_descritiva
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
    
contains

    subroutine calcular_autocorrelacao(dados, n, max_lag, acf)
        integer, intent(in) :: n, max_lag
        real(dp), intent(in) :: dados(n)
        real(dp), intent(out) :: acf(0:max_lag)
        real(dp) :: m, var_val, soma
        integer :: lag, i
        
        m = media(dados, n)
        var_val = variancia(dados, n)
        
        do lag = 0, max_lag
            soma = 0.0_dp
            do i = 1, n - lag
                soma = soma + (dados(i) - m) * (dados(i + lag) - m)
            end do
            acf(lag) = soma / (real(n, dp) * var_val)
        end do
    end subroutine calcular_autocorrelacao

    subroutine calcular_pacf(dados, n, max_lag, pacf)
        integer, intent(in) :: n, max_lag
        real(dp), intent(in) :: dados(n)
        real(dp), intent(out) :: pacf(max_lag)
        real(dp) :: acf(0:max_lag), phi(max_lag, max_lag), soma
        integer :: k, j
        
        call calcular_autocorrelacao(dados, n, max_lag, acf)
        
        pacf(1) = acf(1)
        phi(1, 1) = acf(1)
        
        do k = 2, max_lag
            soma = acf(k)
            do j = 1, k - 1
                soma = soma - phi(k-1, j) * acf(k - j)
            end do
            
            phi(k, k) = soma / (1.0_dp - sum(phi(k-1, 1:k-1) * acf(1:k-1)))
            
            do j = 1, k - 1
                phi(k, j) = phi(k-1, j) - phi(k, k) * phi(k-1, k-j)
            end do
            
            pacf(k) = phi(k, k)
        end do
    end subroutine calcular_pacf

    subroutine diferenciar(dados, n, d, dados_diff, n_diff)
        integer, intent(in) :: n, d
        real(dp), intent(in) :: dados(n)
        real(dp), intent(out) :: dados_diff(n - d)
        integer, intent(out) :: n_diff
        real(dp) :: temp(n), temp2(n)
        integer :: i, ordem
        
        temp = dados
        n_diff = n
        
        do ordem = 1, d
            do i = 1, n_diff - 1
                temp2(i) = temp(i + 1) - temp(i)
            end do
            n_diff = n_diff - 1
            temp(1:n_diff) = temp2(1:n_diff)
        end do
        
        dados_diff = temp(1:n - d)
    end subroutine diferenciar

    subroutine estimar_ar(dados, n, p, coeficientes, sigma2)
        integer, intent(in) :: n, p
        real(dp), intent(in) :: dados(n)
        real(dp), intent(out) :: coeficientes(p), sigma2
        real(dp) :: acf(0:p), R(p, p), r_vec(p)
        integer :: i, j
        
        call calcular_autocorrelacao(dados, n, p, acf)
        
        ! Equações de Yule-Walker
        do i = 1, p
            do j = 1, p
                R(i, j) = acf(abs(i - j))
            end do
            r_vec(i) = acf(i)
        end do
        
        call resolver_yule_walker(R, r_vec, p, coeficientes)
        
        sigma2 = variancia(dados, n) * (1.0_dp - dot_product(coeficientes, r_vec))
    end subroutine estimar_ar

    subroutine resolver_yule_walker(R, r_vec, p, phi)
        integer, intent(in) :: p
        real(dp), intent(in) :: R(p, p), r_vec(p)
        real(dp), intent(out) :: phi(p)
        real(dp) :: R_temp(p, p), r_temp(p), factor
        integer :: i, j, k
        
        R_temp = R
        r_temp = r_vec
        
        ! Eliminação de Gauss
        do k = 1, p - 1
            do i = k + 1, p
                factor = R_temp(i, k) / R_temp(k, k)
                do j = k, p
                    R_temp(i, j) = R_temp(i, j) - factor * R_temp(k, j)
                end do
                r_temp(i) = r_temp(i) - factor * r_temp(k)
            end do
        end do
        
        ! Substituição regressiva
        do i = p, 1, -1
            phi(i) = r_temp(i)
            do j = i + 1, p
                phi(i) = phi(i) - R_temp(i, j) * phi(j)
            end do
            phi(i) = phi(i) / R_temp(i, i)
        end do
    end subroutine resolver_yule_walker

    subroutine prever_arima(dados, n, p, d, q, coef_ar, coef_ma, n_prev, previsoes)
        integer, intent(in) :: n, p, d, q, n_prev
        real(dp), intent(in) :: dados(n), coef_ar(p), coef_ma(q)
        real(dp), intent(out) :: previsoes(n_prev)
        real(dp) :: dados_ext(n + n_prev), erros(n + n_prev)
        integer :: t, j
        real(dp) :: m
        
        m = media(dados, n)
        dados_ext(1:n) = dados
        erros = 0.0_dp
        
        do t = n + 1, n + n_prev
            previsoes(t - n) = 0.0_dp
            
            ! Componente AR
            do j = 1, min(p, t - 1)
                previsoes(t - n) = previsoes(t - n) + coef_ar(j) * (dados_ext(t - j) - m)
            end do
            
            ! Componente MA
            do j = 1, min(q, t - 1)
                previsoes(t - n) = previsoes(t - n) + coef_ma(j) * erros(t - j)
            end do
            
            previsoes(t - n) = previsoes(t - n) + m
            dados_ext(t) = previsoes(t - n)
        end do
    end subroutine prever_arima

end module arima
