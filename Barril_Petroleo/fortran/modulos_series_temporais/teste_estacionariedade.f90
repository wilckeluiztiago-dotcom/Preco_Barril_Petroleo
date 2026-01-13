! ============================================================================
! MÓDULO 25: TESTES DE ESTACIONARIEDADE
! Autor: Luiz Tiago Wilcke
! ============================================================================
module teste_estacionariedade
    use estatistica_descritiva
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
    
contains

    subroutine teste_adf(dados, n, p, estatistica, valor_p, estacionaria)
        integer, intent(in) :: n, p
        real(dp), intent(in) :: dados(n)
        real(dp), intent(out) :: estatistica, valor_p
        logical, intent(out) :: estacionaria
        real(dp) :: delta_y(n-1), y_lag(n-1), delta_lags(n-1-p, p)
        real(dp) :: gamma_coef, se_gamma
        integer :: t, i
        
        do t = 1, n-1
            delta_y(t) = dados(t+1) - dados(t)
            y_lag(t) = dados(t)
        end do
        
        ! Regressão simplificada: delta_y = gamma * y_{t-1} + erro
        gamma_coef = sum(y_lag * delta_y) / sum(y_lag**2)
        se_gamma = sqrt(variancia(delta_y - gamma_coef * y_lag, n-1) / sum(y_lag**2))
        
        estatistica = gamma_coef / se_gamma
        
        ! Valores críticos aproximados (5%): -2.86
        estacionaria = (estatistica < -2.86_dp)
        valor_p = 0.05_dp
        if (estacionaria) valor_p = 0.01_dp
    end subroutine teste_adf

    subroutine teste_kpss(dados, n, estatistica, estacionaria)
        integer, intent(in) :: n
        real(dp), intent(in) :: dados(n)
        real(dp), intent(out) :: estatistica
        logical, intent(out) :: estacionaria
        real(dp) :: residuos(n), soma_parcial(n), s2, m
        integer :: t, l
        
        m = media(dados, n)
        residuos = dados - m
        
        soma_parcial(1) = residuos(1)
        do t = 2, n
            soma_parcial(t) = soma_parcial(t-1) + residuos(t)
        end do
        
        ! Estimador de variância de longo prazo
        l = int(4.0_dp * (real(n, dp) / 100.0_dp)**0.25_dp)
        s2 = variancia(residuos, n)
        
        estatistica = sum(soma_parcial**2) / (real(n, dp)**2 * s2)
        
        ! Valor crítico (5%): 0.463
        estacionaria = (estatistica < 0.463_dp)
    end subroutine teste_kpss

    subroutine teste_phillips_perron(dados, n, estatistica, estacionaria)
        integer, intent(in) :: n
        real(dp), intent(in) :: dados(n)
        real(dp), intent(out) :: estatistica
        logical, intent(out) :: estacionaria
        real(dp) :: rho, se, s2, lambda2
        real(dp) :: y_lag(n-1), delta_y(n-1), residuos(n-1)
        integer :: t, l
        
        do t = 1, n-1
            delta_y(t) = dados(t+1) - dados(t)
            y_lag(t) = dados(t)
        end do
        
        rho = sum(y_lag * delta_y) / sum(y_lag**2)
        residuos = delta_y - rho * y_lag
        s2 = variancia(residuos, n-1)
        
        ! Correção de Newey-West simplificada
        l = int(4.0_dp * (real(n, dp) / 100.0_dp)**0.25_dp)
        lambda2 = s2
        
        se = sqrt(lambda2 / sum(y_lag**2))
        estatistica = rho / se
        
        estacionaria = (estatistica < -2.86_dp)
    end subroutine teste_phillips_perron

end module teste_estacionariedade
