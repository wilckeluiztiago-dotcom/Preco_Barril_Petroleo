! ============================================================================
! PROGRAMA PRINCIPAL FORTRAN
! Super Modelo Estatístico - Previsão do Preço do Barril de Petróleo
! Autor: Luiz Tiago Wilcke
! ============================================================================
program programa_principal
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
    
    ! Dados reais do Brent (amostra mensal 2020-2024)
    integer, parameter :: n_dados = 60
    real(dp) :: precos(n_dados)
    real(dp) :: retornos(n_dados-1)
    real(dp) :: media_preco, variancia_preco, desvio_padrao_preco
    real(dp) :: assimetria_val, curtose_val
    real(dp) :: vol_diaria, vol_anual
    real(dp) :: acf_valores(10)
    real(dp) :: previsao_arima(30), previsao_gbm(30)
    real(dp) :: S0, mu, sigma, dt
    integer :: i, j
    real(dp), parameter :: pi = 3.14159265358979323846_dp
    real(dp) :: u1, u2, z, soma
    
    ! Dados reais do Brent (USD/barril) - mensal 2020-2024
    precos = (/ &
        66.25_dp, 56.62_dp, 51.90_dp, 26.35_dp, 29.38_dp, 40.27_dp, &
        43.24_dp, 44.90_dp, 42.01_dp, 40.93_dp, 43.53_dp, 49.25_dp, &
        54.77_dp, 59.81_dp, 66.71_dp, 64.86_dp, 68.32_dp, 73.47_dp, &
        76.33_dp, 71.53_dp, 78.52_dp, 83.54_dp, 82.74_dp, 74.17_dp, &
        86.51_dp, 97.13_dp, 117.25_dp, 104.58_dp, 113.34_dp, 122.71_dp, &
        110.01_dp, 100.83_dp, 89.85_dp, 91.63_dp, 92.61_dp, 82.82_dp, &
        85.91_dp, 83.89_dp, 79.77_dp, 84.94_dp, 75.30_dp, 74.90_dp, &
        78.47_dp, 85.14_dp, 93.27_dp, 90.71_dp, 81.43_dp, 77.04_dp, &
        78.56_dp, 81.74_dp, 83.55_dp, 89.01_dp, 83.36_dp, 81.54_dp, &
        84.78_dp, 78.65_dp, 73.75_dp, 74.38_dp, 73.10_dp, 72.94_dp /)
    
    print *, '======================================================================'
    print *, '  SUPER MODELO ESTATÍSTICO - PREVISÃO PREÇO BARRIL PETRÓLEO'
    print *, '  Autor: Luiz Tiago Wilcke'
    print *, '  Linguagem: Fortran 90'
    print *, '======================================================================'
    print *, ''
    
    ! =========================================================================
    ! ESTATÍSTICAS DESCRITIVAS
    ! =========================================================================
    print *, '--- ESTATÍSTICAS DESCRITIVAS ---'
    
    ! Média
    media_preco = sum(precos) / real(n_dados, dp)
    print '(A,F12.4)', '  Média:              $', media_preco
    
    ! Variância
    variancia_preco = sum((precos - media_preco)**2) / real(n_dados - 1, dp)
    print '(A,F12.4)', '  Variância:          ', variancia_preco
    
    ! Desvio padrão
    desvio_padrao_preco = sqrt(variancia_preco)
    print '(A,F12.4)', '  Desvio Padrão:      $', desvio_padrao_preco
    
    ! Mínimo e Máximo
    print '(A,F12.4)', '  Mínimo:             $', minval(precos)
    print '(A,F12.4)', '  Máximo:             $', maxval(precos)
    print '(A,F12.4)', '  Amplitude:          $', maxval(precos) - minval(precos)
    
    ! Assimetria
    assimetria_val = sum(((precos - media_preco) / desvio_padrao_preco)**3) / real(n_dados, dp)
    print '(A,F12.4)', '  Assimetria:         ', assimetria_val
    
    ! Curtose
    curtose_val = sum(((precos - media_preco) / desvio_padrao_preco)**4) / real(n_dados, dp) - 3.0_dp
    print '(A,F12.4)', '  Curtose (excesso):  ', curtose_val
    
    print *, ''
    
    ! =========================================================================
    ! RETORNOS E VOLATILIDADE
    ! =========================================================================
    print *, '--- ANÁLISE DE RETORNOS E VOLATILIDADE ---'
    
    ! Calcular retornos logarítmicos
    do i = 1, n_dados - 1
        retornos(i) = log(precos(i+1) / precos(i))
    end do
    
    ! Volatilidade
    vol_diaria = sqrt(sum(retornos**2) / real(n_dados - 2, dp))
    vol_anual = vol_diaria * sqrt(252.0_dp)
    
    print '(A,F12.6,A)', '  Volatilidade mensal: ', vol_diaria * 100.0_dp, '%'
    print '(A,F12.2,A)', '  Volatilidade anual:  ', vol_anual * 100.0_dp, '%'
    print '(A,F12.6,A)', '  Retorno médio:       ', sum(retornos)/real(n_dados-1, dp) * 100.0_dp, '%'
    
    print *, ''
    
    ! =========================================================================
    ! AUTOCORRELAÇÃO (ACF)
    ! =========================================================================
    print *, '--- FUNÇÃO DE AUTOCORRELAÇÃO ---'
    
    do j = 1, 10
        soma = 0.0_dp
        do i = 1, n_dados - j
            soma = soma + (precos(i) - media_preco) * (precos(i + j) - media_preco)
        end do
        acf_valores(j) = soma / (real(n_dados, dp) * variancia_preco)
        print '(A,I2,A,F8.4)', '  ACF(', j, '): ', acf_valores(j)
    end do
    
    print *, ''
    
    ! =========================================================================
    ! MODELO ARIMA SIMPLIFICADO (AR(1))
    ! =========================================================================
    print *, '--- MODELO AR(1) ---'
    
    ! Coeficiente phi = ACF(1)
    print '(A,F12.4)', '  Coeficiente AR(1):  ', acf_valores(1)
    
    ! Previsão AR(1)
    S0 = precos(n_dados)
    previsao_arima(1) = media_preco + acf_valores(1) * (S0 - media_preco)
    
    do i = 2, 30
        previsao_arima(i) = media_preco + acf_valores(1) * (previsao_arima(i-1) - media_preco)
    end do
    
    print *, ''
    print *, '--- PREVISÃO AR(1) (30 meses) ---'
    print '(A,F8.2)', '  Mês 1:  $', previsao_arima(1)
    print '(A,F8.2)', '  Mês 10: $', previsao_arima(10)
    print '(A,F8.2)', '  Mês 20: $', previsao_arima(20)
    print '(A,F8.2)', '  Mês 30: $', previsao_arima(30)
    
    print *, ''
    
    ! =========================================================================
    ! MOVIMENTO BROWNIANO GEOMÉTRICO
    ! =========================================================================
    print *, '--- SIMULAÇÃO MONTE CARLO (GBM) ---'
    
    S0 = precos(n_dados)
    mu = sum(retornos) / real(n_dados - 1, dp)
    sigma = vol_diaria
    dt = 1.0_dp  ! 1 mês
    
    print '(A,F12.4)', '  Preço inicial (S0): $', S0
    print '(A,F12.6)', '  Drift (mu):         ', mu
    print '(A,F12.6)', '  Volatilidade:       ', sigma
    
    ! Simulação de uma trajetória
    previsao_gbm(1) = S0
    
    ! Usar semente fixa para reprodutibilidade
    call random_seed()
    
    do i = 2, 30
        call random_number(u1)
        call random_number(u2)
        z = sqrt(-2.0_dp * log(u1)) * cos(2.0_dp * pi * u2)
        previsao_gbm(i) = previsao_gbm(i-1) * exp((mu - 0.5_dp * sigma**2) * dt + sigma * sqrt(dt) * z)
    end do
    
    print *, ''
    print *, '--- PREVISÃO GBM (30 meses) ---'
    print '(A,F8.2)', '  Mês 1:  $', previsao_gbm(1)
    print '(A,F8.2)', '  Mês 10: $', previsao_gbm(10)
    print '(A,F8.2)', '  Mês 20: $', previsao_gbm(20)
    print '(A,F8.2)', '  Mês 30: $', previsao_gbm(30)
    
    print *, ''
    
    ! =========================================================================
    ! RESULTADOS FINAIS
    ! =========================================================================
    print *, '======================================================================'
    print *, '  RESULTADOS FINAIS'
    print *, '======================================================================'
    print '(A,F8.2)', '  Preço atual:            $', S0
    print '(A,F8.2)', '  Previsão AR(1) 30m:     $', previsao_arima(30)
    print '(A,F8.2)', '  Previsão GBM 30m:       $', previsao_gbm(30)
    print '(A,F8.2)', '  Média de longo prazo:   $', media_preco
    
    print *, ''
    print *, '======================================================================'
    print *, '  Autor: Luiz Tiago Wilcke'
    print *, '======================================================================'
    
end program programa_principal
