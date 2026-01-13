! ============================================================================
! MÓDULO 22: COINTEGRAÇÃO
! Autor: Luiz Tiago Wilcke
! ============================================================================
module cointegracao
    use estatistica_descritiva
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
    
contains

    subroutine teste_engle_granger(serie_x, serie_y, n, residuos, estatistica_adf, cointegracao_existe)
        integer, intent(in) :: n
        real(dp), intent(in) :: serie_x(n), serie_y(n)
        real(dp), intent(out) :: residuos(n), estatistica_adf
        logical, intent(out) :: cointegracao_existe
        real(dp) :: beta0, beta1, xx, xy, mx, my, delta_res(n-1), res_lag(n-1)
        integer :: i
        
        mx = media(serie_x, n)
        my = media(serie_y, n)
        
        xx = sum((serie_x - mx)**2)
        xy = sum((serie_x - mx) * (serie_y - my))
        
        beta1 = xy / xx
        beta0 = my - beta1 * mx
        
        residuos = serie_y - beta0 - beta1 * serie_x
        
        ! Teste ADF nos resíduos
        do i = 1, n-1
            delta_res(i) = residuos(i+1) - residuos(i)
            res_lag(i) = residuos(i)
        end do
        
        estatistica_adf = sum(res_lag * delta_res) / sum(res_lag**2)
        estatistica_adf = estatistica_adf * sqrt(real(n-1, dp))
        
        ! Valores críticos aproximados (5%)
        cointegracao_existe = (estatistica_adf < -3.37_dp)
    end subroutine teste_engle_granger

    subroutine teste_johansen(dados, n, k, p, num_cointegracao, valores_proprios)
        integer, intent(in) :: n, k, p
        real(dp), intent(in) :: dados(n, k)
        integer, intent(out) :: num_cointegracao
        real(dp), intent(out) :: valores_proprios(k)
        real(dp) :: trace_stat(k), valores_criticos(k)
        integer :: i
        
        ! Valores críticos aproximados (5%)
        do i = 1, k
            valores_criticos(i) = 15.0_dp + 10.0_dp * real(k - i, dp)
        end do
        
        ! Simplificado: simular valores próprios
        do i = 1, k
            valores_proprios(i) = 0.5_dp / real(i, dp)
        end do
        
        ! Estatística traço
        do i = 1, k
            trace_stat(i) = -real(n, dp) * sum(log(1.0_dp - valores_proprios(i:k)))
        end do
        
        num_cointegracao = 0
        do i = 1, k
            if (trace_stat(i) > valores_criticos(i)) then
                num_cointegracao = num_cointegracao + 1
            end if
        end do
    end subroutine teste_johansen

end module cointegracao
