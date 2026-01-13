! ============================================================================
! MÓDULO 30: DETECÇÃO DE QUEBRAS ESTRUTURAIS
! Autor: Luiz Tiago Wilcke
! ============================================================================
module deteccao_quebras
    use estatistica_descritiva
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
    
contains

    subroutine teste_chow(dados_y, dados_x, n, k, ponto_quebra, estatistica_f, quebra_existe)
        integer, intent(in) :: n, k, ponto_quebra
        real(dp), intent(in) :: dados_y(n), dados_x(n, k)
        real(dp), intent(out) :: estatistica_f
        logical, intent(out) :: quebra_existe
        real(dp) :: ssr_total, ssr1, ssr2
        integer :: n1, n2
        
        n1 = ponto_quebra
        n2 = n - ponto_quebra
        
        call calcular_ssr(dados_y, dados_x, n, k, ssr_total)
        call calcular_ssr(dados_y(1:n1), dados_x(1:n1, :), n1, k, ssr1)
        call calcular_ssr(dados_y(n1+1:n), dados_x(n1+1:n, :), n2, k, ssr2)
        
        estatistica_f = ((ssr_total - ssr1 - ssr2) / real(k, dp)) / &
                        ((ssr1 + ssr2) / real(n - 2*k, dp))
        
        quebra_existe = (estatistica_f > 3.84_dp)
    end subroutine teste_chow

    subroutine calcular_ssr(y, X, n, k, ssr)
        integer, intent(in) :: n, k
        real(dp), intent(in) :: y(n), X(n, k)
        real(dp), intent(out) :: ssr
        real(dp) :: y_pred(n), residuos(n), beta(k)
        
        call estimar_ols_simples(y, X, n, k, beta)
        y_pred = matmul(X, beta)
        residuos = y - y_pred
        ssr = sum(residuos**2)
    end subroutine calcular_ssr

    subroutine estimar_ols_simples(y, X, n, k, beta)
        integer, intent(in) :: n, k
        real(dp), intent(in) :: y(n), X(n, k)
        real(dp), intent(out) :: beta(k)
        real(dp) :: XtX(k, k), XtY(k), XtX_inv(k, k)
        
        XtX = matmul(transpose(X), X)
        XtY = matmul(transpose(X), y)
        call inverter_matriz_simples(XtX, k, XtX_inv)
        beta = matmul(XtX_inv, XtY)
    end subroutine estimar_ols_simples

    subroutine inverter_matriz_simples(A, n, A_inv)
        integer, intent(in) :: n
        real(dp), intent(in) :: A(n, n)
        real(dp), intent(out) :: A_inv(n, n)
        real(dp) :: A_temp(n, n), factor
        integer :: i, j, k
        
        A_temp = A
        A_inv = 0.0_dp
        do i = 1, n
            A_inv(i, i) = 1.0_dp
        end do
        
        do k = 1, n
            factor = A_temp(k, k)
            if (abs(factor) < 1.0e-12_dp) factor = 1.0e-12_dp
            A_temp(k, :) = A_temp(k, :) / factor
            A_inv(k, :) = A_inv(k, :) / factor
            
            do i = 1, n
                if (i /= k) then
                    factor = A_temp(i, k)
                    A_temp(i, :) = A_temp(i, :) - factor * A_temp(k, :)
                    A_inv(i, :) = A_inv(i, :) - factor * A_inv(k, :)
                end if
            end do
        end do
    end subroutine inverter_matriz_simples

    subroutine cusum(residuos, n, estatistica_cusum, limites)
        integer, intent(in) :: n
        real(dp), intent(in) :: residuos(n)
        real(dp), intent(out) :: estatistica_cusum(n), limites(2)
        real(dp) :: sigma, soma_acum
        integer :: t
        
        sigma = sqrt(sum(residuos**2) / real(n - 1, dp))
        soma_acum = 0.0_dp
        
        do t = 1, n
            soma_acum = soma_acum + residuos(t)
            estatistica_cusum(t) = soma_acum / (sigma * sqrt(real(n, dp)))
        end do
        
        limites(1) = -0.948_dp
        limites(2) = 0.948_dp
    end subroutine cusum

end module deteccao_quebras
