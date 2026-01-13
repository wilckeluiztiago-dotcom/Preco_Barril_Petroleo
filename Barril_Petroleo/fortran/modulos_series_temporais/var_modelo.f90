! ============================================================================
! MÓDULO 20: VAR (Vector Autoregression)
! Autor: Luiz Tiago Wilcke
! ============================================================================
module var_modelo
    use estatistica_descritiva
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
    
contains

    subroutine estimar_var(dados, n, k, p, coeficientes, intercepto)
        integer, intent(in) :: n, k, p
        real(dp), intent(in) :: dados(n, k)
        real(dp), intent(out) :: coeficientes(k, k*p), intercepto(k)
        real(dp) :: Y(n-p, k), X(n-p, k*p+1), XtX(k*p+1, k*p+1), XtY(k*p+1, k)
        real(dp) :: beta(k*p+1, k)
        integer :: t, i, j, lag
        
        ! Construir matriz de regressão
        do t = 1, n - p
            Y(t, :) = dados(t + p, :)
            X(t, 1) = 1.0_dp
            do lag = 1, p
                do j = 1, k
                    X(t, 1 + (lag-1)*k + j) = dados(t + p - lag, j)
                end do
            end do
        end do
        
        ! OLS: beta = (X'X)^(-1) X'Y
        XtX = matmul(transpose(X), X)
        XtY = matmul(transpose(X), Y)
        
        call resolver_sistema_multi(XtX, XtY, k*p+1, k, beta)
        
        intercepto = beta(1, :)
        do i = 1, k
            coeficientes(i, :) = beta(2:k*p+1, i)
        end do
    end subroutine estimar_var

    subroutine resolver_sistema_multi(A, B, n, m, X)
        integer, intent(in) :: n, m
        real(dp), intent(in) :: A(n, n), B(n, m)
        real(dp), intent(out) :: X(n, m)
        real(dp) :: A_temp(n, n), B_temp(n, m), factor
        integer :: i, j, k, col
        
        A_temp = A
        B_temp = B
        
        do k = 1, n-1
            do i = k+1, n
                if (abs(A_temp(k,k)) > 1.0e-12_dp) then
                    factor = A_temp(i, k) / A_temp(k, k)
                    A_temp(i, k:n) = A_temp(i, k:n) - factor * A_temp(k, k:n)
                    B_temp(i, :) = B_temp(i, :) - factor * B_temp(k, :)
                end if
            end do
        end do
        
        do col = 1, m
            do i = n, 1, -1
                X(i, col) = B_temp(i, col)
                do j = i+1, n
                    X(i, col) = X(i, col) - A_temp(i, j) * X(j, col)
                end do
                if (abs(A_temp(i,i)) > 1.0e-12_dp) then
                    X(i, col) = X(i, col) / A_temp(i, i)
                end if
            end do
        end do
    end subroutine resolver_sistema_multi

    subroutine prever_var(dados, n, k, p, coef, intercept, h, previsoes)
        integer, intent(in) :: n, k, p, h
        real(dp), intent(in) :: dados(n, k), coef(k, k*p), intercept(k)
        real(dp), intent(out) :: previsoes(h, k)
        real(dp) :: dados_ext(n+h, k)
        integer :: t, lag, j
        
        dados_ext(1:n, :) = dados
        
        do t = 1, h
            previsoes(t, :) = intercept
            do lag = 1, p
                do j = 1, k
                    previsoes(t, :) = previsoes(t, :) + coef(:, (lag-1)*k+j) * dados_ext(n+t-lag, j)
                end do
            end do
            dados_ext(n+t, :) = previsoes(t, :)
        end do
    end subroutine prever_var

end module var_modelo
