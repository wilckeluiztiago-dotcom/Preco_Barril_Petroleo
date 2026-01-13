! ============================================================================
! MÓDULO 31: REGRESSÃO LINEAR
! Autor: Luiz Tiago Wilcke
! ============================================================================
module regressao_linear
    use estatistica_descritiva
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
    
contains

    subroutine ols(y, X, n, k, beta, residuos, r2, r2_ajustado)
        integer, intent(in) :: n, k
        real(dp), intent(in) :: y(n), X(n, k)
        real(dp), intent(out) :: beta(k), residuos(n), r2, r2_ajustado
        real(dp) :: XtX(k, k), XtY(k), XtX_inv(k, k), y_pred(n)
        real(dp) :: sst, sse, m_y
        
        XtX = matmul(transpose(X), X)
        XtY = matmul(transpose(X), y)
        
        call inverter_matriz(XtX, k, XtX_inv)
        beta = matmul(XtX_inv, XtY)
        
        y_pred = matmul(X, beta)
        residuos = y - y_pred
        
        m_y = media(y, n)
        sst = sum((y - m_y)**2)
        sse = sum(residuos**2)
        
        r2 = 1.0_dp - sse / sst
        r2_ajustado = 1.0_dp - (1.0_dp - r2) * real(n - 1, dp) / real(n - k, dp)
    end subroutine ols

    subroutine gls(y, X, n, k, omega, beta)
        integer, intent(in) :: n, k
        real(dp), intent(in) :: y(n), X(n, k), omega(n, n)
        real(dp), intent(out) :: beta(k)
        real(dp) :: omega_inv(n, n), XtOX(k, k), XtOY(k), XtOX_inv(k, k)
        
        call inverter_matriz(omega, n, omega_inv)
        XtOX = matmul(matmul(transpose(X), omega_inv), X)
        XtOY = matmul(matmul(transpose(X), omega_inv), y)
        
        call inverter_matriz(XtOX, k, XtOX_inv)
        beta = matmul(XtOX_inv, XtOY)
    end subroutine gls

    subroutine wls(y, X, n, k, pesos, beta)
        integer, intent(in) :: n, k
        real(dp), intent(in) :: y(n), X(n, k), pesos(n)
        real(dp), intent(out) :: beta(k)
        real(dp) :: W(n, n), XtWX(k, k), XtWY(k), XtWX_inv(k, k)
        integer :: i
        
        W = 0.0_dp
        do i = 1, n
            W(i, i) = pesos(i)
        end do
        
        XtWX = matmul(matmul(transpose(X), W), X)
        XtWY = matmul(matmul(transpose(X), W), y)
        
        call inverter_matriz(XtWX, k, XtWX_inv)
        beta = matmul(XtWX_inv, XtWY)
    end subroutine wls

    subroutine inverter_matriz(A, n, A_inv)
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
    end subroutine inverter_matriz

end module regressao_linear
