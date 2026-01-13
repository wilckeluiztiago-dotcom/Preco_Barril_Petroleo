! ============================================================================
! MÓDULO 35: REGRESSÃO QUANTÍLICA
! Autor: Luiz Tiago Wilcke
! ============================================================================
module regressao_quantilica
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
    
contains

    subroutine quantile_regression(y, X, n, k, tau, beta, max_iter)
        integer, intent(in) :: n, k, max_iter
        real(dp), intent(in) :: y(n), X(n, k), tau
        real(dp), intent(out) :: beta(k)
        real(dp) :: residuos(n), pesos(n), y_pred(n)
        integer :: iter, i
        
        beta = 0.0_dp
        
        do iter = 1, max_iter
            y_pred = matmul(X, beta)
            residuos = y - y_pred
            
            do i = 1, n
                if (residuos(i) >= 0.0_dp) then
                    pesos(i) = tau / max(abs(residuos(i)), 1.0e-6_dp)
                else
                    pesos(i) = (1.0_dp - tau) / max(abs(residuos(i)), 1.0e-6_dp)
                end if
            end do
            
            call wls_quantile(y, X, n, k, pesos, beta)
        end do
    end subroutine quantile_regression

    subroutine wls_quantile(y, X, n, k, pesos, beta)
        integer, intent(in) :: n, k
        real(dp), intent(in) :: y(n), X(n, k), pesos(n)
        real(dp), intent(out) :: beta(k)
        real(dp) :: XtWX(k, k), XtWY(k), XtWX_inv(k, k)
        integer :: i, j, l
        
        XtWX = 0.0_dp
        XtWY = 0.0_dp
        
        do i = 1, n
            do j = 1, k
                XtWY(j) = XtWY(j) + pesos(i) * X(i, j) * y(i)
                do l = 1, k
                    XtWX(j, l) = XtWX(j, l) + pesos(i) * X(i, j) * X(i, l)
                end do
            end do
        end do
        
        call inverter_matriz_qr(XtWX, k, XtWX_inv)
        beta = matmul(XtWX_inv, XtWY)
    end subroutine wls_quantile

    subroutine inverter_matriz_qr(A, n, A_inv)
        integer, intent(in) :: n
        real(dp), intent(in) :: A(n, n)
        real(dp), intent(out) :: A_inv(n, n)
        real(dp) :: A_temp(n, n), factor
        integer :: i, k
        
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
    end subroutine inverter_matriz_qr

end module regressao_quantilica
