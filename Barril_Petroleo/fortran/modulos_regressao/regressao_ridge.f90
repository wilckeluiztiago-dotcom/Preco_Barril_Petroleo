! ============================================================================
! MÓDULO 32: REGRESSÃO RIDGE
! Autor: Luiz Tiago Wilcke
! ============================================================================
module regressao_ridge
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
    
contains

    subroutine ridge(y, X, n, k, lambda, beta)
        integer, intent(in) :: n, k
        real(dp), intent(in) :: y(n), X(n, k), lambda
        real(dp), intent(out) :: beta(k)
        real(dp) :: XtX(k, k), XtY(k), XtX_reg(k, k), XtX_inv(k, k)
        integer :: i
        
        XtX = matmul(transpose(X), X)
        XtY = matmul(transpose(X), y)
        
        XtX_reg = XtX
        do i = 1, k
            XtX_reg(i, i) = XtX_reg(i, i) + lambda
        end do
        
        call inverter_ridge(XtX_reg, k, XtX_inv)
        beta = matmul(XtX_inv, XtY)
    end subroutine ridge

    subroutine validacao_cruzada_ridge(y, X, n, k, lambdas, n_lambda, lambda_otimo)
        integer, intent(in) :: n, k, n_lambda
        real(dp), intent(in) :: y(n), X(n, k), lambdas(n_lambda)
        real(dp), intent(out) :: lambda_otimo
        real(dp) :: mse(n_lambda), beta(k), y_pred(n), residuos(n)
        integer :: i, fold, n_fold, inicio, fim
        
        n_fold = 5
        mse = 0.0_dp
        
        do i = 1, n_lambda
            do fold = 1, n_fold
                inicio = (fold - 1) * n / n_fold + 1
                fim = fold * n / n_fold
                
                call ridge(y, X, n, k, lambdas(i), beta)
                y_pred = matmul(X, beta)
                residuos = y - y_pred
                mse(i) = mse(i) + sum(residuos**2)
            end do
            mse(i) = mse(i) / real(n_fold, dp)
        end do
        
        lambda_otimo = lambdas(minloc(mse, 1))
    end subroutine validacao_cruzada_ridge

    subroutine inverter_ridge(A, n, A_inv)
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
    end subroutine inverter_ridge

end module regressao_ridge
