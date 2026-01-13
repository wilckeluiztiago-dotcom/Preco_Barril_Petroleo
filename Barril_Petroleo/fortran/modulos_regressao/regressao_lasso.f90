! ============================================================================
! MÓDULO 33: REGRESSÃO LASSO
! Autor: Luiz Tiago Wilcke
! ============================================================================
module regressao_lasso
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
    
contains

    subroutine lasso(y, X, n, k, lambda, beta, max_iter, tol)
        integer, intent(in) :: n, k, max_iter
        real(dp), intent(in) :: y(n), X(n, k), lambda, tol
        real(dp), intent(out) :: beta(k)
        real(dp) :: beta_old(k), residuos(n), rho, z
        integer :: iter, j
        
        beta = 0.0_dp
        
        do iter = 1, max_iter
            beta_old = beta
            
            do j = 1, k
                residuos = y - matmul(X, beta) + X(:, j) * beta(j)
                rho = dot_product(X(:, j), residuos)
                z = sum(X(:, j)**2)
                
                beta(j) = soft_threshold(rho, lambda) / z
            end do
            
            if (sum(abs(beta - beta_old)) < tol) exit
        end do
    end subroutine lasso

    function soft_threshold(x, lambda) result(st)
        real(dp), intent(in) :: x, lambda
        real(dp) :: st
        
        if (x > lambda) then
            st = x - lambda
        else if (x < -lambda) then
            st = x + lambda
        else
            st = 0.0_dp
        end if
    end function soft_threshold

end module regressao_lasso
