! ============================================================================
! MÓDULO 34: ELASTIC NET
! Autor: Luiz Tiago Wilcke
! ============================================================================
module elastic_net
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
    
contains

    subroutine elastic_net_regressao(y, X, n, k, lambda1, lambda2, beta, max_iter, tol)
        integer, intent(in) :: n, k, max_iter
        real(dp), intent(in) :: y(n), X(n, k), lambda1, lambda2, tol
        real(dp), intent(out) :: beta(k)
        real(dp) :: beta_old(k), residuos(n), rho, z
        integer :: iter, j
        
        beta = 0.0_dp
        
        do iter = 1, max_iter
            beta_old = beta
            
            do j = 1, k
                residuos = y - matmul(X, beta) + X(:, j) * beta(j)
                rho = dot_product(X(:, j), residuos)
                z = sum(X(:, j)**2) + lambda2
                
                beta(j) = soft_threshold_en(rho, lambda1) / z
            end do
            
            if (sum(abs(beta - beta_old)) < tol) exit
        end do
    end subroutine elastic_net_regressao

    function soft_threshold_en(x, lambda) result(st)
        real(dp), intent(in) :: x, lambda
        real(dp) :: st
        
        if (x > lambda) then
            st = x - lambda
        else if (x < -lambda) then
            st = x + lambda
        else
            st = 0.0_dp
        end if
    end function soft_threshold_en

end module elastic_net
