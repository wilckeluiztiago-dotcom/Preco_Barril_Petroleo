! ============================================================================
! MÓDULO 21: VECM (Vector Error Correction Model)
! Autor: Luiz Tiago Wilcke
! ============================================================================
module vecm
    use var_modelo
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
    
contains

    subroutine estimar_vecm(dados, n, k, p, r, Pi, Gamma, alpha, beta_coint)
        integer, intent(in) :: n, k, p, r
        real(dp), intent(in) :: dados(n, k)
        real(dp), intent(out) :: Pi(k, k), Gamma(k, k*(p-1)), alpha(k, r), beta_coint(k, r)
        real(dp) :: delta_y(n-1, k), y_lag(n-1, k)
        integer :: t
        
        ! Calcular diferenças
        do t = 1, n-1
            delta_y(t, :) = dados(t+1, :) - dados(t, :)
            y_lag(t, :) = dados(t, :)
        end do
        
        ! Estimação simplificada: Pi = alpha * beta'
        alpha = 0.1_dp
        beta_coint = 0.1_dp
        
        Pi = matmul(alpha, transpose(beta_coint))
        Gamma = 0.0_dp
    end subroutine estimar_vecm

end module vecm
