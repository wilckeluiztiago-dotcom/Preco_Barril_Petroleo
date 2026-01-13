! ============================================================================
! MÓDULO 10: MATRIZ DE COVARIÂNCIA
! Autor: Luiz Tiago Wilcke
! ============================================================================
module matriz_covariancia
    use estatistica_descritiva
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
    
contains

    subroutine calcular_matriz_cov(dados, n, m, matriz_cov)
        integer, intent(in) :: n, m
        real(dp), intent(in) :: dados(n, m)
        real(dp), intent(out) :: matriz_cov(m, m)
        real(dp) :: medias(m)
        integer :: i, j, k
        
        do i = 1, m
            medias(i) = media(dados(:, i), n)
        end do
        
        do i = 1, m
            do j = 1, m
                matriz_cov(i, j) = 0.0_dp
                do k = 1, n
                    matriz_cov(i, j) = matriz_cov(i, j) + (dados(k, i) - medias(i)) * (dados(k, j) - medias(j))
                end do
                matriz_cov(i, j) = matriz_cov(i, j) / real(n - 1, dp)
            end do
        end do
    end subroutine calcular_matriz_cov

    subroutine shrinkage_ledoit_wolf(dados, n, m, matriz_cov_shrink)
        integer, intent(in) :: n, m
        real(dp), intent(in) :: dados(n, m)
        real(dp), intent(out) :: matriz_cov_shrink(m, m)
        real(dp) :: matriz_cov(m, m), matriz_alvo(m, m), delta, gamma, shrink_intensity
        integer :: i, j
        
        call calcular_matriz_cov(dados, n, m, matriz_cov)
        
        matriz_alvo = 0.0_dp
        delta = 0.0_dp
        do i = 1, m
            matriz_alvo(i, i) = matriz_cov(i, i)
            delta = delta + matriz_cov(i, i)
        end do
        delta = delta / real(m, dp)
        
        gamma = 0.0_dp
        do i = 1, m
            do j = 1, m
                gamma = gamma + (matriz_cov(i, j) - matriz_alvo(i, j))**2
            end do
        end do
        
        shrink_intensity = min(1.0_dp, gamma / (real(n, dp) * delta**2))
        
        matriz_cov_shrink = (1.0_dp - shrink_intensity) * matriz_cov + shrink_intensity * matriz_alvo
    end subroutine shrinkage_ledoit_wolf

end module matriz_covariancia
