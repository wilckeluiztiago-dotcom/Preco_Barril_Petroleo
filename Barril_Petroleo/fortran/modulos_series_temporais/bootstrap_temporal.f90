! ============================================================================
! MÓDULO 28: BOOTSTRAP TEMPORAL
! Autor: Luiz Tiago Wilcke
! ============================================================================
module bootstrap_temporal
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
    
contains

    subroutine block_bootstrap(dados, n, tamanho_bloco, n_boot, amostras_boot)
        integer, intent(in) :: n, tamanho_bloco, n_boot
        real(dp), intent(in) :: dados(n)
        real(dp), intent(out) :: amostras_boot(n_boot, n)
        integer :: b, i, inicio, num_blocos
        real(dp) :: u
        
        num_blocos = n / tamanho_bloco
        
        do b = 1, n_boot
            i = 1
            do while (i <= n)
                call random_number(u)
                inicio = int(u * real(n - tamanho_bloco + 1, dp)) + 1
                do while (i <= n .and. i <= inicio + tamanho_bloco - 1)
                    amostras_boot(b, i) = dados(min(inicio + i - 1, n))
                    i = i + 1
                end do
            end do
        end do
    end subroutine block_bootstrap

    subroutine stationary_bootstrap(dados, n, prob_param, n_boot, amostras_boot)
        integer, intent(in) :: n, n_boot
        real(dp), intent(in) :: dados(n), prob_param
        real(dp), intent(out) :: amostras_boot(n_boot, n)
        integer :: b, i, j
        real(dp) :: u
        
        do b = 1, n_boot
            call random_number(u)
            j = int(u * real(n, dp)) + 1
            
            do i = 1, n
                amostras_boot(b, i) = dados(j)
                call random_number(u)
                if (u < prob_param) then
                    call random_number(u)
                    j = int(u * real(n, dp)) + 1
                else
                    j = j + 1
                    if (j > n) j = 1
                end if
            end do
        end do
    end subroutine stationary_bootstrap

end module bootstrap_temporal
