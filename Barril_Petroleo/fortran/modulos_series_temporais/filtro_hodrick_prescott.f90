! ============================================================================
! MÓDULO 29: FILTRO HODRICK-PRESCOTT
! Autor: Luiz Tiago Wilcke
! ============================================================================
module filtro_hodrick_prescott
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
    
contains

    subroutine aplicar_filtro_hp(dados, n, lambda, tendencia, ciclo)
        integer, intent(in) :: n
        real(dp), intent(in) :: dados(n), lambda
        real(dp), intent(out) :: tendencia(n), ciclo(n)
        real(dp) :: A(n, n), b(n)
        integer :: i
        
        ! Construir matriz A = I + lambda * K'K
        A = 0.0_dp
        do i = 1, n
            A(i, i) = 1.0_dp
        end do
        
        ! Adicionar componente de suavidade
        do i = 1, n - 2
            A(i, i) = A(i, i) + lambda
            A(i, i+1) = A(i, i+1) - 2.0_dp * lambda
            A(i, i+2) = A(i, i+2) + lambda
            
            A(i+1, i) = A(i+1, i) - 2.0_dp * lambda
            A(i+1, i+1) = A(i+1, i+1) + 4.0_dp * lambda
            A(i+1, i+2) = A(i+1, i+2) - 2.0_dp * lambda
            
            A(i+2, i) = A(i+2, i) + lambda
            A(i+2, i+1) = A(i+2, i+1) - 2.0_dp * lambda
            A(i+2, i+2) = A(i+2, i+2) + lambda
        end do
        
        b = dados
        call resolver_sistema_hp(A, b, n, tendencia)
        ciclo = dados - tendencia
    end subroutine aplicar_filtro_hp

    subroutine resolver_sistema_hp(A, b, n, x)
        integer, intent(in) :: n
        real(dp), intent(in) :: A(n, n), b(n)
        real(dp), intent(out) :: x(n)
        real(dp) :: A_temp(n, n), b_temp(n), factor
        integer :: i, j, k
        
        A_temp = A
        b_temp = b
        
        do k = 1, n-1
            do i = k+1, n
                if (abs(A_temp(k, k)) > 1.0e-12_dp) then
                    factor = A_temp(i, k) / A_temp(k, k)
                    A_temp(i, :) = A_temp(i, :) - factor * A_temp(k, :)
                    b_temp(i) = b_temp(i) - factor * b_temp(k)
                end if
            end do
        end do
        
        do i = n, 1, -1
            x(i) = b_temp(i)
            do j = i+1, n
                x(i) = x(i) - A_temp(i, j) * x(j)
            end do
            if (abs(A_temp(i, i)) > 1.0e-12_dp) then
                x(i) = x(i) / A_temp(i, i)
            end if
        end do
    end subroutine resolver_sistema_hp

end module filtro_hodrick_prescott
