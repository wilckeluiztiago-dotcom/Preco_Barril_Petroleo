! ============================================================================
! MÓDULO 23: DECOMPOSIÇÃO SAZONAL
! Autor: Luiz Tiago Wilcke
! ============================================================================
module decomposicao_sazonal
    use estatistica_descritiva
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
    
contains

    subroutine decomposicao_aditiva(dados, n, periodo, tendencia, sazonal, residuo)
        integer, intent(in) :: n, periodo
        real(dp), intent(in) :: dados(n)
        real(dp), intent(out) :: tendencia(n), sazonal(n), residuo(n)
        real(dp) :: indices_sazonais(periodo)
        integer :: i, j, k
        
        ! Média móvel centrada para tendência
        call media_movel_centrada(dados, n, periodo, tendencia)
        
        ! Calcular índices sazonais
        indices_sazonais = 0.0_dp
        do i = 1, periodo
            k = 0
            do j = i, n, periodo
                if (tendencia(j) /= 0.0_dp) then
                    indices_sazonais(i) = indices_sazonais(i) + (dados(j) - tendencia(j))
                    k = k + 1
                end if
            end do
            if (k > 0) indices_sazonais(i) = indices_sazonais(i) / real(k, dp)
        end do
        
        ! Normalizar índices sazonais
        indices_sazonais = indices_sazonais - media(indices_sazonais, periodo)
        
        ! Aplicar componente sazonal
        do i = 1, n
            j = mod(i - 1, periodo) + 1
            sazonal(i) = indices_sazonais(j)
        end do
        
        ! Resíduo
        residuo = dados - tendencia - sazonal
    end subroutine decomposicao_aditiva

    subroutine media_movel_centrada(dados, n, janela, resultado)
        integer, intent(in) :: n, janela
        real(dp), intent(in) :: dados(n)
        real(dp), intent(out) :: resultado(n)
        integer :: i, j, inicio, fim, metade
        
        metade = janela / 2
        resultado = 0.0_dp
        
        do i = 1, n
            inicio = max(1, i - metade)
            fim = min(n, i + metade)
            resultado(i) = sum(dados(inicio:fim)) / real(fim - inicio + 1, dp)
        end do
    end subroutine media_movel_centrada

end module decomposicao_sazonal
