! ============================================================================
! MÓDULO 9: CORRELAÇÃO
! Autor: Luiz Tiago Wilcke
! ============================================================================
module correlacao
    use estatistica_descritiva
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
    
contains

    function correlacao_pearson(x, y, n) result(r)
        integer, intent(in) :: n
        real(dp), intent(in) :: x(n), y(n)
        real(dp) :: r, mx, my, sx, sy, cov
        
        mx = media(x, n)
        my = media(y, n)
        sx = desvio_padrao(x, n)
        sy = desvio_padrao(y, n)
        cov = covariancia(x, y, n)
        r = cov / (sx * sy)
    end function correlacao_pearson

    function correlacao_spearman(x, y, n) result(rho)
        integer, intent(in) :: n
        real(dp), intent(in) :: x(n), y(n)
        real(dp) :: rho, rx(n), ry(n), d2
        integer :: i
        
        call calcular_ranks(x, n, rx)
        call calcular_ranks(y, n, ry)
        
        d2 = 0.0_dp
        do i = 1, n
            d2 = d2 + (rx(i) - ry(i))**2
        end do
        rho = 1.0_dp - 6.0_dp * d2 / (real(n, dp) * (real(n, dp)**2 - 1.0_dp))
    end function correlacao_spearman

    subroutine calcular_ranks(dados, n, ranks)
        integer, intent(in) :: n
        real(dp), intent(in) :: dados(n)
        real(dp), intent(out) :: ranks(n)
        integer :: i, j, ordem(n)
        real(dp) :: dados_temp(n)
        
        dados_temp = dados
        do i = 1, n
            ordem(i) = i
        end do
        
        do i = 1, n-1
            do j = i+1, n
                if (dados_temp(j) < dados_temp(i)) then
                    call trocar_real(dados_temp(i), dados_temp(j))
                    call trocar_int(ordem(i), ordem(j))
                end if
            end do
        end do
        
        do i = 1, n
            ranks(ordem(i)) = real(i, dp)
        end do
    end subroutine calcular_ranks

    subroutine trocar_real(a, b)
        real(dp), intent(inout) :: a, b
        real(dp) :: temp
        temp = a; a = b; b = temp
    end subroutine trocar_real

    subroutine trocar_int(a, b)
        integer, intent(inout) :: a, b
        integer :: temp
        temp = a; a = b; b = temp
    end subroutine trocar_int

    function correlacao_kendall(x, y, n) result(tau)
        integer, intent(in) :: n
        real(dp), intent(in) :: x(n), y(n)
        real(dp) :: tau
        integer :: concordantes, discordantes, i, j
        
        concordantes = 0
        discordantes = 0
        
        do i = 1, n-1
            do j = i+1, n
                if ((x(j) - x(i)) * (y(j) - y(i)) > 0.0_dp) then
                    concordantes = concordantes + 1
                else if ((x(j) - x(i)) * (y(j) - y(i)) < 0.0_dp) then
                    discordantes = discordantes + 1
                end if
            end do
        end do
        
        tau = real(concordantes - discordantes, dp) / (real(n, dp) * real(n - 1, dp) / 2.0_dp)
    end function correlacao_kendall

    subroutine matriz_correlacao(dados, n, m, matriz_corr)
        integer, intent(in) :: n, m
        real(dp), intent(in) :: dados(n, m)
        real(dp), intent(out) :: matriz_corr(m, m)
        integer :: i, j
        
        do i = 1, m
            do j = 1, m
                matriz_corr(i, j) = correlacao_pearson(dados(:, i), dados(:, j), n)
            end do
        end do
    end subroutine matriz_correlacao

    function autocorrelacao(dados, n, lag) result(acf)
        integer, intent(in) :: n, lag
        real(dp), intent(in) :: dados(n)
        real(dp) :: acf, m, var_val, soma
        integer :: i
        
        m = media(dados, n)
        var_val = variancia(dados, n)
        
        soma = 0.0_dp
        do i = 1, n - lag
            soma = soma + (dados(i) - m) * (dados(i + lag) - m)
        end do
        
        acf = soma / (real(n - lag, dp) * var_val)
    end function autocorrelacao

end module correlacao
