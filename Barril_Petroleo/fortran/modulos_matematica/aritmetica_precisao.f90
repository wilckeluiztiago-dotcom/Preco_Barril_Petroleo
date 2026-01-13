! ============================================================================
! MÓDULO 14: ARITMÉTICA DE PRECISÃO
! Autor: Luiz Tiago Wilcke
! ============================================================================
module aritmetica_precisao
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
    integer, parameter :: qp = selected_real_kind(33, 4931)
    
contains

    function erro_relativo(valor_exato, valor_aprox) result(erro)
        real(dp), intent(in) :: valor_exato, valor_aprox
        real(dp) :: erro
        
        if (abs(valor_exato) < 1.0e-15_dp) then
            erro = abs(valor_aprox)
        else
            erro = abs((valor_exato - valor_aprox) / valor_exato)
        end if
    end function erro_relativo

    function erro_absoluto(valor_exato, valor_aprox) result(erro)
        real(dp), intent(in) :: valor_exato, valor_aprox
        real(dp) :: erro
        erro = abs(valor_exato - valor_aprox)
    end function erro_absoluto

    function soma_kahan(dados, n) result(soma)
        integer, intent(in) :: n
        real(dp), intent(in) :: dados(n)
        real(dp) :: soma, c, y, t
        integer :: i
        
        soma = 0.0_dp
        c = 0.0_dp
        
        do i = 1, n
            y = dados(i) - c
            t = soma + y
            c = (t - soma) - y
            soma = t
        end do
    end function soma_kahan

    function produto_compensado(dados, n) result(prod)
        integer, intent(in) :: n
        real(dp), intent(in) :: dados(n)
        real(dp) :: prod, log_prod
        integer :: i
        
        log_prod = 0.0_dp
        do i = 1, n
            if (dados(i) > 0.0_dp) then
                log_prod = log_prod + log(dados(i))
            end if
        end do
        prod = exp(log_prod)
    end function produto_compensado

    subroutine normalizar_vetor(v, n)
        integer, intent(in) :: n
        real(dp), intent(inout) :: v(n)
        real(dp) :: norma
        integer :: i
        
        norma = sqrt(sum(v**2))
        if (norma > 1.0e-15_dp) then
            v = v / norma
        end if
    end subroutine normalizar_vetor

    function verificar_simetria(matriz, n, tol) result(eh_simetrica)
        integer, intent(in) :: n
        real(dp), intent(in) :: matriz(n, n), tol
        logical :: eh_simetrica
        integer :: i, j
        
        eh_simetrica = .true.
        do i = 1, n
            do j = i + 1, n
                if (abs(matriz(i, j) - matriz(j, i)) > tol) then
                    eh_simetrica = .false.
                    return
                end if
            end do
        end do
    end function verificar_simetria

    function numero_condicao(matriz, n) result(cond)
        integer, intent(in) :: n
        real(dp), intent(in) :: matriz(n, n)
        real(dp) :: cond, norma_1, norma_inf
        integer :: i, j
        real(dp) :: soma_col, soma_lin
        
        norma_1 = 0.0_dp
        norma_inf = 0.0_dp
        
        do j = 1, n
            soma_col = 0.0_dp
            do i = 1, n
                soma_col = soma_col + abs(matriz(i, j))
            end do
            if (soma_col > norma_1) norma_1 = soma_col
        end do
        
        do i = 1, n
            soma_lin = 0.0_dp
            do j = 1, n
                soma_lin = soma_lin + abs(matriz(i, j))
            end do
            if (soma_lin > norma_inf) norma_inf = soma_lin
        end do
        
        cond = norma_1 * norma_inf
    end function numero_condicao

end module aritmetica_precisao
