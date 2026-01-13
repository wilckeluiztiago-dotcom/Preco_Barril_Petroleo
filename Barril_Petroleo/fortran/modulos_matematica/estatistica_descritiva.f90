! ============================================================================
! MÓDULO 6: ESTATÍSTICA DESCRITIVA
! Autor: Luiz Tiago Wilcke
! ============================================================================
module estatistica_descritiva
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
    
contains

    function media(dados, n) result(m)
        integer, intent(in) :: n
        real(dp), intent(in) :: dados(n)
        real(dp) :: m
        m = sum(dados) / real(n, dp)
    end function media

    function variancia(dados, n) result(v)
        integer, intent(in) :: n
        real(dp), intent(in) :: dados(n)
        real(dp) :: v, m
        m = media(dados, n)
        v = sum((dados - m)**2) / real(n - 1, dp)
    end function variancia

    function desvio_padrao(dados, n) result(dp_val)
        integer, intent(in) :: n
        real(dp), intent(in) :: dados(n)
        real(dp) :: dp_val
        dp_val = sqrt(variancia(dados, n))
    end function desvio_padrao

    function assimetria(dados, n) result(sk)
        integer, intent(in) :: n
        real(dp), intent(in) :: dados(n)
        real(dp) :: sk, m, s
        m = media(dados, n)
        s = desvio_padrao(dados, n)
        sk = sum(((dados - m)/s)**3) / real(n, dp)
    end function assimetria

    function curtose(dados, n) result(ku)
        integer, intent(in) :: n
        real(dp), intent(in) :: dados(n)
        real(dp) :: ku, m, s
        m = media(dados, n)
        s = desvio_padrao(dados, n)
        ku = sum(((dados - m)/s)**4) / real(n, dp) - 3.0_dp
    end function curtose

    function mediana(dados, n) result(med)
        integer, intent(in) :: n
        real(dp), intent(in) :: dados(n)
        real(dp) :: med, dados_ord(n)
        dados_ord = dados
        call ordenar(dados_ord, n)
        if (mod(n, 2) == 0) then
            med = (dados_ord(n/2) + dados_ord(n/2 + 1)) / 2.0_dp
        else
            med = dados_ord((n + 1) / 2)
        end if
    end function mediana

    subroutine ordenar(dados, n)
        integer, intent(in) :: n
        real(dp), intent(inout) :: dados(n)
        real(dp) :: temp
        integer :: i, j
        do i = 1, n-1
            do j = i+1, n
                if (dados(j) < dados(i)) then
                    temp = dados(i)
                    dados(i) = dados(j)
                    dados(j) = temp
                end if
            end do
        end do
    end subroutine ordenar

    function quantil(dados, n, p) result(q)
        integer, intent(in) :: n
        real(dp), intent(in) :: dados(n), p
        real(dp) :: q, dados_ord(n), pos
        integer :: k
        dados_ord = dados
        call ordenar(dados_ord, n)
        pos = p * real(n - 1, dp) + 1.0_dp
        k = int(pos)
        if (k >= n) then
            q = dados_ord(n)
        else
            q = dados_ord(k) + (pos - real(k, dp)) * (dados_ord(k+1) - dados_ord(k))
        end if
    end function quantil

    function covariancia(dados_x, dados_y, n) result(cov)
        integer, intent(in) :: n
        real(dp), intent(in) :: dados_x(n), dados_y(n)
        real(dp) :: cov, mx, my
        mx = media(dados_x, n)
        my = media(dados_y, n)
        cov = sum((dados_x - mx) * (dados_y - my)) / real(n - 1, dp)
    end function covariancia

end module estatistica_descritiva
