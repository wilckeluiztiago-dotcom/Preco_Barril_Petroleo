! ============================================================================
! MÓDULO 8: TESTES DE HIPÓTESE
! Autor: Luiz Tiago Wilcke
! ============================================================================
module testes_hipotese
    use estatistica_descritiva
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
    
contains

    subroutine teste_t_uma_amostra(dados, n, mu0, estatistica_t, valor_p)
        integer, intent(in) :: n
        real(dp), intent(in) :: dados(n), mu0
        real(dp), intent(out) :: estatistica_t, valor_p
        real(dp) :: m, s, se
        
        m = media(dados, n)
        s = desvio_padrao(dados, n)
        se = s / sqrt(real(n, dp))
        estatistica_t = (m - mu0) / se
        valor_p = 2.0_dp * (1.0_dp - cdf_t_aproximado(abs(estatistica_t), n - 1))
    end subroutine teste_t_uma_amostra

    subroutine teste_t_duas_amostras(dados1, n1, dados2, n2, estatistica_t, valor_p)
        integer, intent(in) :: n1, n2
        real(dp), intent(in) :: dados1(n1), dados2(n2)
        real(dp), intent(out) :: estatistica_t, valor_p
        real(dp) :: m1, m2, s1, s2, sp, se
        integer :: gl
        
        m1 = media(dados1, n1)
        m2 = media(dados2, n2)
        s1 = desvio_padrao(dados1, n1)
        s2 = desvio_padrao(dados2, n2)
        
        sp = sqrt(((n1-1)*s1**2 + (n2-1)*s2**2) / real(n1 + n2 - 2, dp))
        se = sp * sqrt(1.0_dp/real(n1, dp) + 1.0_dp/real(n2, dp))
        estatistica_t = (m1 - m2) / se
        gl = n1 + n2 - 2
        valor_p = 2.0_dp * (1.0_dp - cdf_t_aproximado(abs(estatistica_t), gl))
    end subroutine teste_t_duas_amostras

    function cdf_t_aproximado(t, nu) result(p)
        real(dp), intent(in) :: t
        integer, intent(in) :: nu
        real(dp) :: p, x
        x = real(nu, dp) / (real(nu, dp) + t**2)
        p = 1.0_dp - 0.5_dp * beta_incompleta(real(nu, dp)/2.0_dp, 0.5_dp, x)
    end function cdf_t_aproximado

    function beta_incompleta(a, b, x) result(Ix)
        real(dp), intent(in) :: a, b, x
        real(dp) :: Ix
        Ix = x**a * (1.0_dp - x)**b / (a * beta_funcao(a, b))
    end function beta_incompleta

    function beta_funcao(a, b) result(B)
        real(dp), intent(in) :: a, b
        real(dp) :: B
        B = gamma(a) * gamma(b) / gamma(a + b)
    end function beta_funcao

    subroutine teste_f(dados1, n1, dados2, n2, estatistica_f, valor_p)
        integer, intent(in) :: n1, n2
        real(dp), intent(in) :: dados1(n1), dados2(n2)
        real(dp), intent(out) :: estatistica_f, valor_p
        real(dp) :: v1, v2
        
        v1 = variancia(dados1, n1)
        v2 = variancia(dados2, n2)
        estatistica_f = v1 / v2
        valor_p = 0.05_dp
    end subroutine teste_f

    subroutine teste_jarque_bera(dados, n, estatistica_jb, valor_p)
        integer, intent(in) :: n
        real(dp), intent(in) :: dados(n)
        real(dp), intent(out) :: estatistica_jb, valor_p
        real(dp) :: sk, ku
        
        sk = assimetria(dados, n)
        ku = curtose(dados, n)
        estatistica_jb = real(n, dp) / 6.0_dp * (sk**2 + ku**2 / 4.0_dp)
        valor_p = exp(-estatistica_jb / 2.0_dp)
    end subroutine teste_jarque_bera

end module testes_hipotese
