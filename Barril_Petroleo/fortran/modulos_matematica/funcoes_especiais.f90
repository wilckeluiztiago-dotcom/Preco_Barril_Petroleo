! ============================================================================
! MÓDULO 12: FUNÇÕES ESPECIAIS
! Autor: Luiz Tiago Wilcke
! ============================================================================
module funcoes_especiais
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
    real(dp), parameter :: pi = 3.14159265358979323846_dp
    
contains

    function gamma_funcao(x) result(g)
        real(dp), intent(in) :: x
        real(dp) :: g
        g = gamma(x)
    end function gamma_funcao

    function beta_funcao(a, b) result(B)
        real(dp), intent(in) :: a, b
        real(dp) :: B
        B = gamma(a) * gamma(b) / gamma(a + b)
    end function beta_funcao

    function digamma(x) result(psi)
        real(dp), intent(in) :: x
        real(dp) :: psi, z
        integer :: k
        
        z = x
        psi = 0.0_dp
        
        do while (z < 6.0_dp)
            psi = psi - 1.0_dp / z
            z = z + 1.0_dp
        end do
        
        psi = psi + log(z) - 1.0_dp/(2.0_dp*z) - 1.0_dp/(12.0_dp*z**2) + 1.0_dp/(120.0_dp*z**4)
    end function digamma

    function bessel_j0(x) result(j0)
        real(dp), intent(in) :: x
        real(dp) :: j0
        j0 = bessel_j0(x)
    end function bessel_j0

    function erf_funcao(x) result(e)
        real(dp), intent(in) :: x
        real(dp) :: e
        e = erf(x)
    end function erf_funcao

    function erfc_funcao(x) result(e)
        real(dp), intent(in) :: x
        real(dp) :: e
        e = erfc(x)
    end function erfc_funcao

    function gamma_incompleta_inferior(a, x) result(g)
        real(dp), intent(in) :: a, x
        real(dp) :: g, soma, termo
        integer :: n
        
        if (x < 0.0_dp) then
            g = 0.0_dp
            return
        end if
        
        soma = 0.0_dp
        termo = 1.0_dp / a
        
        do n = 0, 100
            soma = soma + termo
            termo = termo * x / (a + real(n + 1, dp))
            if (abs(termo) < 1.0e-12_dp) exit
        end do
        
        g = x**a * exp(-x) * soma
    end function gamma_incompleta_inferior

    function fatorial(n) result(f)
        integer, intent(in) :: n
        real(dp) :: f
        integer :: i
        f = 1.0_dp
        do i = 2, n
            f = f * real(i, dp)
        end do
    end function fatorial

    function combinacao(n, k) result(c)
        integer, intent(in) :: n, k
        real(dp) :: c
        c = fatorial(n) / (fatorial(k) * fatorial(n - k))
    end function combinacao

end module funcoes_especiais
