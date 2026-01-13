! ============================================================================
! MÓDULO 7: DISTRIBUIÇÕES DE PROBABILIDADE
! Autor: Luiz Tiago Wilcke
! ============================================================================
module distribuicoes
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
    real(dp), parameter :: pi = 3.14159265358979323846_dp
    
contains

    function pdf_normal(x, mu, sigma) result(p)
        real(dp), intent(in) :: x, mu, sigma
        real(dp) :: p
        p = exp(-0.5_dp * ((x - mu) / sigma)**2) / (sigma * sqrt(2.0_dp * pi))
    end function pdf_normal

    function cdf_normal(x, mu, sigma) result(p)
        real(dp), intent(in) :: x, mu, sigma
        real(dp) :: p, z
        z = (x - mu) / sigma
        p = 0.5_dp * (1.0_dp + erf(z / sqrt(2.0_dp)))
    end function cdf_normal

    function pdf_lognormal(x, mu, sigma) result(p)
        real(dp), intent(in) :: x, mu, sigma
        real(dp) :: p
        if (x <= 0.0_dp) then
            p = 0.0_dp
        else
            p = exp(-0.5_dp * ((log(x) - mu) / sigma)**2) / (x * sigma * sqrt(2.0_dp * pi))
        end if
    end function pdf_lognormal

    function pdf_t_student(x, nu) result(p)
        real(dp), intent(in) :: x, nu
        real(dp) :: p
        p = gamma((nu + 1.0_dp) / 2.0_dp) / (sqrt(nu * pi) * gamma(nu / 2.0_dp)) * &
            (1.0_dp + x**2 / nu)**(-(nu + 1.0_dp) / 2.0_dp)
    end function pdf_t_student

    function pdf_chi2(x, k) result(p)
        real(dp), intent(in) :: x
        integer, intent(in) :: k
        real(dp) :: p, k_dp
        k_dp = real(k, dp)
        if (x <= 0.0_dp) then
            p = 0.0_dp
        else
            p = (x**(k_dp/2.0_dp - 1.0_dp) * exp(-x/2.0_dp)) / (2.0_dp**(k_dp/2.0_dp) * gamma(k_dp/2.0_dp))
        end if
    end function pdf_chi2

    function pdf_exponencial(x, lambda) result(p)
        real(dp), intent(in) :: x, lambda
        real(dp) :: p
        if (x < 0.0_dp) then
            p = 0.0_dp
        else
            p = lambda * exp(-lambda * x)
        end if
    end function pdf_exponencial

    function pdf_gamma_dist(x, alpha, beta) result(p)
        real(dp), intent(in) :: x, alpha, beta
        real(dp) :: p
        if (x <= 0.0_dp) then
            p = 0.0_dp
        else
            p = (beta**alpha / gamma(alpha)) * x**(alpha - 1.0_dp) * exp(-beta * x)
        end if
    end function pdf_gamma_dist

    function pdf_beta(x, alpha, beta_param) result(p)
        real(dp), intent(in) :: x, alpha, beta_param
        real(dp) :: p, B
        if (x <= 0.0_dp .or. x >= 1.0_dp) then
            p = 0.0_dp
        else
            B = gamma(alpha) * gamma(beta_param) / gamma(alpha + beta_param)
            p = x**(alpha - 1.0_dp) * (1.0_dp - x)**(beta_param - 1.0_dp) / B
        end if
    end function pdf_beta

    subroutine gerar_normal(mu, sigma, n, amostras, semente)
        real(dp), intent(in) :: mu, sigma
        integer, intent(in) :: n, semente
        real(dp), intent(out) :: amostras(n)
        real(dp) :: u1, u2
        integer :: i
        integer, allocatable :: seed(:)
        integer :: seed_size
        
        call random_seed(size=seed_size)
        allocate(seed(seed_size))
        seed = semente
        call random_seed(put=seed)
        
        do i = 1, n, 2
            call random_number(u1)
            call random_number(u2)
            amostras(i) = mu + sigma * sqrt(-2.0_dp * log(u1)) * cos(2.0_dp * pi * u2)
            if (i + 1 <= n) then
                amostras(i+1) = mu + sigma * sqrt(-2.0_dp * log(u1)) * sin(2.0_dp * pi * u2)
            end if
        end do
        deallocate(seed)
    end subroutine gerar_normal

end module distribuicoes
