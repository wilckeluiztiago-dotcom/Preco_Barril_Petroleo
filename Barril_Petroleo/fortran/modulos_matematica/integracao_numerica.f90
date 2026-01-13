! ============================================================================
! MÓDULO 2: INTEGRAÇÃO NUMÉRICA
! Autor: Luiz Tiago Wilcke
! Descrição: Métodos de integração numérica (Simpson, Gauss-Legendre, Monte Carlo)
! ============================================================================
module integracao_numerica
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
    real(dp), parameter :: pi = 3.14159265358979323846_dp
    
    ! Interface abstrata para funções a integrar
    abstract interface
        function funcao_integrando(x) result(fx)
            import :: dp
            real(dp), intent(in) :: x
            real(dp) :: fx
        end function funcao_integrando
    end interface
    
contains

    ! ------------------------------------------------------------------------
    ! Regra do Trapézio Composta
    ! ------------------------------------------------------------------------
    function integral_trapezio(funcao, limite_inferior, limite_superior, num_intervalos) result(integral)
        procedure(funcao_integrando) :: funcao
        real(dp), intent(in) :: limite_inferior, limite_superior
        integer, intent(in) :: num_intervalos
        real(dp) :: integral
        
        real(dp) :: passo, x_atual, soma
        integer :: i
        
        passo = (limite_superior - limite_inferior) / real(num_intervalos, dp)
        soma = 0.5_dp * (funcao(limite_inferior) + funcao(limite_superior))
        
        do i = 1, num_intervalos - 1
            x_atual = limite_inferior + real(i, dp) * passo
            soma = soma + funcao(x_atual)
        end do
        
        integral = soma * passo
        
    end function integral_trapezio

    ! ------------------------------------------------------------------------
    ! Regra de Simpson Composta
    ! ------------------------------------------------------------------------
    function integral_simpson(funcao, limite_inferior, limite_superior, num_intervalos) result(integral)
        procedure(funcao_integrando) :: funcao
        real(dp), intent(in) :: limite_inferior, limite_superior
        integer, intent(in) :: num_intervalos
        real(dp) :: integral
        
        real(dp) :: passo, x_atual, soma_pares, soma_impares
        integer :: i, n
        
        n = num_intervalos
        if (mod(n, 2) /= 0) n = n + 1
        
        passo = (limite_superior - limite_inferior) / real(n, dp)
        soma_pares = 0.0_dp
        soma_impares = 0.0_dp
        
        do i = 1, n - 1
            x_atual = limite_inferior + real(i, dp) * passo
            if (mod(i, 2) == 0) then
                soma_pares = soma_pares + funcao(x_atual)
            else
                soma_impares = soma_impares + funcao(x_atual)
            end if
        end do
        
        integral = (passo / 3.0_dp) * (funcao(limite_inferior) + 4.0_dp * soma_impares + &
                   2.0_dp * soma_pares + funcao(limite_superior))
        
    end function integral_simpson

    ! ------------------------------------------------------------------------
    ! Quadratura de Gauss-Legendre (5 pontos)
    ! ------------------------------------------------------------------------
    function integral_gauss_legendre_5(funcao, limite_inferior, limite_superior) result(integral)
        procedure(funcao_integrando) :: funcao
        real(dp), intent(in) :: limite_inferior, limite_superior
        real(dp) :: integral
        
        real(dp) :: pontos(5), pesos(5)
        real(dp) :: x_transformado, soma, meio, semi_intervalo
        integer :: i
        
        ! Pontos e pesos para Gauss-Legendre 5 pontos
        pontos(1) = -0.9061798459386640_dp
        pontos(2) = -0.5384693101056831_dp
        pontos(3) = 0.0_dp
        pontos(4) = 0.5384693101056831_dp
        pontos(5) = 0.9061798459386640_dp
        
        pesos(1) = 0.2369268850561891_dp
        pesos(2) = 0.4786286704993665_dp
        pesos(3) = 0.5688888888888889_dp
        pesos(4) = 0.4786286704993665_dp
        pesos(5) = 0.2369268850561891_dp
        
        meio = (limite_superior + limite_inferior) / 2.0_dp
        semi_intervalo = (limite_superior - limite_inferior) / 2.0_dp
        
        soma = 0.0_dp
        do i = 1, 5
            x_transformado = meio + semi_intervalo * pontos(i)
            soma = soma + pesos(i) * funcao(x_transformado)
        end do
        
        integral = semi_intervalo * soma
        
    end function integral_gauss_legendre_5

    ! ------------------------------------------------------------------------
    ! Quadratura de Gauss-Legendre Composta
    ! ------------------------------------------------------------------------
    function integral_gauss_legendre_composta(funcao, limite_inferior, limite_superior, num_subintervalos) result(integral)
        procedure(funcao_integrando) :: funcao
        real(dp), intent(in) :: limite_inferior, limite_superior
        integer, intent(in) :: num_subintervalos
        real(dp) :: integral
        
        real(dp) :: passo, a_local, b_local
        integer :: i
        
        passo = (limite_superior - limite_inferior) / real(num_subintervalos, dp)
        integral = 0.0_dp
        
        do i = 1, num_subintervalos
            a_local = limite_inferior + real(i - 1, dp) * passo
            b_local = a_local + passo
            integral = integral + integral_gauss_legendre_5(funcao, a_local, b_local)
        end do
        
    end function integral_gauss_legendre_composta

    ! ------------------------------------------------------------------------
    ! Integração de Monte Carlo (1D)
    ! ------------------------------------------------------------------------
    function integral_monte_carlo_1d(funcao, limite_inferior, limite_superior, num_amostras, semente) result(integral)
        procedure(funcao_integrando) :: funcao
        real(dp), intent(in) :: limite_inferior, limite_superior
        integer, intent(in) :: num_amostras
        integer, intent(in) :: semente
        real(dp) :: integral
        
        real(dp) :: x_aleatorio, soma, intervalo
        real(dp) :: numero_aleatorio
        integer :: i
        integer, allocatable :: sementes(:)
        integer :: tamanho_semente
        
        call random_seed(size=tamanho_semente)
        allocate(sementes(tamanho_semente))
        sementes = semente
        call random_seed(put=sementes)
        
        intervalo = limite_superior - limite_inferior
        soma = 0.0_dp
        
        do i = 1, num_amostras
            call random_number(numero_aleatorio)
            x_aleatorio = limite_inferior + numero_aleatorio * intervalo
            soma = soma + funcao(x_aleatorio)
        end do
        
        integral = (intervalo * soma) / real(num_amostras, dp)
        
        deallocate(sementes)
        
    end function integral_monte_carlo_1d

    ! ------------------------------------------------------------------------
    ! Integração de Romberg
    ! ------------------------------------------------------------------------
    function integral_romberg(funcao, limite_inferior, limite_superior, ordem_maxima, tolerancia) result(integral)
        procedure(funcao_integrando) :: funcao
        real(dp), intent(in) :: limite_inferior, limite_superior, tolerancia
        integer, intent(in) :: ordem_maxima
        real(dp) :: integral
        
        real(dp), allocatable :: tabela_romberg(:,:)
        real(dp) :: passo, soma, x_atual
        integer :: i, j, k, num_pontos
        
        allocate(tabela_romberg(ordem_maxima, ordem_maxima))
        tabela_romberg = 0.0_dp
        
        ! Primeira aproximação (trapézio com 1 intervalo)
        tabela_romberg(1, 1) = 0.5_dp * (limite_superior - limite_inferior) * &
                               (funcao(limite_inferior) + funcao(limite_superior))
        
        do i = 2, ordem_maxima
            ! Refinar trapézio
            num_pontos = 2**(i-2)
            passo = (limite_superior - limite_inferior) / real(2**(i-1), dp)
            
            soma = 0.0_dp
            do k = 1, num_pontos
                x_atual = limite_inferior + real(2*k - 1, dp) * passo
                soma = soma + funcao(x_atual)
            end do
            
            tabela_romberg(i, 1) = 0.5_dp * tabela_romberg(i-1, 1) + passo * soma
            
            ! Extrapolação de Richardson
            do j = 2, i
                tabela_romberg(i, j) = tabela_romberg(i, j-1) + &
                    (tabela_romberg(i, j-1) - tabela_romberg(i-1, j-1)) / (4.0_dp**(j-1) - 1.0_dp)
            end do
            
            ! Verificar convergência
            if (i > 1) then
                if (abs(tabela_romberg(i, i) - tabela_romberg(i-1, i-1)) < tolerancia) then
                    integral = tabela_romberg(i, i)
                    deallocate(tabela_romberg)
                    return
                end if
            end if
        end do
        
        integral = tabela_romberg(ordem_maxima, ordem_maxima)
        deallocate(tabela_romberg)
        
    end function integral_romberg

    ! ------------------------------------------------------------------------
    ! Quadratura Adaptativa de Simpson
    ! ------------------------------------------------------------------------
    recursive function integral_simpson_adaptativa(funcao, a, b, tolerancia, nivel_max, nivel) result(integral)
        procedure(funcao_integrando) :: funcao
        real(dp), intent(in) :: a, b, tolerancia
        integer, intent(in) :: nivel_max, nivel
        real(dp) :: integral
        
        real(dp) :: c, fa, fb, fc, fd, fe
        real(dp) :: s1, s2, h
        
        c = (a + b) / 2.0_dp
        h = (b - a) / 6.0_dp
        
        fa = funcao(a)
        fb = funcao(b)
        fc = funcao(c)
        fd = funcao((a + c) / 2.0_dp)
        fe = funcao((c + b) / 2.0_dp)
        
        s1 = h * (fa + 4.0_dp * fc + fb)
        s2 = h * 0.5_dp * (fa + 4.0_dp * fd + 2.0_dp * fc + 4.0_dp * fe + fb)
        
        if (nivel >= nivel_max .or. abs(s2 - s1) < 15.0_dp * tolerancia) then
            integral = s2 + (s2 - s1) / 15.0_dp
        else
            integral = integral_simpson_adaptativa(funcao, a, c, tolerancia/2.0_dp, nivel_max, nivel+1) + &
                       integral_simpson_adaptativa(funcao, c, b, tolerancia/2.0_dp, nivel_max, nivel+1)
        end if
        
    end function integral_simpson_adaptativa

end module integracao_numerica
