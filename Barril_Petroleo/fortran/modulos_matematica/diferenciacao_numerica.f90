! ============================================================================
! MÓDULO 3: DIFERENCIAÇÃO NUMÉRICA
! Autor: Luiz Tiago Wilcke
! Descrição: Derivadas, Gradientes e Hessianos
! ============================================================================
module diferenciacao_numerica
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
    real(dp), parameter :: epsilon_maquina = 1.0e-10_dp
    
contains

    ! ------------------------------------------------------------------------
    ! Derivada de primeira ordem (diferenças centrais)
    ! ------------------------------------------------------------------------
    function derivada_primeira(funcao, x, h) result(deriv)
        interface
            function funcao(x) result(fx)
                import :: dp
                real(dp), intent(in) :: x
                real(dp) :: fx
            end function funcao
        end interface
        real(dp), intent(in) :: x, h
        real(dp) :: deriv
        
        deriv = (funcao(x + h) - funcao(x - h)) / (2.0_dp * h)
        
    end function derivada_primeira

    ! ------------------------------------------------------------------------
    ! Derivada de primeira ordem (5 pontos, mais precisa)
    ! ------------------------------------------------------------------------
    function derivada_primeira_5pt(funcao, x, h) result(deriv)
        interface
            function funcao(x) result(fx)
                import :: dp
                real(dp), intent(in) :: x
                real(dp) :: fx
            end function funcao
        end interface
        real(dp), intent(in) :: x, h
        real(dp) :: deriv
        
        deriv = (-funcao(x + 2.0_dp*h) + 8.0_dp*funcao(x + h) - &
                 8.0_dp*funcao(x - h) + funcao(x - 2.0_dp*h)) / (12.0_dp * h)
        
    end function derivada_primeira_5pt

    ! ------------------------------------------------------------------------
    ! Derivada de segunda ordem (diferenças centrais)
    ! ------------------------------------------------------------------------
    function derivada_segunda(funcao, x, h) result(deriv)
        interface
            function funcao(x) result(fx)
                import :: dp
                real(dp), intent(in) :: x
                real(dp) :: fx
            end function funcao
        end interface
        real(dp), intent(in) :: x, h
        real(dp) :: deriv
        
        deriv = (funcao(x + h) - 2.0_dp*funcao(x) + funcao(x - h)) / (h * h)
        
    end function derivada_segunda

    ! ------------------------------------------------------------------------
    ! Derivada de segunda ordem (5 pontos)
    ! ------------------------------------------------------------------------
    function derivada_segunda_5pt(funcao, x, h) result(deriv)
        interface
            function funcao(x) result(fx)
                import :: dp
                real(dp), intent(in) :: x
                real(dp) :: fx
            end function funcao
        end interface
        real(dp), intent(in) :: x, h
        real(dp) :: deriv
        
        deriv = (-funcao(x + 2.0_dp*h) + 16.0_dp*funcao(x + h) - 30.0_dp*funcao(x) + &
                 16.0_dp*funcao(x - h) - funcao(x - 2.0_dp*h)) / (12.0_dp * h * h)
        
    end function derivada_segunda_5pt

    ! ------------------------------------------------------------------------
    ! Gradiente numérico para função multivariada
    ! ------------------------------------------------------------------------
    subroutine gradiente_numerico(funcao, x, n, grad, h)
        interface
            function funcao(x, n) result(fx)
                import :: dp
                integer, intent(in) :: n
                real(dp), intent(in) :: x(n)
                real(dp) :: fx
            end function funcao
        end interface
        integer, intent(in) :: n
        real(dp), intent(in) :: x(n), h
        real(dp), intent(out) :: grad(n)
        
        real(dp) :: x_mais(n), x_menos(n)
        integer :: i
        
        do i = 1, n
            x_mais = x
            x_menos = x
            x_mais(i) = x(i) + h
            x_menos(i) = x(i) - h
            
            grad(i) = (funcao(x_mais, n) - funcao(x_menos, n)) / (2.0_dp * h)
        end do
        
    end subroutine gradiente_numerico

    ! ------------------------------------------------------------------------
    ! Matriz Hessiana numérica
    ! ------------------------------------------------------------------------
    subroutine hessiano_numerico(funcao, x, n, hess, h)
        interface
            function funcao(x, n) result(fx)
                import :: dp
                integer, intent(in) :: n
                real(dp), intent(in) :: x(n)
                real(dp) :: fx
            end function funcao
        end interface
        integer, intent(in) :: n
        real(dp), intent(in) :: x(n), h
        real(dp), intent(out) :: hess(n, n)
        
        real(dp) :: x_pp(n), x_pm(n), x_mp(n), x_mm(n)
        real(dp) :: x_p(n), x_m(n)
        integer :: i, j
        
        ! Elementos diagonais
        do i = 1, n
            x_p = x
            x_m = x
            x_p(i) = x(i) + h
            x_m(i) = x(i) - h
            
            hess(i, i) = (funcao(x_p, n) - 2.0_dp*funcao(x, n) + funcao(x_m, n)) / (h * h)
        end do
        
        ! Elementos fora da diagonal
        do i = 1, n
            do j = i + 1, n
                x_pp = x
                x_pm = x
                x_mp = x
                x_mm = x
                
                x_pp(i) = x(i) + h
                x_pp(j) = x(j) + h
                
                x_pm(i) = x(i) + h
                x_pm(j) = x(j) - h
                
                x_mp(i) = x(i) - h
                x_mp(j) = x(j) + h
                
                x_mm(i) = x(i) - h
                x_mm(j) = x(j) - h
                
                hess(i, j) = (funcao(x_pp, n) - funcao(x_pm, n) - funcao(x_mp, n) + funcao(x_mm, n)) / &
                            (4.0_dp * h * h)
                hess(j, i) = hess(i, j)
            end do
        end do
        
    end subroutine hessiano_numerico

    ! ------------------------------------------------------------------------
    ! Jacobiano numérico para sistema de funções
    ! ------------------------------------------------------------------------
    subroutine jacobiano_numerico(funcoes, x, n, m, jacob, h)
        interface
            subroutine funcoes(x, n, fx, m)
                import :: dp
                integer, intent(in) :: n, m
                real(dp), intent(in) :: x(n)
                real(dp), intent(out) :: fx(m)
            end subroutine funcoes
        end interface
        integer, intent(in) :: n, m
        real(dp), intent(in) :: x(n), h
        real(dp), intent(out) :: jacob(m, n)
        
        real(dp) :: x_mais(n), x_menos(n)
        real(dp) :: f_mais(m), f_menos(m)
        integer :: i, j
        
        do j = 1, n
            x_mais = x
            x_menos = x
            x_mais(j) = x(j) + h
            x_menos(j) = x(j) - h
            
            call funcoes(x_mais, n, f_mais, m)
            call funcoes(x_menos, n, f_menos, m)
            
            do i = 1, m
                jacob(i, j) = (f_mais(i) - f_menos(i)) / (2.0_dp * h)
            end do
        end do
        
    end subroutine jacobiano_numerico

    ! ------------------------------------------------------------------------
    ! Laplaciano numérico
    ! ------------------------------------------------------------------------
    function laplaciano_numerico(funcao, x, n, h) result(lapl)
        interface
            function funcao(x, n) result(fx)
                import :: dp
                integer, intent(in) :: n
                real(dp), intent(in) :: x(n)
                real(dp) :: fx
            end function funcao
        end interface
        integer, intent(in) :: n
        real(dp), intent(in) :: x(n), h
        real(dp) :: lapl
        
        real(dp) :: x_p(n), x_m(n), f0
        integer :: i
        
        f0 = funcao(x, n)
        lapl = 0.0_dp
        
        do i = 1, n
            x_p = x
            x_m = x
            x_p(i) = x(i) + h
            x_m(i) = x(i) - h
            
            lapl = lapl + (funcao(x_p, n) - 2.0_dp*f0 + funcao(x_m, n)) / (h * h)
        end do
        
    end function laplaciano_numerico

    ! ------------------------------------------------------------------------
    ! Divergente numérico de campo vetorial
    ! ------------------------------------------------------------------------
    function divergente_numerico(campo, x, n, h) result(div)
        interface
            subroutine campo(x, n, fx)
                import :: dp
                integer, intent(in) :: n
                real(dp), intent(in) :: x(n)
                real(dp), intent(out) :: fx(n)
            end subroutine campo
        end interface
        integer, intent(in) :: n
        real(dp), intent(in) :: x(n), h
        real(dp) :: div
        
        real(dp) :: x_p(n), x_m(n)
        real(dp) :: f_p(n), f_m(n)
        integer :: i
        
        div = 0.0_dp
        
        do i = 1, n
            x_p = x
            x_m = x
            x_p(i) = x(i) + h
            x_m(i) = x(i) - h
            
            call campo(x_p, n, f_p)
            call campo(x_m, n, f_m)
            
            div = div + (f_p(i) - f_m(i)) / (2.0_dp * h)
        end do
        
    end function divergente_numerico

    ! ------------------------------------------------------------------------
    ! Derivada direcional
    ! ------------------------------------------------------------------------
    function derivada_direcional(funcao, x, d, n, h) result(deriv_dir)
        interface
            function funcao(x, n) result(fx)
                import :: dp
                integer, intent(in) :: n
                real(dp), intent(in) :: x(n)
                real(dp) :: fx
            end function funcao
        end interface
        integer, intent(in) :: n
        real(dp), intent(in) :: x(n), d(n), h
        real(dp) :: deriv_dir
        
        real(dp) :: x_p(n), x_m(n), norma_d
        integer :: i
        
        ! Normalizar direção
        norma_d = 0.0_dp
        do i = 1, n
            norma_d = norma_d + d(i)**2
        end do
        norma_d = sqrt(norma_d)
        
        do i = 1, n
            x_p(i) = x(i) + h * d(i) / norma_d
            x_m(i) = x(i) - h * d(i) / norma_d
        end do
        
        deriv_dir = (funcao(x_p, n) - funcao(x_m, n)) / (2.0_dp * h)
        
    end function derivada_direcional

end module diferenciacao_numerica
