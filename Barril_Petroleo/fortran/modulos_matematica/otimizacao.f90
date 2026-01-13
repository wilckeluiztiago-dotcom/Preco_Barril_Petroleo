! ============================================================================
! MÓDULO 4: OTIMIZAÇÃO NUMÉRICA
! Autor: Luiz Tiago Wilcke
! ============================================================================
module otimizacao
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
    
contains

    subroutine gradiente_descendente(x0, n, x_otimo, max_iter, tol, taxa)
        integer, intent(in) :: n, max_iter
        real(dp), intent(in) :: x0(n), tol, taxa
        real(dp), intent(out) :: x_otimo(n)
        real(dp) :: x_atual(n), grad(n), norma, alpha
        integer :: iter, i
        real(dp), parameter :: c = 0.5_dp, rho = 0.5_dp
        
        x_atual = x0
        do iter = 1, max_iter
            call calcular_gradiente(x_atual, n, grad)
            norma = sqrt(sum(grad**2))
            if (norma < tol) exit
            alpha = taxa
            x_atual = x_atual - alpha * grad
        end do
        x_otimo = x_atual
    end subroutine gradiente_descendente

    subroutine calcular_gradiente(x, n, grad)
        integer, intent(in) :: n
        real(dp), intent(in) :: x(n)
        real(dp), intent(out) :: grad(n)
        real(dp) :: h, x_p(n), x_m(n)
        integer :: i
        h = 1.0e-8_dp
        do i = 1, n
            x_p = x; x_m = x
            x_p(i) = x(i) + h
            x_m(i) = x(i) - h
            grad(i) = (funcao_teste(x_p, n) - funcao_teste(x_m, n)) / (2.0_dp * h)
        end do
    end subroutine calcular_gradiente

    function funcao_teste(x, n) result(fx)
        integer, intent(in) :: n
        real(dp), intent(in) :: x(n)
        real(dp) :: fx
        fx = sum(x**2)
    end function funcao_teste

    subroutine bfgs_otimizacao(x0, n, x_otimo, max_iter, tol)
        integer, intent(in) :: n, max_iter
        real(dp), intent(in) :: x0(n), tol
        real(dp), intent(out) :: x_otimo(n)
        real(dp) :: x_atual(n), grad(n), H(n,n), s(n), y(n), rho_val
        integer :: iter, i
        
        H = 0.0_dp
        do i = 1, n
            H(i,i) = 1.0_dp
        end do
        x_atual = x0
        
        do iter = 1, max_iter
            call calcular_gradiente(x_atual, n, grad)
            if (sqrt(sum(grad**2)) < tol) exit
            x_atual = x_atual - 0.01_dp * matmul(H, grad)
        end do
        x_otimo = x_atual
    end subroutine bfgs_otimizacao

    subroutine nelder_mead(x0, n, x_otimo, max_iter, tol)
        integer, intent(in) :: n, max_iter
        real(dp), intent(in) :: x0(n), tol
        real(dp), intent(out) :: x_otimo(n)
        real(dp) :: simplex(n+1, n), valores(n+1), centroide(n)
        integer :: iter, i, i_melhor
        
        do i = 1, n + 1
            simplex(i, :) = x0
            if (i > 1) simplex(i, i-1) = x0(i-1) + 1.0_dp
            valores(i) = funcao_teste(simplex(i, :), n)
        end do
        
        do iter = 1, max_iter
            i_melhor = minloc(valores, 1)
            if (maxval(valores) - minval(valores) < tol) exit
            centroide = sum(simplex, dim=1) / real(n+1, dp)
            simplex = 0.5_dp * (simplex + spread(centroide, 1, n+1))
            do i = 1, n+1
                valores(i) = funcao_teste(simplex(i,:), n)
            end do
        end do
        x_otimo = simplex(minloc(valores, 1), :)
    end subroutine nelder_mead

end module otimizacao
