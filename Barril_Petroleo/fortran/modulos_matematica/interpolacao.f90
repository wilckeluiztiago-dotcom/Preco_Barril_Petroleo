! ============================================================================
! MÓDULO 5: INTERPOLAÇÃO
! Autor: Luiz Tiago Wilcke
! ============================================================================
module interpolacao
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
    
contains

    function interpolacao_lagrange(pontos_x, pontos_y, n, x) result(y)
        integer, intent(in) :: n
        real(dp), intent(in) :: pontos_x(n), pontos_y(n), x
        real(dp) :: y, termo, Li
        integer :: i, j
        
        y = 0.0_dp
        do i = 1, n
            Li = 1.0_dp
            do j = 1, n
                if (j /= i) then
                    Li = Li * (x - pontos_x(j)) / (pontos_x(i) - pontos_x(j))
                end if
            end do
            y = y + pontos_y(i) * Li
        end do
    end function interpolacao_lagrange

    subroutine spline_cubico(pontos_x, pontos_y, n, coef_a, coef_b, coef_c, coef_d)
        integer, intent(in) :: n
        real(dp), intent(in) :: pontos_x(n), pontos_y(n)
        real(dp), intent(out) :: coef_a(n-1), coef_b(n-1), coef_c(n-1), coef_d(n-1)
        real(dp) :: h(n-1), alpha(n), l(n), mu(n), z(n)
        integer :: i
        
        do i = 1, n-1
            h(i) = pontos_x(i+1) - pontos_x(i)
            coef_a(i) = pontos_y(i)
        end do
        
        alpha(1) = 0.0_dp; alpha(n) = 0.0_dp
        do i = 2, n-1
            alpha(i) = 3.0_dp/h(i)*(pontos_y(i+1)-pontos_y(i)) - 3.0_dp/h(i-1)*(pontos_y(i)-pontos_y(i-1))
        end do
        
        l(1) = 1.0_dp; mu(1) = 0.0_dp; z(1) = 0.0_dp
        do i = 2, n-1
            l(i) = 2.0_dp*(pontos_x(i+1)-pontos_x(i-1)) - h(i-1)*mu(i-1)
            mu(i) = h(i)/l(i)
            z(i) = (alpha(i) - h(i-1)*z(i-1))/l(i)
        end do
        l(n) = 1.0_dp; z(n) = 0.0_dp
        
        coef_c(n-1) = 0.0_dp
        do i = n-1, 1, -1
            if (i < n-1) coef_c(i) = z(i+1) - mu(i+1)*coef_c(i+1)
            coef_b(i) = (pontos_y(i+1)-pontos_y(i))/h(i) - h(i)*(coef_c(i)+2.0_dp*z(i+1))/3.0_dp
            coef_d(i) = (coef_c(i) - z(i+1))/(3.0_dp*h(i))
        end do
    end subroutine spline_cubico

end module interpolacao
