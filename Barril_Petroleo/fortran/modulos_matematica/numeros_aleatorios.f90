! ============================================================================
! MÓDULO 13: NÚMEROS ALEATÓRIOS
! Autor: Luiz Tiago Wilcke
! ============================================================================
module numeros_aleatorios
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
    real(dp), parameter :: pi = 3.14159265358979323846_dp
    
    integer(8) :: mt_estado(624)
    integer :: mt_indice = 625
    
contains

    subroutine inicializar_gerador(semente)
        integer, intent(in) :: semente
        integer :: i
        
        mt_estado(1) = semente
        do i = 2, 624
            mt_estado(i) = 1812433253_8 * ieor(mt_estado(i-1), ishft(mt_estado(i-1), -30)) + i - 1
        end do
        mt_indice = 625
    end subroutine inicializar_gerador

    function mersenne_twister() result(r)
        real(dp) :: r
        integer(8) :: y
        integer :: i
        integer(8), parameter :: MA = 2567483615_8
        
        if (mt_indice > 624) then
            do i = 1, 624
                y = iand(mt_estado(i), int(Z'80000000', 8)) + iand(mt_estado(mod(i, 624) + 1), int(Z'7FFFFFFF', 8))
                mt_estado(i) = ieor(mt_estado(mod(i + 396, 624) + 1), ishft(y, -1))
                if (iand(y, 1_8) /= 0) mt_estado(i) = ieor(mt_estado(i), MA)
            end do
            mt_indice = 1
        end if
        
        y = mt_estado(mt_indice)
        mt_indice = mt_indice + 1
        
        y = ieor(y, ishft(y, -11))
        y = ieor(y, iand(ishft(y, 7), int(Z'9D2C5680', 8)))
        y = ieor(y, iand(ishft(y, 15), int(Z'EFC60000', 8)))
        y = ieor(y, ishft(y, -18))
        
        r = real(iand(y, int(Z'7FFFFFFF', 8)), dp) / real(int(Z'7FFFFFFF', 8), dp)
    end function mersenne_twister

    subroutine box_muller(u1, u2, z1, z2)
        real(dp), intent(in) :: u1, u2
        real(dp), intent(out) :: z1, z2
        real(dp) :: r, theta
        
        r = sqrt(-2.0_dp * log(u1))
        theta = 2.0_dp * pi * u2
        
        z1 = r * cos(theta)
        z2 = r * sin(theta)
    end subroutine box_muller

    subroutine gerar_uniformes(n, amostras)
        integer, intent(in) :: n
        real(dp), intent(out) :: amostras(n)
        integer :: i
        
        do i = 1, n
            amostras(i) = mersenne_twister()
        end do
    end subroutine gerar_uniformes

    subroutine gerar_normais(n, mu, sigma, amostras)
        integer, intent(in) :: n
        real(dp), intent(in) :: mu, sigma
        real(dp), intent(out) :: amostras(n)
        real(dp) :: u1, u2, z1, z2
        integer :: i
        
        do i = 1, n, 2
            u1 = mersenne_twister()
            u2 = mersenne_twister()
            call box_muller(u1, u2, z1, z2)
            amostras(i) = mu + sigma * z1
            if (i + 1 <= n) amostras(i + 1) = mu + sigma * z2
        end do
    end subroutine gerar_normais

    subroutine gerar_exponencial(n, lambda, amostras)
        integer, intent(in) :: n
        real(dp), intent(in) :: lambda
        real(dp), intent(out) :: amostras(n)
        integer :: i
        
        do i = 1, n
            amostras(i) = -log(mersenne_twister()) / lambda
        end do
    end subroutine gerar_exponencial

end module numeros_aleatorios
