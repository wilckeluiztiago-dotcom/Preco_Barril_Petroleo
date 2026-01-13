! ============================================================================
! MÓDULO 27: PREVISÃO INTERVALAR
! Autor: Luiz Tiago Wilcke
! ============================================================================
module previsao_intervalar
    use estatistica_descritiva
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
    
contains

    subroutine calcular_intervalo_confianca(previsao, erro_padrao, nivel_conf, limite_inf, limite_sup)
        real(dp), intent(in) :: previsao, erro_padrao, nivel_conf
        real(dp), intent(out) :: limite_inf, limite_sup
        real(dp) :: z_alpha
        
        ! Quantis aproximados da normal
        if (nivel_conf >= 0.99_dp) then
            z_alpha = 2.576_dp
        else if (nivel_conf >= 0.95_dp) then
            z_alpha = 1.96_dp
        else if (nivel_conf >= 0.90_dp) then
            z_alpha = 1.645_dp
        else
            z_alpha = 1.28_dp
        end if
        
        limite_inf = previsao - z_alpha * erro_padrao
        limite_sup = previsao + z_alpha * erro_padrao
    end subroutine calcular_intervalo_confianca

    subroutine erro_padrao_previsao_ar(sigma2, coef_ar, p, h, erro_padrao)
        integer, intent(in) :: p, h
        real(dp), intent(in) :: sigma2, coef_ar(p)
        real(dp), intent(out) :: erro_padrao(h)
        real(dp) :: psi(h)
        integer :: j, k
        
        psi(1) = 1.0_dp
        do j = 2, h
            psi(j) = 0.0_dp
            do k = 1, min(p, j-1)
                psi(j) = psi(j) + coef_ar(k) * psi(j - k)
            end do
        end do
        
        do j = 1, h
            erro_padrao(j) = sqrt(sigma2 * sum(psi(1:j)**2))
        end do
    end subroutine erro_padrao_previsao_ar

    subroutine intervalo_previsao_bootstrap(dados, n, h, n_boot, previsoes, ic_inf, ic_sup)
        integer, intent(in) :: n, h, n_boot
        real(dp), intent(in) :: dados(n)
        real(dp), intent(out) :: previsoes(h), ic_inf(h), ic_sup(h)
        real(dp) :: bootstrap_previsoes(n_boot, h), quantis(2)
        integer :: b, t
        real(dp) :: u
        
        do b = 1, n_boot
            do t = 1, h
                call random_number(u)
                bootstrap_previsoes(b, t) = dados(int(u * real(n, dp)) + 1)
            end do
        end do
        
        do t = 1, h
            previsoes(t) = media(dados, n)
            call calcular_quantis_bootstrap(bootstrap_previsoes(:, t), n_boot, ic_inf(t), ic_sup(t))
        end do
    end subroutine intervalo_previsao_bootstrap

    subroutine calcular_quantis_bootstrap(amostras, n, q025, q975)
        integer, intent(in) :: n
        real(dp), intent(in) :: amostras(n)
        real(dp), intent(out) :: q025, q975
        real(dp) :: amostras_ord(n)
        integer :: i, j
        real(dp) :: temp
        
        amostras_ord = amostras
        do i = 1, n-1
            do j = i+1, n
                if (amostras_ord(j) < amostras_ord(i)) then
                    temp = amostras_ord(i)
                    amostras_ord(i) = amostras_ord(j)
                    amostras_ord(j) = temp
                end if
            end do
        end do
        
        q025 = amostras_ord(int(0.025_dp * real(n, dp)) + 1)
        q975 = amostras_ord(int(0.975_dp * real(n, dp)))
    end subroutine calcular_quantis_bootstrap

end module previsao_intervalar
