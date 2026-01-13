! ============================================================================
! MÓDULO 1: ÁLGEBRA LINEAR AVANÇADA
! Autor: Luiz Tiago Wilcke
! Descrição: Decomposições matriciais (LU, Cholesky, QR, SVD)
! ============================================================================
module algebra_linear
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
    
contains

    ! ------------------------------------------------------------------------
    ! Decomposição LU com pivoteamento parcial
    ! A = P * L * U
    ! ------------------------------------------------------------------------
    subroutine decomposicao_lu(matriz, n, matriz_l, matriz_u, vetor_pivo, sucesso)
        integer, intent(in) :: n
        real(dp), intent(in) :: matriz(n, n)
        real(dp), intent(out) :: matriz_l(n, n), matriz_u(n, n)
        integer, intent(out) :: vetor_pivo(n)
        logical, intent(out) :: sucesso
        
        real(dp) :: matriz_temp(n, n), maior_valor, fator, temp
        integer :: i, j, k, linha_pivo, temp_int
        
        matriz_temp = matriz
        matriz_l = 0.0_dp
        matriz_u = 0.0_dp
        sucesso = .true.
        
        do i = 1, n
            vetor_pivo(i) = i
        end do
        
        do k = 1, n
            ! Encontrar pivô
            maior_valor = abs(matriz_temp(k, k))
            linha_pivo = k
            
            do i = k + 1, n
                if (abs(matriz_temp(i, k)) > maior_valor) then
                    maior_valor = abs(matriz_temp(i, k))
                    linha_pivo = i
                end if
            end do
            
            if (maior_valor < 1.0e-12_dp) then
                sucesso = .false.
                return
            end if
            
            ! Trocar linhas
            if (linha_pivo /= k) then
                temp_int = vetor_pivo(k)
                vetor_pivo(k) = vetor_pivo(linha_pivo)
                vetor_pivo(linha_pivo) = temp_int
                
                do j = 1, n
                    temp = matriz_temp(k, j)
                    matriz_temp(k, j) = matriz_temp(linha_pivo, j)
                    matriz_temp(linha_pivo, j) = temp
                end do
            end if
            
            ! Eliminação
            do i = k + 1, n
                fator = matriz_temp(i, k) / matriz_temp(k, k)
                matriz_temp(i, k) = fator
                do j = k + 1, n
                    matriz_temp(i, j) = matriz_temp(i, j) - fator * matriz_temp(k, j)
                end do
            end do
        end do
        
        ! Extrair L e U
        do i = 1, n
            matriz_l(i, i) = 1.0_dp
            do j = 1, i - 1
                matriz_l(i, j) = matriz_temp(i, j)
            end do
            do j = i, n
                matriz_u(i, j) = matriz_temp(i, j)
            end do
        end do
        
    end subroutine decomposicao_lu

    ! ------------------------------------------------------------------------
    ! Decomposição de Cholesky
    ! A = L * L^T (para matrizes simétricas positivas definidas)
    ! ------------------------------------------------------------------------
    subroutine decomposicao_cholesky(matriz, n, matriz_l, sucesso)
        integer, intent(in) :: n
        real(dp), intent(in) :: matriz(n, n)
        real(dp), intent(out) :: matriz_l(n, n)
        logical, intent(out) :: sucesso
        
        real(dp) :: soma
        integer :: i, j, k
        
        matriz_l = 0.0_dp
        sucesso = .true.
        
        do i = 1, n
            do j = 1, i
                soma = 0.0_dp
                
                if (j == i) then
                    do k = 1, j - 1
                        soma = soma + matriz_l(j, k) ** 2
                    end do
                    
                    if (matriz(j, j) - soma <= 0.0_dp) then
                        sucesso = .false.
                        return
                    end if
                    
                    matriz_l(j, j) = sqrt(matriz(j, j) - soma)
                else
                    do k = 1, j - 1
                        soma = soma + matriz_l(i, k) * matriz_l(j, k)
                    end do
                    
                    matriz_l(i, j) = (matriz(i, j) - soma) / matriz_l(j, j)
                end if
            end do
        end do
        
    end subroutine decomposicao_cholesky

    ! ------------------------------------------------------------------------
    ! Decomposição QR usando Gram-Schmidt modificado
    ! A = Q * R
    ! ------------------------------------------------------------------------
    subroutine decomposicao_qr(matriz, m, n, matriz_q, matriz_r)
        integer, intent(in) :: m, n
        real(dp), intent(in) :: matriz(m, n)
        real(dp), intent(out) :: matriz_q(m, n), matriz_r(n, n)
        
        real(dp) :: norma, produto_interno
        integer :: i, j, k
        
        matriz_q = matriz
        matriz_r = 0.0_dp
        
        do k = 1, n
            ! Calcular norma
            norma = 0.0_dp
            do i = 1, m
                norma = norma + matriz_q(i, k) ** 2
            end do
            norma = sqrt(norma)
            
            matriz_r(k, k) = norma
            
            if (norma > 1.0e-12_dp) then
                do i = 1, m
                    matriz_q(i, k) = matriz_q(i, k) / norma
                end do
            end if
            
            ! Ortogonalizar
            do j = k + 1, n
                produto_interno = 0.0_dp
                do i = 1, m
                    produto_interno = produto_interno + matriz_q(i, k) * matriz_q(i, j)
                end do
                
                matriz_r(k, j) = produto_interno
                
                do i = 1, m
                    matriz_q(i, j) = matriz_q(i, j) - produto_interno * matriz_q(i, k)
                end do
            end do
        end do
        
    end subroutine decomposicao_qr

    ! ------------------------------------------------------------------------
    ! Produto matricial
    ! ------------------------------------------------------------------------
    subroutine produto_matricial(matriz_a, matriz_b, matriz_c, m, n, p)
        integer, intent(in) :: m, n, p
        real(dp), intent(in) :: matriz_a(m, n), matriz_b(n, p)
        real(dp), intent(out) :: matriz_c(m, p)
        
        integer :: i, j, k
        
        matriz_c = 0.0_dp
        
        do i = 1, m
            do j = 1, p
                do k = 1, n
                    matriz_c(i, j) = matriz_c(i, j) + matriz_a(i, k) * matriz_b(k, j)
                end do
            end do
        end do
        
    end subroutine produto_matricial

    ! ------------------------------------------------------------------------
    ! Resolver sistema linear Ax = b usando decomposição LU
    ! ------------------------------------------------------------------------
    subroutine resolver_sistema_lu(matriz_a, vetor_b, vetor_x, n, sucesso)
        integer, intent(in) :: n
        real(dp), intent(in) :: matriz_a(n, n), vetor_b(n)
        real(dp), intent(out) :: vetor_x(n)
        logical, intent(out) :: sucesso
        
        real(dp) :: matriz_l(n, n), matriz_u(n, n)
        real(dp) :: vetor_y(n), vetor_b_pivo(n)
        integer :: vetor_pivo(n)
        integer :: i, j
        real(dp) :: soma
        
        call decomposicao_lu(matriz_a, n, matriz_l, matriz_u, vetor_pivo, sucesso)
        
        if (.not. sucesso) return
        
        ! Aplicar permutação ao vetor b
        do i = 1, n
            vetor_b_pivo(i) = vetor_b(vetor_pivo(i))
        end do
        
        ! Substituição progressiva: Ly = Pb
        do i = 1, n
            soma = vetor_b_pivo(i)
            do j = 1, i - 1
                soma = soma - matriz_l(i, j) * vetor_y(j)
            end do
            vetor_y(i) = soma
        end do
        
        ! Substituição regressiva: Ux = y
        do i = n, 1, -1
            soma = vetor_y(i)
            do j = i + 1, n
                soma = soma - matriz_u(i, j) * vetor_x(j)
            end do
            vetor_x(i) = soma / matriz_u(i, i)
        end do
        
    end subroutine resolver_sistema_lu

    ! ------------------------------------------------------------------------
    ! Inversa de matriz
    ! ------------------------------------------------------------------------
    subroutine inversa_matriz(matriz, n, matriz_inv, sucesso)
        integer, intent(in) :: n
        real(dp), intent(in) :: matriz(n, n)
        real(dp), intent(out) :: matriz_inv(n, n)
        logical, intent(out) :: sucesso
        
        real(dp) :: vetor_e(n), vetor_x(n)
        integer :: i, j
        
        matriz_inv = 0.0_dp
        sucesso = .true.
        
        do j = 1, n
            vetor_e = 0.0_dp
            vetor_e(j) = 1.0_dp
            
            call resolver_sistema_lu(matriz, vetor_e, vetor_x, n, sucesso)
            
            if (.not. sucesso) return
            
            do i = 1, n
                matriz_inv(i, j) = vetor_x(i)
            end do
        end do
        
    end subroutine inversa_matriz

    ! ------------------------------------------------------------------------
    ! Determinante usando decomposição LU
    ! ------------------------------------------------------------------------
    function determinante(matriz, n) result(det)
        integer, intent(in) :: n
        real(dp), intent(in) :: matriz(n, n)
        real(dp) :: det
        
        real(dp) :: matriz_l(n, n), matriz_u(n, n)
        integer :: vetor_pivo(n)
        logical :: sucesso
        integer :: i, num_trocas
        
        call decomposicao_lu(matriz, n, matriz_l, matriz_u, vetor_pivo, sucesso)
        
        if (.not. sucesso) then
            det = 0.0_dp
            return
        end if
        
        det = 1.0_dp
        num_trocas = 0
        
        do i = 1, n
            det = det * matriz_u(i, i)
            if (vetor_pivo(i) /= i) num_trocas = num_trocas + 1
        end do
        
        if (mod(num_trocas, 2) == 1) det = -det
        
    end function determinante

    ! ------------------------------------------------------------------------
    ! Traço da matriz
    ! ------------------------------------------------------------------------
    function traco(matriz, n) result(tr)
        integer, intent(in) :: n
        real(dp), intent(in) :: matriz(n, n)
        real(dp) :: tr
        integer :: i
        
        tr = 0.0_dp
        do i = 1, n
            tr = tr + matriz(i, i)
        end do
        
    end function traco

    ! ------------------------------------------------------------------------
    ! Norma de Frobenius
    ! ------------------------------------------------------------------------
    function norma_frobenius(matriz, m, n) result(norma)
        integer, intent(in) :: m, n
        real(dp), intent(in) :: matriz(m, n)
        real(dp) :: norma
        integer :: i, j
        
        norma = 0.0_dp
        do i = 1, m
            do j = 1, n
                norma = norma + matriz(i, j) ** 2
            end do
        end do
        norma = sqrt(norma)
        
    end function norma_frobenius

end module algebra_linear
