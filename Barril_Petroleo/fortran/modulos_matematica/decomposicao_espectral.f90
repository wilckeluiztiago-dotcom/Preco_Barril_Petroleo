! ============================================================================
! MÓDULO 11: DECOMPOSIÇÃO ESPECTRAL
! Autor: Luiz Tiago Wilcke
! ============================================================================
module decomposicao_espectral
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
    
contains

    subroutine metodo_potencia(matriz, n, autovalor, autovetor, max_iter, tol)
        integer, intent(in) :: n, max_iter
        real(dp), intent(in) :: matriz(n, n), tol
        real(dp), intent(out) :: autovalor, autovetor(n)
        real(dp) :: v(n), v_novo(n), lambda, lambda_ant, norma
        integer :: iter, i
        
        v = 1.0_dp / sqrt(real(n, dp))
        lambda_ant = 0.0_dp
        
        do iter = 1, max_iter
            v_novo = matmul(matriz, v)
            
            norma = sqrt(sum(v_novo**2))
            v_novo = v_novo / norma
            
            lambda = dot_product(v_novo, matmul(matriz, v_novo))
            
            if (abs(lambda - lambda_ant) < tol) exit
            
            lambda_ant = lambda
            v = v_novo
        end do
        
        autovalor = lambda
        autovetor = v_novo
    end subroutine metodo_potencia

    subroutine jacobi_autovalores(matriz, n, autovalores, autovetores, max_iter)
        integer, intent(in) :: n, max_iter
        real(dp), intent(in) :: matriz(n, n)
        real(dp), intent(out) :: autovalores(n), autovetores(n, n)
        real(dp) :: A(n, n), V(n, n), c, s, t, tau, temp
        integer :: iter, p, q, i
        real(dp) :: max_off, apq
        
        A = matriz
        V = 0.0_dp
        do i = 1, n
            V(i, i) = 1.0_dp
        end do
        
        do iter = 1, max_iter
            max_off = 0.0_dp
            p = 1; q = 2
            
            do i = 1, n
                do q = i + 1, n
                    if (abs(A(i, q)) > max_off) then
                        max_off = abs(A(i, q))
                        p = i
                    end if
                end do
            end do
            
            if (max_off < 1.0e-12_dp) exit
            
            q = p + 1
            if (q > n) q = 1
            
            apq = A(p, q)
            if (abs(A(p,p) - A(q,q)) < 1.0e-12_dp) then
                t = 1.0_dp
            else
                tau = (A(q, q) - A(p, p)) / (2.0_dp * apq)
                t = sign(1.0_dp, tau) / (abs(tau) + sqrt(1.0_dp + tau**2))
            end if
            
            c = 1.0_dp / sqrt(1.0_dp + t**2)
            s = t * c
            
            do i = 1, n
                temp = A(i, p)
                A(i, p) = c * temp - s * A(i, q)
                A(i, q) = s * temp + c * A(i, q)
            end do
            
            do i = 1, n
                temp = A(p, i)
                A(p, i) = c * temp - s * A(q, i)
                A(q, i) = s * temp + c * A(q, i)
            end do
            
            do i = 1, n
                temp = V(i, p)
                V(i, p) = c * temp - s * V(i, q)
                V(i, q) = s * temp + c * V(i, q)
            end do
        end do
        
        do i = 1, n
            autovalores(i) = A(i, i)
        end do
        autovetores = V
    end subroutine jacobi_autovalores

end module decomposicao_espectral
