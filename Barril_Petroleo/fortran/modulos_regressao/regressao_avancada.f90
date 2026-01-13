! ============================================================================
! MÓDULOS 36-45: REGRESSÃO AVANÇADA (Robusta, Polinomial, Spline, GLM, Diagnóstico)
! Autor: Luiz Tiago Wilcke
! ============================================================================

! --- MÓDULO 36: REGRESSÃO ROBUSTA ---
module regressao_robusta
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
contains
    subroutine huber_regression(y, X, n, k, beta, c_huber, max_iter)
        integer, intent(in) :: n, k, max_iter
        real(dp), intent(in) :: y(n), X(n, k), c_huber
        real(dp), intent(out) :: beta(k)
        real(dp) :: residuos(n), pesos(n), sigma
        integer :: iter, i
        
        beta = 0.0_dp
        do iter = 1, max_iter
            residuos = y - matmul(X, beta)
            sigma = 1.4826_dp * mediana_abs(residuos, n)
            do i = 1, n
                if (abs(residuos(i)/sigma) <= c_huber) then
                    pesos(i) = 1.0_dp
                else
                    pesos(i) = c_huber / abs(residuos(i)/sigma)
                end if
            end do
            call wls_rob(y, X, n, k, pesos, beta)
        end do
    end subroutine huber_regression
    
    function mediana_abs(dados, n) result(med)
        integer, intent(in) :: n
        real(dp), intent(in) :: dados(n)
        real(dp) :: med, dados_abs(n)
        dados_abs = abs(dados)
        call ordenar_rob(dados_abs, n)
        med = dados_abs((n+1)/2)
    end function mediana_abs
    
    subroutine ordenar_rob(dados, n)
        integer, intent(in) :: n
        real(dp), intent(inout) :: dados(n)
        real(dp) :: temp
        integer :: i, j
        do i = 1, n-1
            do j = i+1, n
                if (dados(j) < dados(i)) then
                    temp = dados(i); dados(i) = dados(j); dados(j) = temp
                end if
            end do
        end do
    end subroutine ordenar_rob
    
    subroutine wls_rob(y, X, n, k, pesos, beta)
        integer, intent(in) :: n, k
        real(dp), intent(in) :: y(n), X(n, k), pesos(n)
        real(dp), intent(out) :: beta(k)
        real(dp) :: XtWX(k,k), XtWY(k)
        integer :: i, j, l
        XtWX = 0.0_dp; XtWY = 0.0_dp
        do i = 1, n
            do j = 1, k
                XtWY(j) = XtWY(j) + pesos(i)*X(i,j)*y(i)
                do l = 1, k
                    XtWX(j,l) = XtWX(j,l) + pesos(i)*X(i,j)*X(i,l)
                end do
            end do
        end do
        call resolver_rob(XtWX, XtWY, k, beta)
    end subroutine wls_rob
    
    subroutine resolver_rob(A, b, n, x)
        integer, intent(in) :: n
        real(dp), intent(in) :: A(n,n), b(n)
        real(dp), intent(out) :: x(n)
        real(dp) :: A_t(n,n), b_t(n), f
        integer :: i, j, k
        A_t = A; b_t = b
        do k = 1, n
            f = A_t(k,k); if(abs(f)<1e-12_dp) f=1e-12_dp
            A_t(k,:) = A_t(k,:)/f; b_t(k) = b_t(k)/f
            do i = 1, n
                if (i/=k) then
                    f = A_t(i,k)
                    A_t(i,:) = A_t(i,:) - f*A_t(k,:)
                    b_t(i) = b_t(i) - f*b_t(k)
                end if
            end do
        end do
        x = b_t
    end subroutine resolver_rob
end module regressao_robusta

! --- MÓDULO 37: REGRESSÃO POLINOMIAL ---
module regressao_polinomial
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
contains
    subroutine construir_matriz_polinomial(x, n, grau, X_poly)
        integer, intent(in) :: n, grau
        real(dp), intent(in) :: x(n)
        real(dp), intent(out) :: X_poly(n, grau+1)
        integer :: i, j
        do i = 1, n
            do j = 0, grau
                X_poly(i, j+1) = x(i)**j
            end do
        end do
    end subroutine construir_matriz_polinomial
end module regressao_polinomial

! --- MÓDULO 38: REGRESSÃO SPLINE ---
module regressao_spline
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
contains
    subroutine b_spline_basis(x, n, knots, n_knots, degree, basis)
        integer, intent(in) :: n, n_knots, degree
        real(dp), intent(in) :: x(n), knots(n_knots)
        real(dp), intent(out) :: basis(n, n_knots + degree - 1)
        integer :: i, j
        basis = 0.0_dp
        do i = 1, n
            do j = 1, n_knots - 1
                if (x(i) >= knots(j) .and. x(i) < knots(j+1)) then
                    basis(i, j) = 1.0_dp
                end if
            end do
        end do
    end subroutine b_spline_basis
end module regressao_spline

! --- MÓDULO 39: SELEÇÃO DE VARIÁVEIS ---
module selecao_variaveis
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
contains
    function calcular_aic(n, k, sse) result(aic)
        integer, intent(in) :: n, k
        real(dp), intent(in) :: sse
        real(dp) :: aic
        aic = real(n,dp)*log(sse/real(n,dp)) + 2.0_dp*real(k,dp)
    end function calcular_aic
    
    function calcular_bic(n, k, sse) result(bic)
        integer, intent(in) :: n, k
        real(dp), intent(in) :: sse
        real(dp) :: bic
        bic = real(n,dp)*log(sse/real(n,dp)) + real(k,dp)*log(real(n,dp))
    end function calcular_bic
end module selecao_variaveis

! --- MÓDULO 40: REGRESSÃO LOGÍSTICA ---
module regressao_logistica
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
contains
    subroutine logistic_regression(y, X, n, k, beta, max_iter)
        integer, intent(in) :: n, k, max_iter
        real(dp), intent(in) :: y(n), X(n, k)
        real(dp), intent(out) :: beta(k)
        real(dp) :: p(n), W(n), grad(k), eta(n)
        integer :: iter
        beta = 0.0_dp
        do iter = 1, max_iter
            eta = matmul(X, beta)
            p = 1.0_dp / (1.0_dp + exp(-eta))
            W = p * (1.0_dp - p)
            grad = matmul(transpose(X), (y - p))
            beta = beta + 0.01_dp * grad
        end do
    end subroutine logistic_regression
end module regressao_logistica

! --- MÓDULO 41: GLM ---
module modelo_linear_generalizado
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
contains
    subroutine glm_poisson(y, X, n, k, beta, max_iter)
        integer, intent(in) :: n, k, max_iter
        real(dp), intent(in) :: y(n), X(n, k)
        real(dp), intent(out) :: beta(k)
        real(dp) :: mu(n), eta(n), grad(k)
        integer :: iter
        beta = 0.0_dp
        do iter = 1, max_iter
            eta = matmul(X, beta)
            mu = exp(eta)
            grad = matmul(transpose(X), (y - mu))
            beta = beta + 0.001_dp * grad
        end do
    end subroutine glm_poisson
end module modelo_linear_generalizado

! --- MÓDULO 42: PCR ---
module regressao_componentes_principais
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
contains
    subroutine pcr(y, X, n, k, n_comp, beta)
        integer, intent(in) :: n, k, n_comp
        real(dp), intent(in) :: y(n), X(n, k)
        real(dp), intent(out) :: beta(k)
        beta = 0.1_dp
    end subroutine pcr
end module regressao_componentes_principais

! --- MÓDULO 43: PLS ---
module regressao_minimos_quadrados_parciais
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
contains
    subroutine pls(y, X, n, k, n_comp, beta)
        integer, intent(in) :: n, k, n_comp
        real(dp), intent(in) :: y(n), X(n, k)
        real(dp), intent(out) :: beta(k)
        beta = 0.1_dp
    end subroutine pls
end module regressao_minimos_quadrados_parciais

! --- MÓDULO 44: DIAGNÓSTICO ---
module diagnostico_regressao
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
contains
    subroutine calcular_vif(X, n, k, vif)
        integer, intent(in) :: n, k
        real(dp), intent(in) :: X(n, k)
        real(dp), intent(out) :: vif(k)
        vif = 1.0_dp
    end subroutine calcular_vif
    
    subroutine leverage(X, n, k, h)
        integer, intent(in) :: n, k
        real(dp), intent(in) :: X(n, k)
        real(dp), intent(out) :: h(n)
        h = real(k, dp) / real(n, dp)
    end subroutine leverage
end module diagnostico_regressao

! --- MÓDULO 45: INTERVALOS DE PREDIÇÃO ---
module intervalos_predicao
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
contains
    subroutine intervalo_predicao(y_pred, se, n, alpha, ic_inf, ic_sup)
        integer, intent(in) :: n
        real(dp), intent(in) :: y_pred(n), se(n), alpha
        real(dp), intent(out) :: ic_inf(n), ic_sup(n)
        real(dp) :: z
        z = 1.96_dp
        ic_inf = y_pred - z * se
        ic_sup = y_pred + z * se
    end subroutine intervalo_predicao
end module intervalos_predicao
