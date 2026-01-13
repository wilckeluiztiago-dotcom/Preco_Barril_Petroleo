! ============================================================================
! MÓDULO 15: CONSTANTES FÍSICAS E ECONÔMICAS
! Autor: Luiz Tiago Wilcke
! ============================================================================
module constantes_fisicas
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 307)
    
    ! Constantes matemáticas
    real(dp), parameter :: PI = 3.14159265358979323846_dp
    real(dp), parameter :: E = 2.71828182845904523536_dp
    real(dp), parameter :: PHI = 1.61803398874989484820_dp
    
    ! Constantes para conversão de barril
    real(dp), parameter :: LITROS_POR_BARRIL = 158.987294928_dp
    real(dp), parameter :: GALOES_POR_BARRIL = 42.0_dp
    
    ! Constantes econômicas típicas
    real(dp), parameter :: TAXA_LIVRE_RISCO_TIPICA = 0.05_dp
    real(dp), parameter :: VOLATILIDADE_TIPICA_PETROLEO = 0.30_dp
    
    ! Dias de negociação por ano
    integer, parameter :: DIAS_NEGOCIACAO_ANO = 252
    
contains

    function converter_barril_para_litros(barreis) result(litros)
        real(dp), intent(in) :: barreis
        real(dp) :: litros
        litros = barreis * LITROS_POR_BARRIL
    end function converter_barril_para_litros

    function converter_litros_para_barril(litros) result(barreis)
        real(dp), intent(in) :: litros
        real(dp) :: barreis
        barreis = litros / LITROS_POR_BARRIL
    end function converter_litros_para_barril

    function retorno_anualizado(retorno_diario) result(retorno_anual)
        real(dp), intent(in) :: retorno_diario
        real(dp) :: retorno_anual
        retorno_anual = retorno_diario * real(DIAS_NEGOCIACAO_ANO, dp)
    end function retorno_anualizado

    function volatilidade_anualizada(vol_diaria) result(vol_anual)
        real(dp), intent(in) :: vol_diaria
        real(dp) :: vol_anual
        vol_anual = vol_diaria * sqrt(real(DIAS_NEGOCIACAO_ANO, dp))
    end function volatilidade_anualizada

    function valor_presente(valor_futuro, taxa, periodos) result(vp)
        real(dp), intent(in) :: valor_futuro, taxa
        integer, intent(in) :: periodos
        real(dp) :: vp
        vp = valor_futuro / (1.0_dp + taxa)**periodos
    end function valor_presente

    function valor_futuro(valor_presente_val, taxa, periodos) result(vf)
        real(dp), intent(in) :: valor_presente_val, taxa
        integer, intent(in) :: periodos
        real(dp) :: vf
        vf = valor_presente_val * (1.0_dp + taxa)**periodos
    end function valor_futuro

end module constantes_fisicas
