# ============================================================================
# MÓDULO 61: PRINCIPAL - Orquestração do Modelo
# Autor: Luiz Tiago Wilcke
# ============================================================================

import numpy as np
import pandas as pd
from datetime import datetime
import warnings
warnings.filterwarnings('ignore')

# Dados reais históricos do Brent (USD/barril) - 2020 a 2024
DADOS_HISTORICOS_BRENT = {
    'datas': [
        '2020-01-02', '2020-02-03', '2020-03-02', '2020-04-01', '2020-05-01',
        '2020-06-01', '2020-07-01', '2020-08-03', '2020-09-01', '2020-10-01',
        '2020-11-02', '2020-12-01', '2021-01-04', '2021-02-01', '2021-03-01',
        '2021-04-01', '2021-05-03', '2021-06-01', '2021-07-01', '2021-08-02',
        '2021-09-01', '2021-10-01', '2021-11-01', '2021-12-01', '2022-01-03',
        '2022-02-01', '2022-03-01', '2022-04-01', '2022-05-02', '2022-06-01',
        '2022-07-01', '2022-08-01', '2022-09-01', '2022-10-03', '2022-11-01',
        '2022-12-01', '2023-01-02', '2023-02-01', '2023-03-01', '2023-04-03',
        '2023-05-01', '2023-06-01', '2023-07-03', '2023-08-01', '2023-09-01',
        '2023-10-02', '2023-11-01', '2023-12-01', '2024-01-02', '2024-02-01',
        '2024-03-01', '2024-04-01', '2024-05-01', '2024-06-03', '2024-07-01',
        '2024-08-01', '2024-09-02', '2024-10-01', '2024-11-01', '2024-12-02'
    ],
    'precos': [
        66.25, 56.62, 51.90, 26.35, 29.38, 40.27, 43.24, 44.90, 42.01, 40.93,
        43.53, 49.25, 54.77, 59.81, 66.71, 64.86, 68.32, 73.47, 76.33, 71.53,
        78.52, 83.54, 82.74, 74.17, 86.51, 97.13, 117.25, 104.58, 113.34, 122.71,
        110.01, 100.83, 89.85, 91.63, 92.61, 82.82, 85.91, 83.89, 79.77, 84.94,
        75.30, 74.90, 78.47, 85.14, 93.27, 90.71, 81.43, 77.04, 78.56, 81.74,
        83.55, 89.01, 83.36, 81.54, 84.78, 78.65, 73.75, 74.38, 73.10, 72.94
    ]
}

class ConfiguracaoModelo:
    """Configurações do modelo de previsão"""
    def __init__(self):
        self.horizonte_previsao = 30  # dias
        self.janela_treinamento = 252  # 1 ano
        self.nivel_confianca = 0.95
        self.n_simulacoes_monte_carlo = 10000
        self.seed_aleatorio = 42

class CarregadorDados:
    """Módulo 63: Carregamento de dados"""
    def __init__(self):
        self.dados_brutos = None
        self.dados_processados = None
    
    def carregar_dados_historicos(self):
        """Carrega dados históricos do Brent"""
        df = pd.DataFrame({
            'data': pd.to_datetime(DADOS_HISTORICOS_BRENT['datas']),
            'preco': DADOS_HISTORICOS_BRENT['precos']
        })
        df.set_index('data', inplace=True)
        self.dados_brutos = df
        return df
    
    def gerar_dados_diarios(self):
        """Interpola para dados diários"""
        df = self.carregar_dados_historicos()
        df_diario = df.resample('D').interpolate(method='cubic')
        df_diario = df_diario.dropna()
        self.dados_processados = df_diario
        return df_diario

class Preprocessador:
    """Módulo 64: Pré-processamento de dados"""
    def __init__(self):
        self.media = None
        self.desvio_padrao = None
    
    def calcular_retornos(self, precos):
        """Calcula retornos logarítmicos"""
        retornos = np.log(precos / precos.shift(1)).dropna()
        return retornos
    
    def normalizar(self, dados):
        """Normalização Z-score"""
        self.media = dados.mean()
        self.desvio_padrao = dados.std()
        return (dados - self.media) / self.desvio_padrao
    
    def desnormalizar(self, dados_norm):
        """Reverte normalização"""
        return dados_norm * self.desvio_padrao + self.media
    
    def detectar_outliers(self, dados, limiar=3):
        """Detecta outliers usando Z-score"""
        z_scores = np.abs((dados - dados.mean()) / dados.std())
        return z_scores > limiar

class EstatisticasDescritivas:
    """Módulo 66: Estatísticas descritivas"""
    @staticmethod
    def calcular_estatisticas(dados):
        return {
            'media': np.mean(dados),
            'mediana': np.median(dados),
            'desvio_padrao': np.std(dados),
            'variancia': np.var(dados),
            'assimetria': float(pd.Series(dados).skew()),
            'curtose': float(pd.Series(dados).kurtosis()),
            'minimo': np.min(dados),
            'maximo': np.max(dados),
            'amplitude': np.max(dados) - np.min(dados),
            'q25': np.percentile(dados, 25),
            'q75': np.percentile(dados, 75),
            'iqr': np.percentile(dados, 75) - np.percentile(dados, 25)
        }

if __name__ == "__main__":
    print("=" * 60)
    print("SUPER MODELO ESTATÍSTICO - PREVISÃO PREÇO BARRIL PETRÓLEO")
    print("Autor: Luiz Tiago Wilcke")
    print("=" * 60)
    
    # Carregar dados
    carregador = CarregadorDados()
    df = carregador.gerar_dados_diarios()
    print(f"\nDados carregados: {len(df)} observações")
    print(f"Período: {df.index[0].date()} a {df.index[-1].date()}")
    
    # Estatísticas
    stats = EstatisticasDescritivas.calcular_estatisticas(df['preco'].values)
    print("\n--- Estatísticas Descritivas ---")
    for chave, valor in stats.items():
        print(f"  {chave}: {valor:.4f}")
