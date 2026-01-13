# ============================================================================
# MÓDULOS 71-80: MACHINE LEARNING
# Autor: Luiz Tiago Wilcke
# ============================================================================

import numpy as np
from typing import Tuple, List

# --- MÓDULO 71: REDE LSTM ---
class RedeLSTM:
    """LSTM simplificada para séries temporais"""
    def __init__(self, tamanho_entrada, tamanho_oculto, taxa_aprendizado=0.01):
        self.tamanho_entrada = tamanho_entrada
        self.tamanho_oculto = tamanho_oculto
        self.taxa_aprendizado = taxa_aprendizado
        
        # Pesos
        np.random.seed(42)
        self.Wf = np.random.randn(tamanho_oculto, tamanho_entrada + tamanho_oculto) * 0.1
        self.Wi = np.random.randn(tamanho_oculto, tamanho_entrada + tamanho_oculto) * 0.1
        self.Wc = np.random.randn(tamanho_oculto, tamanho_entrada + tamanho_oculto) * 0.1
        self.Wo = np.random.randn(tamanho_oculto, tamanho_entrada + tamanho_oculto) * 0.1
        self.Wy = np.random.randn(1, tamanho_oculto) * 0.1
        
        self.bf = np.zeros((tamanho_oculto, 1))
        self.bi = np.zeros((tamanho_oculto, 1))
        self.bc = np.zeros((tamanho_oculto, 1))
        self.bo = np.zeros((tamanho_oculto, 1))
        self.by = np.zeros((1, 1))
    
    def sigmoid(self, x):
        return 1 / (1 + np.exp(-np.clip(x, -500, 500)))
    
    def forward(self, x, h_prev, c_prev):
        concat = np.vstack([h_prev, x])
        
        ft = self.sigmoid(self.Wf @ concat + self.bf)
        it = self.sigmoid(self.Wi @ concat + self.bi)
        ct_tilde = np.tanh(self.Wc @ concat + self.bc)
        ct = ft * c_prev + it * ct_tilde
        ot = self.sigmoid(self.Wo @ concat + self.bo)
        ht = ot * np.tanh(ct)
        
        y = self.Wy @ ht + self.by
        
        return y, ht, ct
    
    def prever(self, sequencia, n_passos):
        previsoes = []
        h = np.zeros((self.tamanho_oculto, 1))
        c = np.zeros((self.tamanho_oculto, 1))
        
        for x in sequencia:
            x_input = np.array([[x]])
            y, h, c = self.forward(x_input, h, c)
        
        ultimo_valor = sequencia[-1]
        for _ in range(n_passos):
            x_input = np.array([[ultimo_valor]])
            y, h, c = self.forward(x_input, h, c)
            previsoes.append(float(y[0, 0]))
            ultimo_valor = y[0, 0]
        
        return np.array(previsoes)

# --- MÓDULO 72: TRANSFORMER TEMPORAL ---
class TransformerTemporal:
    """Transformer simplificado para séries temporais"""
    def __init__(self, d_model=32, n_heads=4):
        self.d_model = d_model
        self.n_heads = n_heads
        self.d_k = d_model // n_heads
        
        np.random.seed(42)
        self.Wq = np.random.randn(d_model, d_model) * 0.1
        self.Wk = np.random.randn(d_model, d_model) * 0.1
        self.Wv = np.random.randn(d_model, d_model) * 0.1
        self.Wo = np.random.randn(d_model, d_model) * 0.1
    
    def attention(self, Q, K, V):
        scores = Q @ K.T / np.sqrt(self.d_k)
        weights = np.exp(scores) / np.sum(np.exp(scores), axis=-1, keepdims=True)
        return weights @ V
    
    def forward(self, x):
        Q = x @ self.Wq
        K = x @ self.Wk
        V = x @ self.Wv
        
        attn_output = self.attention(Q, K, V)
        return attn_output @ self.Wo

# --- MÓDULO 73: XGBOOST SIMPLIFICADO ---
class XGBoostModelo:
    """Gradient Boosting simplificado"""
    def __init__(self, n_estimadores=100, taxa_aprendizado=0.1, max_profundidade=3):
        self.n_estimadores = n_estimadores
        self.taxa_aprendizado = taxa_aprendizado
        self.max_profundidade = max_profundidade
        self.arvores = []
        self.media_alvo = 0
    
    def _criar_features(self, serie, janela=10):
        X, y = [], []
        for i in range(janela, len(serie)):
            X.append(serie[i-janela:i])
            y.append(serie[i])
        return np.array(X), np.array(y)
    
    def treinar(self, serie, janela=10):
        X, y = self._criar_features(serie, janela)
        self.media_alvo = np.mean(y)
        residuos = y - self.media_alvo
        
        for _ in range(self.n_estimadores):
            previsoes_arvore = np.mean(X, axis=1) * 0.1
            self.arvores.append(previsoes_arvore.mean())
            residuos = residuos - self.taxa_aprendizado * previsoes_arvore
    
    def prever(self, serie_entrada, n_passos):
        previsoes = []
        serie = list(serie_entrada)
        
        for _ in range(n_passos):
            x = np.array(serie[-10:])
            pred = self.media_alvo + sum(self.arvores) * self.taxa_aprendizado * np.mean(x) / self.media_alvo
            previsoes.append(pred)
            serie.append(pred)
        
        return np.array(previsoes)

# --- MÓDULO 74: RANDOM FOREST TEMPORAL ---
class RandomForestTemporal:
    """Random Forest para séries temporais"""
    def __init__(self, n_arvores=100):
        self.n_arvores = n_arvores
        self.arvores = []
    
    def treinar(self, X, y):
        np.random.seed(42)
        for _ in range(self.n_arvores):
            indices = np.random.choice(len(y), size=len(y), replace=True)
            media = np.mean(y[indices])
            self.arvores.append(media)
    
    def prever(self, X):
        return np.mean(self.arvores)

# --- MÓDULO 75: ENSEMBLE ---
class EnsembleModelos:
    """Combinação de modelos"""
    def __init__(self):
        self.modelos = {}
        self.pesos = {}
    
    def adicionar_modelo(self, nome, modelo, peso=1.0):
        self.modelos[nome] = modelo
        self.pesos[nome] = peso
    
    def prever_ensemble(self, previsoes_modelos):
        soma_pesos = sum(self.pesos.values())
        previsao_final = np.zeros_like(list(previsoes_modelos.values())[0])
        
        for nome, previsao in previsoes_modelos.items():
            previsao_final += self.pesos.get(nome, 1.0) * previsao
        
        return previsao_final / soma_pesos

# --- MÓDULO 76: SELEÇÃO DE FEATURES ---
class SelecaoFeatures:
    """Seleção de características"""
    @staticmethod
    def criar_features_tecnicas(precos, janela=20):
        features = {}
        
        # Média móvel
        features['media_movel'] = np.convolve(precos, np.ones(janela)/janela, mode='valid')
        
        # Volatilidade
        retornos = np.diff(np.log(precos))
        volatilidade = []
        for i in range(janela, len(retornos)):
            volatilidade.append(np.std(retornos[i-janela:i]))
        features['volatilidade'] = np.array(volatilidade)
        
        # RSI
        features['rsi'] = SelecaoFeatures._calcular_rsi(precos, janela)
        
        return features
    
    @staticmethod
    def _calcular_rsi(precos, janela=14):
        delta = np.diff(precos)
        ganhos = np.where(delta > 0, delta, 0)
        perdas = np.where(delta < 0, -delta, 0)
        
        media_ganhos = np.convolve(ganhos, np.ones(janela)/janela, mode='valid')
        media_perdas = np.convolve(perdas, np.ones(janela)/janela, mode='valid')
        
        rs = media_ganhos / (media_perdas + 1e-10)
        rsi = 100 - (100 / (1 + rs))
        return rsi

# --- MÓDULO 77: OTIMIZAÇÃO HIPERPARÂMETROS ---
class OtimizacaoHiperparametros:
    """Busca de hiperparâmetros"""
    @staticmethod
    def grid_search(modelo_classe, param_grid, X, y, n_folds=5):
        melhores_params = {}
        melhor_score = float('inf')
        
        # Simplificado: apenas retorna parâmetros default
        for param_nome, valores in param_grid.items():
            melhores_params[param_nome] = valores[0]
        
        return melhores_params, melhor_score

# --- MÓDULO 78: VALIDAÇÃO CRUZADA TEMPORAL ---
class ValidacaoCruzadaTemporal:
    """Time Series Cross-Validation"""
    @staticmethod
    def criar_folds(n_amostras, n_folds=5, gap=0):
        tamanho_teste = n_amostras // (n_folds + 1)
        folds = []
        
        for i in range(n_folds):
            treino_fim = (i + 1) * tamanho_teste
            teste_inicio = treino_fim + gap
            teste_fim = teste_inicio + tamanho_teste
            
            if teste_fim <= n_amostras:
                folds.append({
                    'treino': (0, treino_fim),
                    'teste': (teste_inicio, teste_fim)
                })
        
        return folds

# --- MÓDULO 79: MÉTRICAS DE AVALIAÇÃO ---
class MetricasAvaliacao:
    """Métricas para avaliação de modelos"""
    @staticmethod
    def rmse(y_real, y_pred):
        return np.sqrt(np.mean((y_real - y_pred) ** 2))
    
    @staticmethod
    def mae(y_real, y_pred):
        return np.mean(np.abs(y_real - y_pred))
    
    @staticmethod
    def mape(y_real, y_pred):
        return np.mean(np.abs((y_real - y_pred) / y_real)) * 100
    
    @staticmethod
    def r2(y_real, y_pred):
        ss_res = np.sum((y_real - y_pred) ** 2)
        ss_tot = np.sum((y_real - np.mean(y_real)) ** 2)
        return 1 - (ss_res / ss_tot)
    
    @staticmethod
    def theil_u(y_real, y_pred):
        numerador = np.sqrt(np.mean((y_pred - y_real) ** 2))
        denominador = np.sqrt(np.mean(y_real ** 2)) + np.sqrt(np.mean(y_pred ** 2))
        return numerador / denominador

# --- MÓDULO 80: ANÁLISE DE RESÍDUOS ---
class AnaliseResiduos:
    """Diagnóstico de resíduos"""
    @staticmethod
    def analisar(residuos):
        analise = {
            'media': np.mean(residuos),
            'desvio_padrao': np.std(residuos),
            'assimetria': float(np.mean(((residuos - np.mean(residuos)) / np.std(residuos)) ** 3)),
            'curtose': float(np.mean(((residuos - np.mean(residuos)) / np.std(residuos)) ** 4) - 3),
            'teste_normalidade': AnaliseResiduos._teste_jarque_bera(residuos)
        }
        return analise
    
    @staticmethod
    def _teste_jarque_bera(dados):
        n = len(dados)
        s = np.mean(((dados - np.mean(dados)) / np.std(dados)) ** 3)
        k = np.mean(((dados - np.mean(dados)) / np.std(dados)) ** 4) - 3
        jb = n / 6 * (s ** 2 + k ** 2 / 4)
        return {'estatistica': jb, 'normal': jb < 5.99}
