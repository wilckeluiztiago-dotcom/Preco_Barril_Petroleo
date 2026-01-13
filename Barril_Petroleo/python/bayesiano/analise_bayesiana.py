# ============================================================================
# MÓDULOS 81-90: ANÁLISE BAYESIANA
# Autor: Luiz Tiago Wilcke
# ============================================================================

import numpy as np
from typing import Dict, Tuple, List

# --- MÓDULO 81: INFERÊNCIA MCMC ---
class InferenciaMCMC:
    """Markov Chain Monte Carlo"""
    def __init__(self, n_iteracoes=10000, burn_in=1000):
        self.n_iteracoes = n_iteracoes
        self.burn_in = burn_in
        self.amostras = None
    
    def metropolis_hastings(self, log_posterior, theta_inicial, proposta_sigma):
        """Algoritmo Metropolis-Hastings"""
        theta_atual = theta_inicial
        log_p_atual = log_posterior(theta_atual)
        
        amostras = []
        aceitos = 0
        
        for i in range(self.n_iteracoes + self.burn_in):
            theta_proposto = theta_atual + np.random.normal(0, proposta_sigma, size=theta_atual.shape)
            log_p_proposto = log_posterior(theta_proposto)
            
            log_alpha = log_p_proposto - log_p_atual
            
            if np.log(np.random.uniform()) < log_alpha:
                theta_atual = theta_proposto
                log_p_atual = log_p_proposto
                aceitos += 1
            
            if i >= self.burn_in:
                amostras.append(theta_atual.copy())
        
        self.amostras = np.array(amostras)
        self.taxa_aceitacao = aceitos / (self.n_iteracoes + self.burn_in)
        return self.amostras

# --- MÓDULO 82: METROPOLIS-HASTINGS ---
class MetropolisHastings:
    """Implementação detalhada do MH"""
    def __init__(self):
        self.cadeia = []
    
    def amostrar(self, alvo_nao_normalizado, x0, n_amostras, sigma_proposta=1.0):
        x = x0
        for _ in range(n_amostras):
            x_proposto = x + np.random.normal(0, sigma_proposta)
            alpha = min(1, alvo_nao_normalizado(x_proposto) / (alvo_nao_normalizado(x) + 1e-10))
            if np.random.uniform() < alpha:
                x = x_proposto
            self.cadeia.append(x)
        return np.array(self.cadeia)

# --- MÓDULO 83: HAMILTONIAN MONTE CARLO ---
class HamiltonianMonteCarlo:
    """HMC/NUTS simplificado"""
    def __init__(self, n_leapfrog=10, tamanho_passo=0.1):
        self.n_leapfrog = n_leapfrog
        self.tamanho_passo = tamanho_passo
    
    def amostrar(self, log_prob, grad_log_prob, q_inicial, n_amostras):
        q = q_inicial.copy()
        amostras = []
        
        for _ in range(n_amostras):
            p = np.random.normal(size=q.shape)
            q_novo, p_novo = self._leapfrog(q.copy(), p.copy(), grad_log_prob)
            
            H_atual = -log_prob(q) + 0.5 * np.sum(p ** 2)
            H_novo = -log_prob(q_novo) + 0.5 * np.sum(p_novo ** 2)
            
            if np.random.uniform() < np.exp(H_atual - H_novo):
                q = q_novo
            
            amostras.append(q.copy())
        
        return np.array(amostras)
    
    def _leapfrog(self, q, p, grad_log_prob):
        p = p + 0.5 * self.tamanho_passo * grad_log_prob(q)
        for _ in range(self.n_leapfrog - 1):
            q = q + self.tamanho_passo * p
            p = p + self.tamanho_passo * grad_log_prob(q)
        q = q + self.tamanho_passo * p
        p = p + 0.5 * self.tamanho_passo * grad_log_prob(q)
        return q, -p

# --- MÓDULO 84: REGRESSÃO BAYESIANA ---
class RegressaoBayesiana:
    """Regressão linear Bayesiana"""
    def __init__(self, alpha=1.0, beta=1.0):
        self.alpha = alpha  # Precisão da priori
        self.beta = beta    # Precisão do ruído
        self.media_posterior = None
        self.cov_posterior = None
    
    def ajustar(self, X, y):
        n, d = X.shape
        
        # Posterior
        S_inv = self.alpha * np.eye(d) + self.beta * X.T @ X
        self.cov_posterior = np.linalg.inv(S_inv)
        self.media_posterior = self.beta * self.cov_posterior @ X.T @ y
        
        return self
    
    def prever(self, X_novo, retornar_std=True):
        media = X_novo @ self.media_posterior
        
        if retornar_std:
            var = 1/self.beta + np.sum(X_novo @ self.cov_posterior * X_novo, axis=1)
            return media, np.sqrt(var)
        return media

# --- MÓDULO 85: MODELO HIERÁRQUICO ---
class ModeloHierarquico:
    """Modelo hierárquico Bayesiano"""
    def __init__(self):
        self.hiperparametros = {}
        self.parametros_grupo = {}
    
    def especificar(self, dados_grupos):
        """Especifica modelo hierárquico"""
        n_grupos = len(dados_grupos)
        
        # Hiperprioris
        self.hiperparametros['mu_global'] = np.mean([np.mean(g) for g in dados_grupos])
        self.hiperparametros['sigma_global'] = np.std([np.mean(g) for g in dados_grupos])
        
        # Parâmetros por grupo
        for i, grupo in enumerate(dados_grupos):
            self.parametros_grupo[i] = {
                'mu': np.mean(grupo),
                'sigma': np.std(grupo)
            }

# --- MÓDULO 86: PRIORI INFORMATIVA ---
class PrioriInformativa:
    """Definição de distribuições a priori"""
    @staticmethod
    def normal(mu, sigma):
        def log_pdf(x):
            return -0.5 * ((x - mu) / sigma) ** 2 - np.log(sigma * np.sqrt(2 * np.pi))
        return log_pdf
    
    @staticmethod
    def gamma(alpha, beta):
        def log_pdf(x):
            if x <= 0:
                return -np.inf
            return (alpha - 1) * np.log(x) - beta * x
        return log_pdf
    
    @staticmethod
    def uniforme(a, b):
        def log_pdf(x):
            if a <= x <= b:
                return -np.log(b - a)
            return -np.inf
        return log_pdf

# --- MÓDULO 87: DIAGNÓSTICO DE CONVERGÊNCIA ---
class DiagnosticoConvergencia:
    """Diagnósticos para cadeias MCMC"""
    @staticmethod
    def gelman_rubin(cadeias):
        """Estatística R-hat de Gelman-Rubin"""
        m = len(cadeias)
        n = len(cadeias[0])
        
        medias_cadeia = [np.mean(c) for c in cadeias]
        media_global = np.mean(medias_cadeia)
        
        B = n / (m - 1) * sum((mu - media_global) ** 2 for mu in medias_cadeia)
        W = np.mean([np.var(c) for c in cadeias])
        
        var_estimada = (1 - 1/n) * W + (1/n) * B
        R_hat = np.sqrt(var_estimada / W) if W > 0 else 1.0
        
        return R_hat
    
    @staticmethod
    def tamanho_efetivo_amostras(cadeia):
        """Effective Sample Size (ESS)"""
        n = len(cadeia)
        acf = np.correlate(cadeia - np.mean(cadeia), cadeia - np.mean(cadeia), mode='full')
        acf = acf[n-1:] / acf[n-1]
        
        soma_rho = 0
        for i in range(1, n):
            if acf[i] < 0:
                break
            soma_rho += acf[i]
        
        ess = n / (1 + 2 * soma_rho)
        return max(1, ess)

# --- MÓDULO 88: PREDIÇÃO POSTERIOR ---
class PredicaoPosterior:
    """Predição usando distribuição posterior"""
    def __init__(self, amostras_posterior):
        self.amostras = amostras_posterior
    
    def prever_intervalo(self, X_novo, modelo_func, nivel_credibilidade=0.95):
        previsoes = []
        for theta in self.amostras:
            previsoes.append(modelo_func(X_novo, theta))
        
        previsoes = np.array(previsoes)
        alpha = (1 - nivel_credibilidade) / 2
        
        return {
            'media': np.mean(previsoes, axis=0),
            'mediana': np.median(previsoes, axis=0),
            'ic_inferior': np.percentile(previsoes, alpha * 100, axis=0),
            'ic_superior': np.percentile(previsoes, (1 - alpha) * 100, axis=0)
        }

# --- MÓDULO 89: COMPARAÇÃO DE MODELOS BAYESIANOS ---
class ComparacaoModelosBayesianos:
    """WAIC e LOO-CV"""
    @staticmethod
    def waic(log_likelihoods):
        """Widely Applicable Information Criterion"""
        lppd = np.sum(np.log(np.mean(np.exp(log_likelihoods), axis=0)))
        p_waic = np.sum(np.var(log_likelihoods, axis=0))
        waic = -2 * (lppd - p_waic)
        return waic
    
    @staticmethod
    def fator_bayes(log_evidencia_modelo1, log_evidencia_modelo2):
        """Fator de Bayes"""
        return np.exp(log_evidencia_modelo1 - log_evidencia_modelo2)

# --- MÓDULO 90: QUANTIFICAÇÃO DE INCERTEZA ---
class QuantificacaoIncerteza:
    """Quantificação de incerteza nas previsões"""
    @staticmethod
    def intervalo_credibilidade(amostras, nivel=0.95):
        alpha = (1 - nivel) / 2
        return {
            'inferior': np.percentile(amostras, alpha * 100),
            'superior': np.percentile(amostras, (1 - alpha) * 100),
            'mediana': np.median(amostras),
            'media': np.mean(amostras)
        }
    
    @staticmethod
    def hdi(amostras, nivel=0.95):
        """Highest Density Interval"""
        amostras_ord = np.sort(amostras)
        n = len(amostras)
        intervalo_tamanho = int(np.ceil(nivel * n))
        
        melhores = [amostras_ord[0], amostras_ord[intervalo_tamanho - 1]]
        menor_largura = melhores[1] - melhores[0]
        
        for i in range(n - intervalo_tamanho):
            largura = amostras_ord[i + intervalo_tamanho] - amostras_ord[i]
            if largura < menor_largura:
                menor_largura = largura
                melhores = [amostras_ord[i], amostras_ord[i + intervalo_tamanho]]
        
        return {'inferior': melhores[0], 'superior': melhores[1]}
