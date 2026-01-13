# ============================================================================
# MÓDULOS 67-70: ORQUESTRAÇÃO AVANÇADA
# Autor: Luiz Tiago Wilcke
# ============================================================================

import numpy as np
import json
import logging
from datetime import datetime

# --- MÓDULO 67: CACHE DE RESULTADOS ---
class CacheResultados:
    """Sistema de cache para resultados intermediários"""
    def __init__(self):
        self.cache = {}
        self.timestamps = {}
    
    def salvar(self, chave, valor):
        self.cache[chave] = valor
        self.timestamps[chave] = datetime.now()
    
    def recuperar(self, chave):
        return self.cache.get(chave)
    
    def existe(self, chave):
        return chave in self.cache
    
    def limpar(self):
        self.cache.clear()
        self.timestamps.clear()

# --- MÓDULO 68: LOGGER ---
class Logger:
    """Sistema de logging"""
    def __init__(self, nome_arquivo='modelo_petroleo.log'):
        logging.basicConfig(
            level=logging.INFO,
            format='%(asctime)s - %(levelname)s - %(message)s',
            handlers=[
                logging.FileHandler(nome_arquivo),
                logging.StreamHandler()
            ]
        )
        self.logger = logging.getLogger(__name__)
    
    def info(self, mensagem):
        self.logger.info(mensagem)
    
    def erro(self, mensagem):
        self.logger.error(mensagem)
    
    def aviso(self, mensagem):
        self.logger.warning(mensagem)

# --- MÓDULO 69: VALIDADOR ---
class Validador:
    """Validação de dados"""
    @staticmethod
    def validar_serie_temporal(dados):
        erros = []
        if len(dados) < 30:
            erros.append("Série muito curta (mínimo 30 observações)")
        if np.any(np.isnan(dados)):
            erros.append("Dados contêm valores NaN")
        if np.any(np.isinf(dados)):
            erros.append("Dados contêm valores infinitos")
        if np.any(dados <= 0):
            erros.append("Preços devem ser positivos")
        return len(erros) == 0, erros

# --- MÓDULO 70: EXPORTADOR ---
class Exportador:
    """Exportação de resultados"""
    @staticmethod
    def salvar_json(dados, caminho):
        with open(caminho, 'w') as f:
            json.dump(dados, f, indent=2, default=str)
    
    @staticmethod
    def salvar_csv(df, caminho):
        df.to_csv(caminho)
