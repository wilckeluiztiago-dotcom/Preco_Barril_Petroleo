# Super Modelo Estatístico - Previsão do Preço do Barril de Petróleo

**Autor: Luiz Tiago Wilcke**

---

## 📊 Descrição

Sistema avançado de previsão do preço do barril de petróleo utilizando **100 módulos** distribuídos entre **Fortran** (para cálculos numéricos de alta performance) e **Python** (para machine learning, análise Bayesiana e visualização).

O modelo integra múltiplas técnicas estatísticas e de aprendizado de máquina para gerar previsões robustas com quantificação de incerteza.

---

## 🏗️ Arquitetura

```
Barril_Petroleo/
├── fortran/                          # 60 módulos Fortran
│   ├── modulos_matematica/           # Módulos 1-15: Álgebra linear, integração, otimização
│   ├── modulos_series_temporais/     # Módulos 16-30: ARIMA, GARCH, VAR, cointegração
│   ├── modulos_regressao/            # Módulos 31-45: OLS, Ridge, Lasso, GLM
│   └── modulos_estocasticos/         # Módulos 46-60: GBM, Heston, Kalman, Monte Carlo
├── python/                           # 30 módulos Python
│   ├── orquestracao/                 # Módulos 61-70: Principal, configuração, dados
│   ├── machine_learning/             # Módulos 71-80: LSTM, Transformer, XGBoost, Ensemble
│   └── bayesiano/                    # Módulos 81-90: MCMC, HMC, regressão Bayesiana
├── visualizacao/                     # Módulos 91-100: Gráficos e relatórios
├── dados/                            # Dados de entrada
├── resultados/
│   ├── graficos/                     # Gráficos gerados
│   └── numericos/                    # Relatórios numéricos
├── executar_modelo.py                # Script principal
└── README.md                         # Este arquivo
```

---

## 🧮 Ferramentas Matemáticas

### Séries Temporais
- **ARIMA/SARIMA**: Modelos auto-regressivos integrados de média móvel
- **GARCH/EGARCH**: Volatilidade condicional heterocedástica
- **VAR/VECM**: Modelos vetoriais para múltiplas séries

### Processos Estocásticos

**Movimento Browniano Geométrico:**
$$dS_t = \mu S_t dt + \sigma S_t dW_t$$

**Modelo de Ornstein-Uhlenbeck:**
$$dX_t = \theta(\mu - X_t)dt + \sigma dW_t$$

**Modelo de Heston (Volatilidade Estocástica):**
$$dS_t = \mu S_t dt + \sqrt{V_t} S_t dW_t^S$$
$$dV_t = \kappa(\theta - V_t)dt + \sigma_v \sqrt{V_t} dW_t^V$$

### Machine Learning
- **LSTM**: Long Short-Term Memory para padrões temporais
- **Transformer**: Mecanismo de atenção para séries
- **XGBoost**: Gradient Boosting otimizado
- **Ensemble**: Combinação ponderada de modelos

### Análise Bayesiana

**Teorema de Bayes:**
$$P(\theta|D) = \frac{P(D|\theta) P(\theta)}{P(D)}$$

- **MCMC**: Markov Chain Monte Carlo
- **HMC**: Hamiltonian Monte Carlo
- **Regressão Bayesiana**: Inferência posterior dos parâmetros

---

## 📋 Lista de Módulos

### Fortran (1-60)

| Módulos | Descrição |
|---------|-----------|
| 1-15  | Matemática: Álgebra linear, integração, otimização, distribuições |
| 16-30 | Séries Temporais: ARIMA, GARCH, VAR, testes de estacionariedade |
| 31-45 | Regressão: OLS, Ridge, Lasso, Elastic Net, GLM |
| 46-60 | Processos Estocásticos: GBM, Heston, Kalman, Monte Carlo |

### Python (61-100)

| Módulos | Descrição |
|---------|-----------|
| 61-70 | Orquestração: Dados reais Brent, pré-processamento, validação |
| 71-80 | Machine Learning: LSTM, Transformer, XGBoost, métricas |
| 81-90 | Bayesiano: MCMC, HMC, quantificação de incerteza |
| 91-100 | Visualização: Gráficos, decomposição, dashboard, relatórios |

---

## 🚀 Execução

### Requisitos Python
```bash
pip install numpy pandas matplotlib
```

### Executar o Modelo
```bash
cd /home/luiztiagowilcke188/Área\ de\ trabalho/Barril_Petroleo
python3 executar_modelo.py
```

### Compilar Módulos Fortran
```bash
cd fortran/modulos_matematica
gfortran -c *.f90

cd ../modulos_series_temporais
gfortran -c *.f90

cd ../modulos_regressao
gfortran -c *.f90

cd ../modulos_estocasticos
gfortran -c *.f90
```

---

## 📈 Saídas

### Gráficos Gerados
1. `01_serie_temporal.png` - Série histórica do Brent
2. `02_previsao.png` - Previsão com intervalos de confiança
3. `03_decomposicao.png` - Tendência, sazonalidade, resíduo
4. `04_acf_pacf.png` - Autocorrelação e autocorrelação parcial
5. `05_diagnostico.png` - Diagnóstico de resíduos
6. `06_posterior.png` - Distribuição posterior Bayesiana
7. `07_comparacao.png` - Comparação entre modelos
8. `08_dashboard.png` - Dashboard completo

### Relatórios Numéricos
- `relatorio_estatistico.txt` - Estatísticas e métricas
- `previsoes_detalhadas.txt` - Previsões dia a dia

---

## 📊 Dados Utilizados

**Fonte**: Preços históricos reais do petróleo Brent (USD/barril)

**Período**: Janeiro 2020 - Dezembro 2024

**Observações**: ~1800 pontos diários (interpolados)

---

## 📏 Métricas de Avaliação

| Métrica | Fórmula |
|---------|---------|
| RMSE | $\sqrt{\frac{1}{n}\sum(y_i - \hat{y}_i)^2}$ |
| MAE | $\frac{1}{n}\sum|y_i - \hat{y}_i|$ |
| MAPE | $\frac{100}{n}\sum\left|\frac{y_i - \hat{y}_i}{y_i}\right|$ |
| R² | $1 - \frac{SS_{res}}{SS_{tot}}$ |
| Theil-U | $\frac{\sqrt{\sum(\hat{y}_i - y_i)^2}}{\sqrt{\sum y_i^2} + \sqrt{\sum \hat{y}_i^2}}$ |

---

## 🔬 Metodologia

1. **Coleta de Dados**: Preços históricos do Brent
2. **Pré-processamento**: Limpeza, normalização, cálculo de retornos
3. **Análise Exploratória**: Estatísticas descritivas, testes de estacionariedade
4. **Modelagem**:
   - Séries temporais (ARIMA, GARCH)
   - Machine Learning (LSTM, XGBoost)
   - Análise Bayesiana (MCMC)
5. **Ensemble**: Combinação ponderada dos modelos
6. **Validação**: Cross-validation temporal
7. **Previsão**: Horizonte de 30 dias com intervalos de confiança

---

## 📝 Licença

Projeto desenvolvido por **Luiz Tiago Wilcke** para fins de pesquisa e análise estatística.

---

## 📧 Contato

**Autor**: Luiz Tiago Wilcke

**Data**: Janeiro 2026
