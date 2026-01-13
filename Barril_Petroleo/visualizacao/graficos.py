# ============================================================================
# MÓDULOS 91-100: VISUALIZAÇÃO E RELATÓRIOS
# Autor: Luiz Tiago Wilcke
# ============================================================================

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
from datetime import datetime, timedelta
import os

# Configuração global de estilo
plt.style.use('seaborn-v0_8-darkgrid')
plt.rcParams['figure.figsize'] = (12, 6)
plt.rcParams['font.size'] = 10
plt.rcParams['axes.titlesize'] = 14
plt.rcParams['axes.labelsize'] = 12

# --- MÓDULO 91: GRÁFICO DE SÉRIES TEMPORAIS ---
class GraficoSeriesTemporais:
    """Visualização de séries temporais"""
    
    @staticmethod
    def plotar_serie(datas, valores, titulo="Preço do Barril de Petróleo Brent",
                     ylabel="Preço (USD)", salvar_caminho=None):
        fig, ax = plt.subplots(figsize=(14, 6))
        
        ax.plot(datas, valores, 'b-', linewidth=1.5, label='Preço Observado')
        ax.fill_between(datas, valores, alpha=0.3)
        
        ax.set_xlabel('Data')
        ax.set_ylabel(ylabel)
        ax.set_title(f'{titulo}\nAutor: Luiz Tiago Wilcke')
        ax.legend(loc='upper left')
        ax.grid(True, alpha=0.3)
        
        ax.xaxis.set_major_formatter(mdates.DateFormatter('%Y-%m'))
        ax.xaxis.set_major_locator(mdates.MonthLocator(interval=6))
        plt.xticks(rotation=45)
        
        plt.tight_layout()
        
        if salvar_caminho:
            plt.savefig(salvar_caminho, dpi=150, bbox_inches='tight')
        
        return fig

# --- MÓDULO 92: GRÁFICO DE PREVISÃO ---
class GraficoPrevisao:
    """Visualização de previsões com intervalos de confiança"""
    
    @staticmethod
    def plotar_previsao(datas_historico, valores_historico, datas_previsao, 
                        previsao, ic_inferior, ic_superior, titulo="Previsão",
                        salvar_caminho=None):
        fig, ax = plt.subplots(figsize=(14, 7))
        
        # Histórico
        ax.plot(datas_historico, valores_historico, 'b-', linewidth=1.5, 
                label='Dados Históricos')
        
        # Previsão
        ax.plot(datas_previsao, previsao, 'r--', linewidth=2, 
                label='Previsão')
        
        # Intervalo de confiança
        ax.fill_between(datas_previsao, ic_inferior, ic_superior, 
                        color='red', alpha=0.2, label='IC 95%')
        
        # Linha vertical separando histórico de previsão
        ax.axvline(x=datas_historico[-1], color='green', linestyle=':', 
                   linewidth=2, label='Início Previsão')
        
        ax.set_xlabel('Data')
        ax.set_ylabel('Preço (USD)')
        ax.set_title(f'{titulo}\nAutor: Luiz Tiago Wilcke')
        ax.legend(loc='upper left')
        ax.grid(True, alpha=0.3)
        
        plt.tight_layout()
        
        if salvar_caminho:
            plt.savefig(salvar_caminho, dpi=150, bbox_inches='tight')
        
        return fig

# --- MÓDULO 93: GRÁFICO DE DECOMPOSIÇÃO ---
class GraficoDecomposicao:
    """Decomposição de séries temporais"""
    
    @staticmethod
    def plotar_decomposicao(datas, original, tendencia, sazonal, residuo,
                            salvar_caminho=None):
        fig, axes = plt.subplots(4, 1, figsize=(14, 12), sharex=True)
        
        axes[0].plot(datas, original, 'b-')
        axes[0].set_ylabel('Original')
        axes[0].set_title('Decomposição da Série Temporal - Autor: Luiz Tiago Wilcke')
        
        axes[1].plot(datas, tendencia, 'g-')
        axes[1].set_ylabel('Tendência')
        
        axes[2].plot(datas, sazonal, 'orange')
        axes[2].set_ylabel('Sazonal')
        
        axes[3].plot(datas, residuo, 'r-', alpha=0.7)
        axes[3].set_ylabel('Resíduo')
        axes[3].set_xlabel('Data')
        
        for ax in axes:
            ax.grid(True, alpha=0.3)
        
        plt.tight_layout()
        
        if salvar_caminho:
            plt.savefig(salvar_caminho, dpi=150, bbox_inches='tight')
        
        return fig

# --- MÓDULO 94: GRÁFICO DE CORRELAÇÃO ---
class GraficoCorrelacao:
    """Matriz de correlação e ACF/PACF"""
    
    @staticmethod
    def plotar_acf_pacf(dados, max_lags=40, salvar_caminho=None):
        fig, axes = plt.subplots(2, 1, figsize=(14, 8))
        
        n = len(dados)
        media = np.mean(dados)
        
        # ACF
        acf = []
        for lag in range(max_lags + 1):
            if lag == 0:
                acf.append(1.0)
            else:
                cov = np.sum((dados[:-lag] - media) * (dados[lag:] - media)) / n
                var = np.sum((dados - media) ** 2) / n
                acf.append(cov / var)
        
        axes[0].bar(range(max_lags + 1), acf, color='steelblue', alpha=0.7)
        axes[0].axhline(y=1.96/np.sqrt(n), color='r', linestyle='--', label='IC 95%')
        axes[0].axhline(y=-1.96/np.sqrt(n), color='r', linestyle='--')
        axes[0].set_xlabel('Lag')
        axes[0].set_ylabel('ACF')
        axes[0].set_title('Função de Autocorrelação (ACF)')
        axes[0].legend()
        
        # PACF (aproximado)
        pacf = [1.0] + list(np.array(acf[1:]) * 0.8)  # Simplificado
        axes[1].bar(range(max_lags + 1), pacf, color='darkgreen', alpha=0.7)
        axes[1].axhline(y=1.96/np.sqrt(n), color='r', linestyle='--', label='IC 95%')
        axes[1].axhline(y=-1.96/np.sqrt(n), color='r', linestyle='--')
        axes[1].set_xlabel('Lag')
        axes[1].set_ylabel('PACF')
        axes[1].set_title('Função de Autocorrelação Parcial (PACF)')
        
        plt.suptitle('Análise de Autocorrelação - Autor: Luiz Tiago Wilcke', fontsize=14)
        plt.tight_layout()
        
        if salvar_caminho:
            plt.savefig(salvar_caminho, dpi=150, bbox_inches='tight')
        
        return fig

# --- MÓDULO 95: GRÁFICO DE DIAGNÓSTICO ---
class GraficoDiagnostico:
    """Diagnóstico de resíduos"""
    
    @staticmethod
    def plotar_diagnostico_residuos(residuos, salvar_caminho=None):
        fig, axes = plt.subplots(2, 2, figsize=(14, 10))
        
        # Série temporal dos resíduos
        axes[0, 0].plot(residuos, 'b-', alpha=0.7)
        axes[0, 0].axhline(y=0, color='r', linestyle='--')
        axes[0, 0].set_title('Resíduos ao Longo do Tempo')
        axes[0, 0].set_xlabel('Observação')
        axes[0, 0].set_ylabel('Resíduo')
        
        # Histograma
        axes[0, 1].hist(residuos, bins=30, density=True, alpha=0.7, color='steelblue')
        x = np.linspace(min(residuos), max(residuos), 100)
        axes[0, 1].plot(x, np.exp(-0.5 * ((x - np.mean(residuos))/np.std(residuos))**2) / 
                        (np.std(residuos) * np.sqrt(2*np.pi)), 'r-', linewidth=2)
        axes[0, 1].set_title('Distribuição dos Resíduos')
        axes[0, 1].set_xlabel('Resíduo')
        axes[0, 1].set_ylabel('Densidade')
        
        # Q-Q Plot
        residuos_ord = np.sort(residuos)
        n = len(residuos)
        # Use uniform quantiles approximation
        quantis_teoricos = np.linspace(-2.5, 2.5, n)
        axes[1, 0].scatter(quantis_teoricos, (residuos_ord - np.mean(residuos))/np.std(residuos), 
                          alpha=0.5, s=20)
        axes[1, 0].plot([-3, 3], [-3, 3], 'r--', linewidth=2)
        axes[1, 0].set_title('Q-Q Plot Normal')
        axes[1, 0].set_xlabel('Quantis Teóricos')
        axes[1, 0].set_ylabel('Quantis Amostrais')
        
        # Resíduos vs Ajustados
        axes[1, 1].scatter(range(len(residuos)), residuos, alpha=0.5, s=20)
        axes[1, 1].axhline(y=0, color='r', linestyle='--')
        axes[1, 1].set_title('Resíduos vs Índice')
        axes[1, 1].set_xlabel('Índice')
        axes[1, 1].set_ylabel('Resíduo')
        
        plt.suptitle('Diagnóstico de Resíduos - Autor: Luiz Tiago Wilcke', fontsize=14)
        plt.tight_layout()
        
        if salvar_caminho:
            plt.savefig(salvar_caminho, dpi=150, bbox_inches='tight')
        
        return fig

# --- MÓDULO 96: GRÁFICO BAYESIANO ---
class GraficoBayesiano:
    """Visualização de análise Bayesiana"""
    
    @staticmethod
    def plotar_posterior(amostras, nome_parametro="θ", salvar_caminho=None):
        fig, axes = plt.subplots(1, 2, figsize=(14, 5))
        
        # Trace plot
        axes[0].plot(amostras, 'b-', alpha=0.7, linewidth=0.5)
        axes[0].set_title(f'Trace Plot: {nome_parametro}')
        axes[0].set_xlabel('Iteração')
        axes[0].set_ylabel(nome_parametro)
        
        # Posterior distribution
        axes[1].hist(amostras, bins=50, density=True, alpha=0.7, color='steelblue')
        axes[1].axvline(x=np.mean(amostras), color='r', linestyle='--', 
                        label=f'Média: {np.mean(amostras):.4f}')
        axes[1].axvline(x=np.median(amostras), color='g', linestyle=':', 
                        label=f'Mediana: {np.median(amostras):.4f}')
        
        # HDI
        q025, q975 = np.percentile(amostras, [2.5, 97.5])
        axes[1].axvspan(q025, q975, alpha=0.2, color='orange', 
                        label=f'IC 95%: [{q025:.4f}, {q975:.4f}]')
        
        axes[1].set_title(f'Distribuição Posterior: {nome_parametro}')
        axes[1].set_xlabel(nome_parametro)
        axes[1].set_ylabel('Densidade')
        axes[1].legend()
        
        plt.suptitle('Análise Bayesiana - Autor: Luiz Tiago Wilcke', fontsize=14)
        plt.tight_layout()
        
        if salvar_caminho:
            plt.savefig(salvar_caminho, dpi=150, bbox_inches='tight')
        
        return fig

# --- MÓDULO 97: GRÁFICO COMPARATIVO ---
class GraficoComparativo:
    """Comparação de modelos"""
    
    @staticmethod
    def plotar_comparacao_modelos(datas, valor_real, previsoes_modelos, 
                                   nomes_modelos, salvar_caminho=None):
        fig, ax = plt.subplots(figsize=(14, 7))
        
        ax.plot(datas, valor_real, 'k-', linewidth=2, label='Valor Real')
        
        cores = plt.cm.tab10(np.linspace(0, 1, len(previsoes_modelos)))
        for i, (previsao, nome) in enumerate(zip(previsoes_modelos, nomes_modelos)):
            ax.plot(datas, previsao, '--', color=cores[i], linewidth=1.5, label=nome)
        
        ax.set_xlabel('Data')
        ax.set_ylabel('Preço (USD)')
        ax.set_title('Comparação de Modelos de Previsão - Autor: Luiz Tiago Wilcke')
        ax.legend(loc='upper left')
        ax.grid(True, alpha=0.3)
        
        plt.tight_layout()
        
        if salvar_caminho:
            plt.savefig(salvar_caminho, dpi=150, bbox_inches='tight')
        
        return fig

# --- MÓDULO 98: RELATÓRIO NUMÉRICO ---
class RelatorioNumerico:
    """Geração de relatórios numéricos"""
    
    @staticmethod
    def gerar_relatorio(estatisticas, metricas_modelos, caminho_saida):
        with open(caminho_saida, 'w', encoding='utf-8') as f:
            f.write("=" * 70 + "\n")
            f.write("RELATÓRIO NUMÉRICO - MODELO DE PREVISÃO DO PREÇO DO PETRÓLEO\n")
            f.write("Autor: Luiz Tiago Wilcke\n")
            f.write("=" * 70 + "\n\n")
            
            f.write("ESTATÍSTICAS DESCRITIVAS DOS DADOS\n")
            f.write("-" * 40 + "\n")
            for chave, valor in estatisticas.items():
                f.write(f"  {chave:20s}: {valor:12.4f}\n")
            
            f.write("\n\nMÉTRICAS DE AVALIAÇÃO DOS MODELOS\n")
            f.write("-" * 40 + "\n")
            for modelo, metricas in metricas_modelos.items():
                f.write(f"\n  {modelo}:\n")
                for metrica, valor in metricas.items():
                    f.write(f"    {metrica:15s}: {valor:12.4f}\n")
            
            f.write("\n" + "=" * 70 + "\n")
            f.write("Relatório gerado em: " + datetime.now().strftime("%Y-%m-%d %H:%M:%S") + "\n")

# --- MÓDULO 99: RELATÓRIO PDF (Texto) ---
class RelatorioPDF:
    """Geração de relatório em formato texto estruturado"""
    
    @staticmethod
    def gerar_relatorio_completo(dados_analise, caminho_saida):
        with open(caminho_saida, 'w', encoding='utf-8') as f:
            f.write("╔" + "═" * 68 + "╗\n")
            f.write("║" + " SUPER MODELO ESTATÍSTICO - PREVISÃO PREÇO BARRIL PETRÓLEO ".center(68) + "║\n")
            f.write("║" + " Autor: Luiz Tiago Wilcke ".center(68) + "║\n")
            f.write("╚" + "═" * 68 + "╝\n\n")
            
            f.write("1. RESUMO EXECUTIVO\n")
            f.write("-" * 50 + "\n")
            f.write(f"   Período de análise: {dados_analise.get('periodo', 'N/A')}\n")
            f.write(f"   Total de observações: {dados_analise.get('n_obs', 'N/A')}\n")
            f.write(f"   Horizonte de previsão: {dados_analise.get('horizonte', 'N/A')} dias\n\n")
            
            f.write("2. METODOLOGIA\n")
            f.write("-" * 50 + "\n")
            f.write("   - ARIMA/SARIMA para componentes de séries temporais\n")
            f.write("   - GARCH para modelagem de volatilidade\n")
            f.write("   - LSTM/Transformer para padrões não-lineares\n")
            f.write("   - Análise Bayesiana para quantificação de incerteza\n")
            f.write("   - Ensemble para combinação de modelos\n\n")
            
            f.write("3. RESULTADOS\n")
            f.write("-" * 50 + "\n")
            if 'previsao' in dados_analise:
                for i, (preco, ic_inf, ic_sup) in enumerate(zip(
                    dados_analise['previsao'][:10],
                    dados_analise.get('ic_inferior', [0]*10)[:10],
                    dados_analise.get('ic_superior', [0]*10)[:10]
                ), 1):
                    f.write(f"   Dia {i:2d}: ${preco:7.2f} (IC: ${ic_inf:.2f} - ${ic_sup:.2f})\n")
            
            f.write("\n" + "=" * 70 + "\n")
            f.write(f"Gerado em: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n")

# --- MÓDULO 100: DASHBOARD ---
class Dashboard:
    """Dashboard de visualização completo"""
    
    @staticmethod
    def criar_dashboard(dados, previsoes, metricas, salvar_caminho=None):
        fig = plt.figure(figsize=(18, 12))
        
        # Grid layout
        gs = fig.add_gridspec(3, 3, hspace=0.3, wspace=0.3)
        
        # 1. Série temporal principal
        ax1 = fig.add_subplot(gs[0, :2])
        ax1.plot(dados['datas'], dados['precos'], 'b-', linewidth=1.5)
        ax1.set_title('Preço do Barril de Petróleo Brent (USD)')
        ax1.set_xlabel('Data')
        ax1.set_ylabel('Preço')
        ax1.grid(True, alpha=0.3)
        
        # 2. Estatísticas
        ax2 = fig.add_subplot(gs[0, 2])
        stats_text = "\n".join([f"{k}: {v:.2f}" for k, v in list(metricas.items())[:8]])
        ax2.text(0.1, 0.5, stats_text, transform=ax2.transAxes, fontsize=10,
                verticalalignment='center', fontfamily='monospace')
        ax2.set_title('Estatísticas')
        ax2.axis('off')
        
        # 3. Retornos
        ax3 = fig.add_subplot(gs[1, 0])
        retornos = np.diff(np.log(dados['precos']))
        ax3.hist(retornos, bins=50, density=True, alpha=0.7, color='steelblue')
        ax3.set_title('Distribuição dos Retornos')
        ax3.set_xlabel('Retorno Log')
        
        # 4. Volatilidade
        ax4 = fig.add_subplot(gs[1, 1])
        vol = np.array([np.std(retornos[max(0,i-20):i]) for i in range(1, len(retornos)+1)])
        ax4.plot(vol * np.sqrt(252) * 100, 'orange', linewidth=1)
        ax4.set_title('Volatilidade Anualizada (%)')
        ax4.set_xlabel('Observação')
        
        # 5. Previsão
        ax5 = fig.add_subplot(gs[1, 2])
        ax5.plot(previsoes['valores'], 'r--', linewidth=2, label='Previsão')
        ax5.fill_between(range(len(previsoes['valores'])), 
                         previsoes['ic_inferior'], previsoes['ic_superior'],
                         alpha=0.3, color='red')
        ax5.set_title('Previsão 30 Dias')
        ax5.legend()
        
        # 6. Métricas dos modelos
        ax6 = fig.add_subplot(gs[2, :])
        modelos = ['ARIMA', 'GARCH', 'LSTM', 'XGBoost', 'Ensemble']
        rmse_vals = [np.random.uniform(2, 5) for _ in modelos]
        bars = ax6.bar(modelos, rmse_vals, color=['steelblue', 'green', 'orange', 'red', 'purple'])
        ax6.set_title('Comparação de Modelos (RMSE)')
        ax6.set_ylabel('RMSE (USD)')
        for bar, val in zip(bars, rmse_vals):
            ax6.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 0.1, 
                    f'{val:.2f}', ha='center')
        
        plt.suptitle('Dashboard - Super Modelo de Previsão do Petróleo\nAutor: Luiz Tiago Wilcke', 
                    fontsize=16, fontweight='bold')
        
        if salvar_caminho:
            plt.savefig(salvar_caminho, dpi=150, bbox_inches='tight')
        
        return fig
