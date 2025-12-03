"""
dados_reais.py - Módulo para Dados Reais de Distribuição de Riqueza
Autor: Luiz Tiago Wilcke

Este módulo fornece dados empíricos de distribuição de riqueza,
especialmente do Brasil, para comparação com o modelo Fokker-Planck.
"""

import numpy as np
import json
import os
from typing import Dict, Tuple, Optional
from dataclasses import dataclass, asdict


@dataclass
class DadosDistribuicao:
    """Estrutura para armazenar dados de distribuição de riqueza"""
    pais: str
    ano: int
    riqueza: np.ndarray  # Valores de riqueza
    frequencia: np.ndarray  # Frequências/densidades
    fonte: str
    
    # Estatísticas calculadas
    gini: float = 0.0
    media: float = 0.0
    mediana: float = 0.0
    percentil_90: float = 0.0
    percentil_99: float = 0.0
    
    def to_dict(self) -> Dict:
        """Converte para dicionário (para serialização JSON)"""
        return {
            'pais': self.pais,
            'ano': self.ano,
            'riqueza': self.riqueza.tolist(),
            'frequencia': self.frequencia.tolist(),
            'fonte': self.fonte,
            'gini': self.gini,
            'media': self.media,
            'mediana': self.mediana,
            'percentil_90': self.percentil_90,
            'percentil_99': self.percentil_99
        }
    
    @classmethod
    def from_dict(cls, data: Dict) -> 'DadosDistribuicao':
        """Cria instância a partir de dicionário"""
        return cls(
            pais=data['pais'],
            ano=data['ano'],
            riqueza=np.array(data['riqueza']),
            frequencia=np.array(data['frequencia']),
            fonte=data['fonte'],
            gini=data.get('gini', 0.0),
            media=data.get('media', 0.0),
            mediana=data.get('mediana', 0.0),
            percentil_90=data.get('percentil_90', 0.0),
            percentil_99=data.get('percentil_99', 0.0)
        )


class GeradorDadosReais:
    """Classe para gerar e processar dados reais de distribuição de riqueza"""
    
    @staticmethod
    def normalizar_distribuicao(frequencia: np.ndarray, dx: float) -> np.ndarray:
        """Normaliza distribuição para integrar a 1"""
        soma = np.sum(frequencia) * dx
        if soma > 1e-10:
            return frequencia / soma
        return frequencia
    
    @staticmethod
    def calcular_gini(riqueza: np.ndarray, frequencia: np.ndarray) -> float:
        """Calcula coeficiente de Gini"""
        # Normalizar frequência
        freq_norm = frequencia / np.sum(frequencia)
        
        # Ordenar por riqueza
        indices = np.argsort(riqueza)
        riqueza_ord = riqueza[indices]
        freq_ord = freq_norm[indices]
        
        # Calcular população acumulada e riqueza acumulada
        pop_acum = np.cumsum(freq_ord)
        riq_acum = np.cumsum(riqueza_ord * freq_ord)
        
        # Normalizar riqueza acumulada
        if riq_acum[-1] > 1e-10:
            riq_acum = riq_acum / riq_acum[-1]
        
        # Calcular área sob curva de Lorenz (regra do trapézio)
        area_lorenz = np.trapz(riq_acum, pop_acum)
        
        # Gini = 1 - 2*área
        gini = 1.0 - 2.0 * area_lorenz
        return max(0.0, min(1.0, gini))  # Limitar entre 0 e 1
    
    @staticmethod
    def calcular_percentil(riqueza: np.ndarray, frequencia: np.ndarray, p: float) -> float:
        """Calcula percentil p (0 <= p <= 1)"""
        # Ordenar
        indices = np.argsort(riqueza)
        riqueza_ord = riqueza[indices]
        freq_ord = frequencia[indices]
        
        # CDF
        cdf = np.cumsum(freq_ord)
        cdf = cdf / cdf[-1]
        
        # Encontrar valor correspondente ao percentil
        idx = np.searchsorted(cdf, p)
        if idx >= len(riqueza_ord):
            idx = len(riqueza_ord) - 1
        
        return riqueza_ord[idx]
    
    @staticmethod
    def calcular_estatisticas(dados: DadosDistribuicao) -> None:
        """Calcula todas as estatísticas da distribuição"""
        riqueza = dados.riqueza
        freq = dados.frequencia
        
        # Normalizar frequência
        freq_norm = freq / np.sum(freq)
        
        # Média
        dados.media = np.sum(riqueza * freq_norm)
        
        # Mediana (50º percentil)
        dados.mediana = GeradorDadosReais.calcular_percentil(riqueza, freq, 0.5)
        
        # Percentis
        dados.percentil_90 = GeradorDadosReais.calcular_percentil(riqueza, freq, 0.90)
        dados.percentil_99 = GeradorDadosReais.calcular_percentil(riqueza, freq, 0.99)
        
        # Gini
        dados.gini = GeradorDadosReais.calcular_gini(riqueza, freq)
    
    @staticmethod
    def gerar_dados_brasil_2022() -> DadosDistribuicao:
        """
        Gera dados sintéticos baseados em estatísticas reais do Brasil (2022)
        
        Estatísticas conhecidas (IBGE/WID.world):
        - Gini: ~0.54
        - Top 1% possui ~30x mais que os 50% mais pobres
        - Alta concentração no topo da distribuição
        """
        # Criar distribuição log-normal ajustada para Gini ~0.54
        num_pontos = 1000
        
        # Parâmetros ajustados para Gini alto (desigualdade brasileira)
        mu = 3.0
        sigma = 1.2  # Sigma alto → mais desigualdade
        
        # Gerar valores log-normais
        riqueza_log = np.linspace(-1, 10, num_pontos)
        riqueza = np.exp(riqueza_log)
        
        # Densidade log-normal
        freq = (1 / (riqueza * sigma * np.sqrt(2 * np.pi))) * \
               np.exp(-0.5 * ((np.log(riqueza) - mu) / sigma) ** 2)
        
        # Adicionar cauda pesada (representar super-ricos)
        # Aumentar densidade para valores muito altos
        cauda_indices = riqueza > np.percentile(riqueza, 95)
        freq[cauda_indices] *= 2.5
        
        # Normalizar
        dx = (riqueza[-1] - riqueza[0]) / (num_pontos - 1)
        freq = GeradorDadosReais.normalizar_distribuicao(freq, dx)
        
        # Criar objeto de dados
        dados = DadosDistribuicao(
            pais="Brasil",
            ano=2022,
            riqueza=riqueza,
            frequencia=freq,
            fonte="Sintético baseado em IBGE/WID.world (Gini ~0.54)"
        )
        
        # Calcular estatísticas
        GeradorDadosReais.calcular_estatisticas(dados)
        
        return dados
    
    @staticmethod
    def gerar_dados_sinteticos(drift_real: float, difusao_real: float, 
                              num_pontos: int = 500) -> DadosDistribuicao:
        """
        Gera dados sintéticos a partir de parâmetros conhecidos de Fokker-Planck
        Útil para testar o algoritmo de fitting
        """
        # Simular usando ltFP com parâmetros conhecidos
        try:
            from ltfp_wrapper import SimuladorFokkerPlanck
            
            sim = SimuladorFokkerPlanck()
            sim.configurar_parametros(
                drift=drift_real,
                difusao=difusao_real,
                riqueza_min=0.0,
                riqueza_max=100.0,
                num_pontos=num_pontos,
                tempo_final=20.0,
                passo_tempo=0.01
            )
            
            resultado = sim.simular()
            
            # Adicionar ruído gaussiano pequeno
            ruido = np.random.normal(0, 0.001, num_pontos)
            freq_com_ruido = resultado['distribuicao'] + ruido
            freq_com_ruido = np.maximum(freq_com_ruido, 0)  # Garantir não-negativo
            
            dados = DadosDistribuicao(
                pais="Sintético",
                ano=2024,
                riqueza=resultado['riqueza'],
                frequencia=freq_com_ruido,
                fonte=f"Gerado com drift={drift_real}, difusao={difusao_real}",
                gini=resultado['gini'],
                media=resultado['media'],
                mediana=resultado['mediana'],
                percentil_90=resultado['percentil_90'],
                percentil_99=resultado['percentil_99']
            )
            
            return dados
            
        except ImportError:
            raise RuntimeError("Biblioteca ltFP não disponível para gerar dados sintéticos")


class CacheDados:
    """Gerenciador de cache para dados processados"""
    
    def __init__(self, cache_dir: str = None):
        if cache_dir is None:
            cache_dir = os.path.join(
                os.path.dirname(__file__), 
                '.cache_dados'
            )
        self.cache_dir = cache_dir
        os.makedirs(cache_dir, exist_ok=True)
    
    def salvar(self, dados: DadosDistribuicao, nome_arquivo: str) -> None:
        """Salva dados em cache (formato JSON)"""
        caminho = os.path.join(self.cache_dir, f"{nome_arquivo}.json")
        
        with open(caminho, 'w', encoding='utf-8') as f:
            json.dump(dados.to_dict(), f, indent=2, ensure_ascii=False)
        
        print(f"Dados salvos em: {caminho}")
    
    def carregar(self, nome_arquivo: str) -> Optional[DadosDistribuicao]:
        """Carrega dados do cache"""
        caminho = os.path.join(self.cache_dir, f"{nome_arquivo}.json")
        
        if not os.path.exists(caminho):
            return None
        
        with open(caminho, 'r', encoding='utf-8') as f:
            dados_dict = json.load(f)
        
        return DadosDistribuicao.from_dict(dados_dict)
    
    def listar(self) -> list:
        """Lista todos os arquivos em cache"""
        arquivos = [f for f in os.listdir(self.cache_dir) if f.endswith('.json')]
        return [f.replace('.json', '') for f in arquivos]


# Funções de conveniência
def carregar_dados_brasil(ano: int = 2022) -> DadosDistribuicao:
    """Carrega dados do Brasil (ano especificado)"""
    if ano == 2022:
        return GeradorDadosReais.gerar_dados_brasil_2022()
    else:
        raise ValueError(f"Dados do Brasil não disponíveis para o ano {ano}")


def visualizar_dados(dados: DadosDistribuicao) -> None:
    """Visualiza dados de distribuição (requer matplotlib)"""
    try:
        import matplotlib.pyplot as plt
        
        fig, axes = plt.subplots(1, 2, figsize=(14, 5))
        
        # Gráfico 1: Distribuição
        axes[0].plot(dados.riqueza, dados.frequencia, 'b-', linewidth=2)
        axes[0].fill_between(dados.riqueza, dados.frequencia, alpha=0.3)
        axes[0].axvline(dados.media, color='r', linestyle='--', label=f'Média = {dados.media:.2f}')
        axes[0].axvline(dados.mediana, color='g', linestyle='--', label=f'Mediana = {dados.mediana:.2f}')
        axes[0].set_xlabel('Riqueza')
        axes[0].set_ylabel('Densidade')
        axes[0].set_title(f'Distribuição de Riqueza - {dados.pais} ({dados.ano})')
        axes[0].legend()
        axes[0].grid(True, alpha=0.3)
        
        # Gráfico 2: CDF
        freq_norm = dados.frequencia / np.sum(dados.frequencia)
        indices = np.argsort(dados.riqueza)
        cdf = np.cumsum(freq_norm[indices])
        
        axes[1].plot(dados.riqueza[indices], cdf, 'g-', linewidth=2)
        axes[1].fill_between(dados.riqueza[indices], cdf, alpha=0.3, color='green')
        axes[1].set_xlabel('Riqueza')
        axes[1].set_ylabel('P(X ≤ x)')
        axes[1].set_title('Distribuição Acumulada (CDF)')
        axes[1].grid(True, alpha=0.3)
        
        plt.tight_layout()
        plt.show()
        
    except ImportError:
        print("matplotlib não disponível para visualização")


def imprimir_estatisticas(dados: DadosDistribuicao) -> None:
    """Imprime estatísticas dos dados"""
    print(f"\n{'='*60}")
    print(f"DADOS: {dados.pais} ({dados.ano})")
    print(f"Fonte: {dados.fonte}")
    print(f"{'='*60}")
    print(f"Média:          {dados.media:.4f}")
    print(f"Mediana:        {dados.mediana:.4f}")
    print(f"Gini:           {dados.gini:.4f}")
    print(f"90º Percentil:  {dados.percentil_90:.4f}")
    print(f"99º Percentil:  {dados.percentil_99:.4f}")
    print(f"{'='*60}\n")


# Teste do módulo
if __name__ == "__main__":
    print("Testando módulo de dados reais...\n")
    
    # Gerar dados do Brasil
    print("1. Gerando dados do Brasil (2022)...")
    dados_brasil = carregar_dados_brasil(2022)
    imprimir_estatisticas(dados_brasil)
    
    # Salvar em cache
    print("2. Salvando em cache...")
    cache = CacheDados()
    cache.salvar(dados_brasil, "brasil_2022")
    
    # Carregar de cache
    print("3. Carregando de cache...")
    dados_carregados = cache.carregar("brasil_2022")
    if dados_carregados:
        print(f"✓ Dados carregados com sucesso: Gini = {dados_carregados.gini:.4f}")
    
    # Listar cache
    print(f"\n4. Arquivos em cache: {cache.listar()}")
    
    # Visualizar (se matplotlib disponível)
    print("\n5. Tentando visualizar dados...")
    visualizar_dados(dados_brasil)
