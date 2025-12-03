"""
ltfp_wrapper.py - Wrapper Python para biblioteca ltFP
Autor: Luiz Tiago Wilcke

Interface Python para a biblioteca C de Fokker-Planck
"""

import ctypes
import os
import numpy as np
from typing import Tuple, Dict

# Caminho para a biblioteca compartilhada
CAMINHO_LIB = os.path.join(os.path.dirname(__file__), 'ltFP', 'libltFP.so')

# Carregar biblioteca
try:
    libltFP = ctypes.CDLL(CAMINHO_LIB)
except OSError as e:
    print(f"Erro ao carregar biblioteca: {e}")
    print(f"Tentando compilar biblioteca...")
    os.system(f"cd {os.path.dirname(__file__)}/ltFP && make")
    libltFP = ctypes.CDLL(CAMINHO_LIB)


class ParametrosFP(ctypes.Structure):
    """Estrutura de parâmetros Fokker-Planck"""
    _fields_ = [
        ("drift", ctypes.c_double),
        ("difusao", ctypes.c_double),
        ("riqueza_minima", ctypes.c_double),
        ("riqueza_maxima", ctypes.c_double),
        ("num_pontos", ctypes.c_int),
        ("tempo_final", ctypes.c_double),
        ("passo_tempo", ctypes.c_double),
    ]


class ResultadoSimulacao(ctypes.Structure):
    """Estrutura de resultado da simulação"""
    _fields_ = [
        ("riqueza", ctypes.POINTER(ctypes.c_double)),
        ("distribuicao", ctypes.POINTER(ctypes.c_double)),
        ("num_pontos", ctypes.c_int),
        ("media", ctypes.c_double),
        ("mediana", ctypes.c_double),
        ("variancia", ctypes.c_double),
        ("desvio_padrao", ctypes.c_double),
        ("gini", ctypes.c_double),
        ("entropia", ctypes.c_double),
        ("percentil_90", ctypes.c_double),
        ("percentil_99", ctypes.c_double),
        ("razao_palma", ctypes.c_double),
    ]


# Definir protótipos de funções
libltFP.criar_parametros_padrao.restype = ctypes.POINTER(ParametrosFP)
libltFP.criar_parametros_padrao.argtypes = []

libltFP.criar_resultado.restype = ctypes.POINTER(ResultadoSimulacao)
libltFP.criar_resultado.argtypes = [ctypes.c_int]

libltFP.resolver_fokker_planck.restype = ctypes.c_int
libltFP.resolver_fokker_planck.argtypes = [
    ctypes.POINTER(ParametrosFP),
    ctypes.POINTER(ResultadoSimulacao)
]

libltFP.calcular_lorenz.restype = None
libltFP.calcular_lorenz.argtypes = [
    ctypes.POINTER(ctypes.c_double),
    ctypes.POINTER(ctypes.c_double),
    ctypes.c_int,
    ctypes.POINTER(ctypes.c_double),
    ctypes.POINTER(ctypes.c_double)
]

libltFP.liberar_parametros.restype = None
libltFP.liberar_parametros.argtypes = [ctypes.POINTER(ParametrosFP)]

libltFP.liberar_resultado.restype = None
libltFP.liberar_resultado.argtypes = [ctypes.POINTER(ResultadoSimulacao)]

libltFP.imprimir_estatisticas.restype = None
libltFP.imprimir_estatisticas.argtypes = [ctypes.POINTER(ResultadoSimulacao)]


# Estruturas para dados empíricos
class DadosEmpiricos(ctypes.Structure):
    """Estrutura de dados empíricos"""
    _fields_ = [
        ("riqueza_obs", ctypes.POINTER(ctypes.c_double)),
        ("frequencia_obs", ctypes.POINTER(ctypes.c_double)),
        ("num_pontos_obs", ctypes.c_int),
    ]


class ResultadoOtimizacao(ctypes.Structure):
    """Estrutura de resultado de otimização"""
    _fields_ = [
        ("drift_otimo", ctypes.c_double),
        ("difusao_otima", ctypes.c_double),
        ("mse_final", ctypes.c_double),
        ("r2_final", ctypes.c_double),
        ("convergiu", ctypes.c_int),
    ]


# Protótipos para funções de fitting
libltFP.criar_dados_empiricos.restype = ctypes.POINTER(DadosEmpiricos)
libltFP.criar_dados_empiricos.argtypes = [ctypes.c_int]

libltFP.liberar_dados_empiricos.restype = None
libltFP.liberar_dados_empiricos.argtypes = [ctypes.POINTER(DadosEmpiricos)]

libltFP.calcular_mse.restype = ctypes.c_double
libltFP.calcular_mse.argtypes = [
    ctypes.POINTER(ResultadoSimulacao),
    ctypes.POINTER(DadosEmpiricos)
]

libltFP.calcular_r2.restype = ctypes.c_double
libltFP.calcular_r2.argtypes = [
    ctypes.POINTER(ResultadoSimulacao),
    ctypes.POINTER(DadosEmpiricos)
]

libltFP.ajustar_parametros.restype = ResultadoOtimizacao
libltFP.ajustar_parametros.argtypes = [
    ctypes.POINTER(DadosEmpiricos),
    ctypes.POINTER(ParametrosFP),
    ctypes.c_int
]



class SimuladorFokkerPlanck:
    """Classe Python para simular distribuição de riqueza"""
    
    def __init__(self):
        self.params = None
        self.resultado = None
        
    def configurar_parametros(self, drift: float = 0.5, difusao: float = 0.2,
                            riqueza_min: float = 0.0, riqueza_max: float = 100.0,
                            num_pontos: int = 500, tempo_final: float = 10.0,
                            passo_tempo: float = 0.01):
        """Configura parâmetros da simulação"""
        if self.params:
            libltFP.liberar_parametros(self.params)
        
        self.params = libltFP.criar_parametros_padrao()
        self.params.contents.drift = drift
        self.params.contents.difusao = difusao
        self.params.contents.riqueza_minima = riqueza_min
        self.params.contents.riqueza_maxima = riqueza_max
        self.params.contents.num_pontos = num_pontos
        self.params.contents.tempo_final = tempo_final
        self.params.contents.passo_tempo = passo_tempo
        
    def simular(self) -> Dict:
        """Executa simulação e retorna resultados"""
        if not self.params:
            self.configurar_parametros()
        
        # Criar estrutura de resultado
        if self.resultado:
            libltFP.liberar_resultado(self.resultado)
        
        self.resultado = libltFP.criar_resultado(self.params.contents.num_pontos)
        
        # Resolver equação
        status = libltFP.resolver_fokker_planck(self.params, self.resultado)
        
        if status != 0:
            raise RuntimeError("Erro ao resolver equação de Fokker-Planck")
        
        # Converter para arrays numpy
        N = self.resultado.contents.num_pontos
        riqueza = np.array([self.resultado.contents.riqueza[i] for i in range(N)])
        distribuicao = np.array([self.resultado.contents.distribuicao[i] for i in range(N)])
        
        # Retornar dicionário com resultados
        return {
            'riqueza': riqueza,
            'distribuicao': distribuicao,
            'media': self.resultado.contents.media,
            'mediana': self.resultado.contents.mediana,
            'variancia': self.resultado.contents.variancia,
            'desvio_padrao': self.resultado.contents.desvio_padrao,
            'gini': self.resultado.contents.gini,
            'entropia': self.resultado.contents.entropia,
            'percentil_90': self.resultado.contents.percentil_90,
            'percentil_99': self.resultado.contents.percentil_99,
            'razao_palma': self.resultado.contents.razao_palma,
        }
    
    def calcular_curva_lorenz(self) -> Tuple[np.ndarray, np.ndarray]:
        """Calcula curva de Lorenz para desigualdade"""
        if not self.resultado:
            raise RuntimeError("Execute simular() primeiro")
        
        N = self.resultado.contents.num_pontos
        lorenz_x = (ctypes.c_double * N)()
        lorenz_y = (ctypes.c_double * N)()
        
        libltFP.calcular_lorenz(
            self.resultado.contents.riqueza,
            self.resultado.contents.distribuicao,
            N,
            lorenz_x,
            lorenz_y
        )
        
        return np.array(lorenz_x), np.array(lorenz_y)
    
    def imprimir_estatisticas(self):
        """Imprime estatísticas no console"""
        if self.resultado:
            libltFP.imprimir_estatisticas(self.resultado)
    
    def comparar_com_dados(self, dados_distribuicao) -> Dict:
        """
        Compara resultado da simulação com dados empíricos
        
        Args:
            dados_distribuicao: Objeto DadosDistribuicao do módulo dados_reais
        
        Returns:
            Dict com métricas MSE, R², e diferenças de estatísticas
        """
        if not self.resultado:
            raise RuntimeError("Execute simular() primeiro")
        
        # Criar структura de dados empíricos
        N_obs = len(dados_distribuicao.riqueza)
        dados_emp = libltFP.criar_dados_empiricos(N_obs)
        
        # Preencher dados
        for i in range(N_obs):
            dados_emp.contents.riqueza_obs[i] = dados_distribuicao.riqueza[i]
            dados_emp.contents.frequencia_obs[i] = dados_distribuicao.frequencia[i]
        
        # Calcular métricas
        mse = libltFP.calcular_mse(self.resultado, dados_emp)
        r2 = libltFP.calcular_r2(self.resultado, dados_emp)
        
        # Liberar memória
        libltFP.liberar_dados_empiricos(dados_emp)
        
        # Calcular diferenças de estatísticas
        resultado_sim = self.simular() if not hasattr(self, '_ultimo_resultado') else self._ultimo_resultado
        
        return {
            'mse': mse,
            'r2': r2,
            'diff_gini': abs(resultado_sim['gini'] - dados_distribuicao.gini),
            'diff_media': abs(resultado_sim['media'] - dados_distribuicao.media),
            'diff_mediana': abs(resultado_sim['mediana'] - dados_distribuicao.mediana),
        }
    
    def ajustar_a_dados(self, dados_distribuicao, resolucao_grid: int = 15) -> Dict:
        """
        Ajusta parâmetros drift e difusão para melhor se adequar aos dados empíricos
        
        Args:
            dados_distribuicao: Objeto DadosDistribuicao do módulo dados_reais
            resolucao_grid: Resolução do grid search (padrão: 15x15 = 225 simulações)
        
        Returns:
            Dict com parâmetros otimizados e métricas finais
        """
        if not self.params:
            self.configurar_parametros()
        
        # Criar estrutura de dados empíricos
        N_obs = len(dados_distribuicao.riqueza)
        dados_emp = libltFP.criar_dados_empiricos(N_obs)
        
        # Preencher dados
        for i in range(N_obs):
            dados_emp.contents.riqueza_obs[i] = dados_distribuicao.riqueza[i]
            dados_emp.contents.frequencia_obs[i] = dados_distribuicao.frequencia[i]
        
        # Ajustar parâmetros à faixa de riqueza dos dados
        self.params.contents.riqueza_minima = float(np.min(dados_distribuicao.riqueza))
        self.params.contents.riqueza_maxima = float(np.max(dados_distribuicao.riqueza))
        
        print(f"\n🔍 Ajustando parâmetros aos dados de {dados_distribuicao.pais} ({dados_distribuicao.ano})")
        print(f"   Gini dos dados: {dados_distribuicao.gini:.4f}")
        print(f"   Faixa de riqueza: [{self.params.contents.riqueza_minima:.2f}, {self.params.contents.riqueza_maxima:.2f}]")
        
        # Executar otimização
        resultado_otim = libltFP.ajustar_parametros(dados_emp, self.params, resolucao_grid)
        
        # Liberar dados empíricos
        libltFP.liberar_dados_empiricos(dados_emp)
        
        # Simular com parâmetros otimizados
        resultado_final = self.simular()
        
        return {
            'drift': resultado_otim.drift_otimo,
            'difusao': resultado_otim.difusao_otima,
            'mse': resultado_otim.mse_final,
            'r2': resultado_otim.r2_final,
            'convergiu': bool(resultado_otim.convergiu),
            'gini_modelo': resultado_final['gini'],
            'gini_dados': dados_distribuicao.gini,
            'diff_gini': abs(resultado_final['gini'] - dados_distribuicao.gini)
        }
    
    def __del__(self):
        """Libera memória ao destruir objeto"""
        if self.params:
            libltFP.liberar_parametros(self.params)
        if self.resultado:
            libltFP.liberar_resultado(self.resultado)


if __name__ == "__main__":
    # Teste rápido
    print("Testando biblioteca ltFP...")
    sim = SimuladorFokkerPlanck()
    sim.configurar_parametros(drift=0.5, difusao=0.3)
    
    resultado = sim.simular()
    sim.imprimir_estatisticas()
    
    print(f"Riqueza média: {resultado['media']:.4f}")
    print(f"Coef. Gini: {resultado['gini']:.4f}")
