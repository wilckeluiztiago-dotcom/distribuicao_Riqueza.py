"""
Interface Gráfica para Simulação de Distribuição de Riqueza
Equações de Fokker-Planck

Autor: Luiz Tiago Wilcke
"""

import tkinter as tk
from tkinter import ttk, messagebox
import matplotlib.pyplot as plt
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from matplotlib.figure import Figure
import numpy as np
from ltfp_wrapper import SimuladorFokkerPlanck
from dados_reais import carregar_dados_brasil, imprimir_estatisticas


class InterfaceDistribuicaoRiqueza:
    """Interface gráfica moderna para simulação de distribuição de riqueza"""
    
    def __init__(self, root):
        self.root = root
        self.root.title("Distribuição de Riqueza - Equações de Fokker-Planck")
        self.root.geometry("1400x900")
        self.root.configure(bg='#f0f0f0')
        
        # Simulador
        self.simulador = SimuladorFokkerPlanck()
        self.resultado = None
        self.dados_reais = None
        self.resultado_fitting = None
        
        # Configurar interface
        self._criar_widgets()
        
        # Executar simulação inicial
        self.executar_simulacao()
    
    def _criar_widgets(self):
        """Cria todos os widgets da interface"""
        # Título
        titulo = tk.Label(
            self.root,
            text="📊 Simulador de Distribuição de Riqueza - Fokker-Planck",
            font=('Arial', 20, 'bold'),
            bg='#2c3e50',
            fg='white',
            pady=15
        )
        titulo.pack(fill=tk.X)
        
        # Notebook (Abas)
        self.notebook = ttk.Notebook(self.root)
        self.notebook.pack(fill=tk.BOTH, expand=True, padx=10, pady=10)
        
        # Aba 1: Simulação
        self.aba_simulacao = tk.Frame(self.notebook, bg='#f0f0f0')
        self.notebook.add(self.aba_simulacao, text="  Simulação Teórica  ")
        self._criar_aba_simulacao(self.aba_simulacao)
        
        # Aba 2: Dados Reais
        self.aba_dados = tk.Frame(self.notebook, bg='#f0f0f0')
        self.notebook.add(self.aba_dados, text="  Análise com Dados Reais  ")
        self._criar_aba_dados_reais(self.aba_dados)
        
    def _criar_aba_simulacao(self, parent):
        """Cria conteúdo da aba de simulação"""
        # Frame esquerdo (controles)
        frame_controles = tk.LabelFrame(
            parent,
            text="⚙️ Parâmetros da Simulação",
            font=('Arial', 12, 'bold'),
            bg='white',
            padx=15,
            pady=15
        )
        frame_controles.pack(side=tk.LEFT, fill=tk.Y, padx=(0, 10), pady=10)
        
        # Criação dos controles
        self._criar_controles_simulacao(frame_controles)
        
        # Frame direito (gráficos)
        frame_graficos = tk.Frame(parent, bg='#f0f0f0')
        frame_graficos.pack(side=tk.RIGHT, fill=tk.BOTH, expand=True, pady=10)
        
        # Criar área de gráficos
        self._criar_area_graficos_simulacao(frame_graficos)
        
        # Frame de estatísticas
        frame_stats = tk.LabelFrame(
            frame_graficos,
            text="📈 Estatísticas da Distribuição",
            font=('Arial', 11, 'bold'),
            bg='white',
            padx=10,
            pady=10
        )
        frame_stats.pack(fill=tk.X, pady=(10, 0))
        
        self.label_stats = tk.Label(
            frame_stats,
            text="",
            font=('Courier', 10),
            bg='white',
            justify=tk.LEFT
        )
        self.label_stats.pack()

    def _criar_aba_dados_reais(self, parent):
        """Cria conteúdo da aba de dados reais"""
        # Frame esquerdo (controles)
        frame_controles = tk.LabelFrame(
            parent,
            text="⚙️ Controles de Dados Reais",
            font=('Arial', 12, 'bold'),
            bg='white',
            padx=15,
            pady=15
        )
        frame_controles.pack(side=tk.LEFT, fill=tk.Y, padx=(0, 10), pady=10)
        
        # Controles
        tk.Label(frame_controles, text="Fonte de Dados:", font=('Arial', 10, 'bold'), bg='white').pack(anchor='w', pady=5)
        
        self.combo_dados = ttk.Combobox(frame_controles, values=["Brasil (2022)", "Sintético (Validação)"])
        self.combo_dados.current(0)
        self.combo_dados.pack(fill=tk.X, pady=5)
        
        btn_carregar = tk.Button(
            frame_controles,
            text="📥 Carregar Dados",
            command=self.carregar_dados_reais,
            font=('Arial', 10),
            bg='#3498db',
            fg='white',
            padx=10, pady=5
        )
        btn_carregar.pack(fill=tk.X, pady=10)
        
        tk.Label(frame_controles, text="Fitting (Ajuste):", font=('Arial', 10, 'bold'), bg='white').pack(anchor='w', pady=(20, 5))
        
        tk.Label(frame_controles, text="Resolução Grid:", bg='white').pack(anchor='w')
        self.var_grid_res = tk.IntVar(value=15)
        tk.Scale(frame_controles, from_=5, to=30, orient=tk.HORIZONTAL, variable=self.var_grid_res, bg='white').pack(fill=tk.X)
        
        btn_ajustar = tk.Button(
            frame_controles,
            text="⚡ Ajustar Parâmetros",
            command=self.ajustar_parametros_dados,
            font=('Arial', 10, 'bold'),
            bg='#e67e22',
            fg='white',
            padx=10, pady=10
        )
        btn_ajustar.pack(fill=tk.X, pady=10)
        
        # Resultados do Fitting
        self.frame_resultados_fit = tk.LabelFrame(frame_controles, text="Resultados do Ajuste", bg='white', padx=5, pady=5)
        self.frame_resultados_fit.pack(fill=tk.X, pady=20)
        
        self.lbl_fit_drift = tk.Label(self.frame_resultados_fit, text="Drift: -", bg='white', anchor='w')
        self.lbl_fit_drift.pack(fill=tk.X)
        self.lbl_fit_difusao = tk.Label(self.frame_resultados_fit, text="Difusão: -", bg='white', anchor='w')
        self.lbl_fit_difusao.pack(fill=tk.X)
        self.lbl_fit_r2 = tk.Label(self.frame_resultados_fit, text="R²: -", bg='white', anchor='w')
        self.lbl_fit_r2.pack(fill=tk.X)
        self.lbl_fit_mse = tk.Label(self.frame_resultados_fit, text="MSE: -", bg='white', anchor='w')
        self.lbl_fit_mse.pack(fill=tk.X)
        
        # Área de gráficos
        frame_graficos_dados = tk.Frame(parent, bg='#f0f0f0')
        frame_graficos_dados.pack(side=tk.RIGHT, fill=tk.BOTH, expand=True, pady=10)
        
        self.fig_dados = Figure(figsize=(12, 8), facecolor='white')
        
        # Subplots dados reais
        self.ax_dados1 = self.fig_dados.add_subplot(2, 2, 1)
        self.ax_dados2 = self.fig_dados.add_subplot(2, 2, 2)
        self.ax_dados3 = self.fig_dados.add_subplot(2, 2, 3)
        self.ax_dados4 = self.fig_dados.add_subplot(2, 2, 4)
        
        self.fig_dados.tight_layout(pad=3.0)
        
        self.canvas_dados = FigureCanvasTkAgg(self.fig_dados, frame_graficos_dados)
        self.canvas_dados.draw()
        self.canvas_dados.get_tk_widget().pack(fill=tk.BOTH, expand=True)

    def _criar_controles_simulacao(self, parent):
        """Cria controles de parâmetros da simulação"""
        row = 0
        
        # Drift (μ)
        tk.Label(parent, text="Drift (μ):", font=('Arial', 10, 'bold'), bg='white').grid(
            row=row, column=0, sticky='w', pady=5
        )
        self.var_drift = tk.DoubleVar(value=0.5)
        self.scale_drift = tk.Scale(
            parent, from_=-2.0, to=2.0, resolution=0.1,
            orient=tk.HORIZONTAL, variable=self.var_drift,
            length=250, bg='white'
        )
        self.scale_drift.grid(row=row, column=1, pady=5)
        row += 1
        
        # Difusão (σ²/2)
        tk.Label(parent, text="Difusão (σ²/2):", font=('Arial', 10, 'bold'), bg='white').grid(
            row=row, column=0, sticky='w', pady=5
        )
        self.var_difusao = tk.DoubleVar(value=0.2)
        self.scale_difusao = tk.Scale(
            parent, from_=0.01, to=2.0, resolution=0.01,
            orient=tk.HORIZONTAL, variable=self.var_difusao,
            length=250, bg='white'
        )
        self.scale_difusao.grid(row=row, column=1, pady=5)
        row += 1
        
        # Riqueza Mínima
        tk.Label(parent, text="Riqueza Mínima:", font=('Arial', 10, 'bold'), bg='white').grid(
            row=row, column=0, sticky='w', pady=5
        )
        self.var_riq_min = tk.DoubleVar(value=0.0)
        self.entry_riq_min = tk.Entry(parent, textvariable=self.var_riq_min, width=10)
        self.entry_riq_min.grid(row=row, column=1, sticky='w', pady=5)
        row += 1
        
        # Riqueza Máxima
        tk.Label(parent, text="Riqueza Máxima:", font=('Arial', 10, 'bold'), bg='white').grid(
            row=row, column=0, sticky='w', pady=5
        )
        self.var_riq_max = tk.DoubleVar(value=100.0)
        self.entry_riq_max = tk.Entry(parent, textvariable=self.var_riq_max, width=10)
        self.entry_riq_max.grid(row=row, column=1, sticky='w', pady=5)
        row += 1
        
        # Tempo Final
        tk.Label(parent, text="Tempo Final:", font=('Arial', 10, 'bold'), bg='white').grid(
            row=row, column=0, sticky='w', pady=5
        )
        self.var_tempo = tk.DoubleVar(value=10.0)
        self.scale_tempo = tk.Scale(
            parent, from_=1.0, to=50.0, resolution=1.0,
            orient=tk.HORIZONTAL, variable=self.var_tempo,
            length=250, bg='white'
        )
        self.scale_tempo.grid(row=row, column=1, pady=5)
        row += 1
        
        # Número de Pontos
        tk.Label(parent, text="Resolução Grade:", font=('Arial', 10, 'bold'), bg='white').grid(
            row=row, column=0, sticky='w', pady=5
        )
        self.var_n_pontos = tk.IntVar(value=500)
        self.scale_n_pontos = tk.Scale(
            parent, from_=100, to=1000, resolution=50,
            orient=tk.HORIZONTAL, variable=self.var_n_pontos,
            length=250, bg='white'
        )
        self.scale_n_pontos.grid(row=row, column=1, pady=5)
        row += 1
        
        # Passo de Tempo
        tk.Label(parent, text="Passo Temporal (Δt):", font=('Arial', 10, 'bold'), bg='white').grid(
            row=row, column=0, sticky='w', pady=5
        )
        self.var_dt = tk.DoubleVar(value=0.01)
        self.entry_dt = tk.Entry(parent, textvariable=self.var_dt, width=10)
        self.entry_dt.grid(row=row, column=1, sticky='w', pady=5)
        row += 1
        
        # Botões
        tk.Label(parent, text="", bg='white').grid(row=row, column=0, pady=10)
        row += 1
        
        btn_simular = tk.Button(
            parent,
            text="▶️ Executar Simulação",
            command=self.executar_simulacao,
            font=('Arial', 12, 'bold'),
            bg='#27ae60',
            fg='white',
            padx=20,
            pady=10,
            cursor='hand2'
        )
        btn_simular.grid(row=row, column=0, columnspan=2, pady=5)
        row += 1
        
        btn_resetar = tk.Button(
            parent,
            text="🔄 Resetar Valores",
            command=self.resetar_valores,
            font=('Arial', 10),
            bg='#e74c3c',
            fg='white',
            padx=20,
            pady=8,
            cursor='hand2'
        )
        btn_resetar.grid(row=row, column=0, columnspan=2, pady=5)
        row += 1
        
        # Informações teóricas
        tk.Label(parent, text="", bg='white').grid(row=row, column=0, pady=15)
        row += 1
        
        info_frame = tk.LabelFrame(
            parent,
            text="ℹ️ Informações",
            font=('Arial', 10, 'bold'),
            bg='white',
            padx=10,
            pady=10
        )
        info_frame.grid(row=row, column=0, columnspan=2, sticky='ew', pady=5)
        
        info_text = """
Equação de Fokker-Planck:
∂P/∂t = -∂(μP)/∂x + (1/2)∂²(σ²P)/∂x²

μ: Coeficiente de drift
σ²: Coeficiente de difusão

Gini: mede desigualdade
0 = igualdade perfeita
1 = desigualdade máxima
        """
        
        tk.Label(
            info_frame,
            text=info_text,
            font=('Courier', 8),
            bg='white',
            justify=tk.LEFT
        ).pack()
    
    def _criar_area_graficos_simulacao(self, parent):
        """Cria área para gráficos da simulação"""
        # Criar figura matplotlib
        self.fig = Figure(figsize=(12, 8), facecolor='white')
        
        # Subplot 1: Distribuição de Riqueza
        self.ax1 = self.fig.add_subplot(2, 2, 1)
        self.ax1.set_title('Distribuição de Riqueza', fontsize=12, fontweight='bold')
        self.ax1.set_xlabel('Riqueza (x)', fontsize=10)
        self.ax1.set_ylabel('Densidade P(x)', fontsize=10)
        self.ax1.grid(True, alpha=0.3)
        
        # Subplot 2: Curva de Lorenz
        self.ax2 = self.fig.add_subplot(2, 2, 2)
        self.ax2.set_title('Curva de Lorenz', fontsize=12, fontweight='bold')
        self.ax2.set_xlabel('Fração Acumulada da População', fontsize=10)
        self.ax2.set_ylabel('Fração Acumulada da Riqueza', fontsize=10)
        self.ax2.grid(True, alpha=0.3)
        
        # Subplot 3: Função de Distribuição Acumulada
        self.ax3 = self.fig.add_subplot(2, 2, 3)
        self.ax3.set_title('Distribuição Acumulada (CDF)', fontsize=12, fontweight='bold')
        self.ax3.set_xlabel('Riqueza (x)', fontsize=10)
        self.ax3.set_ylabel('P(X ≤ x)', fontsize=10)
        self.ax3.grid(True, alpha=0.3)
        
        # Subplot 4: Estatísticas
        self.ax4 = self.fig.add_subplot(2, 2, 4)
        self.ax4.set_title('Concentração de Riqueza', fontsize=12, fontweight='bold')
        self.ax4.axis('off')
        
        self.fig.tight_layout(pad=3.0)
        
        # Canvas
        self.canvas = FigureCanvasTkAgg(self.fig, parent)
        self.canvas.draw()
        self.canvas.get_tk_widget().pack(fill=tk.BOTH, expand=True)
    
    def executar_simulacao(self):
        """Executa simulação e atualiza gráficos"""
        try:
            # Configurar parâmetros
            self.simulador.configurar_parametros(
                drift=self.var_drift.get(),
                difusao=self.var_difusao.get(),
                riqueza_min=self.var_riq_min.get(),
                riqueza_max=self.var_riq_max.get(),
                num_pontos=self.var_n_pontos.get(),
                tempo_final=self.var_tempo.get(),
                passo_tempo=self.var_dt.get()
            )
            
            # Executar simulação
            self.resultado = self.simulador.simular()
            
            # Atualizar gráficos
            self._atualizar_graficos()
            
            # Atualizar estatísticas
            self._atualizar_estatisticas()
            
        except Exception as e:
            messagebox.showerror("Erro", f"Erro na simulação:\n{str(e)}")
    
    def _atualizar_graficos(self):
        """Atualiza todos os gráficos da simulação"""
        if not self.resultado:
            return
        
        riqueza = self.resultado['riqueza']
        dist = self.resultado['distribuicao']
        
        # Limpar gráficos
        self.ax1.clear()
        self.ax2.clear()
        self.ax3.clear()
        self.ax4.clear()
        
        # Gráfico 1: Distribuição
        self.ax1.plot(riqueza, dist, 'b-', linewidth=2, label='P(x)')
        self.ax1.fill_between(riqueza, dist, alpha=0.3)
        self.ax1.axvline(self.resultado['media'], color='r', linestyle='--', 
                        label=f"Média = {self.resultado['media']:.2f}")
        self.ax1.axvline(self.resultado['mediana'], color='g', linestyle='--',
                        label=f"Mediana = {self.resultado['mediana']:.2f}")
        self.ax1.set_title('Distribuição de Riqueza', fontsize=12, fontweight='bold')
        self.ax1.set_xlabel('Riqueza (x)', fontsize=10)
        self.ax1.set_ylabel('Densidade P(x)', fontsize=10)
        self.ax1.legend()
        self.ax1.grid(True, alpha=0.3)
        
        # Gráfico 2: Curva de Lorenz
        lorenz_x, lorenz_y = self.simulador.calcular_curva_lorenz()
        self.ax2.plot([0, 1], [0, 1], 'k--', label='Igualdade Perfeita', alpha=0.5)
        self.ax2.plot(lorenz_x, lorenz_y, 'r-', linewidth=2, label='Curva de Lorenz')
        self.ax2.fill_between(lorenz_x, lorenz_x, lorenz_y, alpha=0.3, color='red')
        self.ax2.set_title(f'Curva de Lorenz (Gini = {self.resultado["gini"]:.4f})', 
                          fontsize=12, fontweight='bold')
        self.ax2.set_xlabel('Fração Acumulada da População', fontsize=10)
        self.ax2.set_ylabel('Fração Acumulada da Riqueza', fontsize=10)
        self.ax2.legend()
        self.ax2.grid(True, alpha=0.3)
        
        # Gráfico 3: CDF
        cdf = np.cumsum(dist) / np.sum(dist)
        self.ax3.plot(riqueza, cdf, 'g-', linewidth=2)
        self.ax3.fill_between(riqueza, cdf, alpha=0.3, color='green')
        self.ax3.set_title('Distribuição Acumulada (CDF)', fontsize=12, fontweight='bold')
        self.ax3.set_xlabel('Riqueza (x)', fontsize=10)
        self.ax3.set_ylabel('P(X ≤ x)', fontsize=10)
        self.ax3.grid(True, alpha=0.3)
        
        # Gráfico 4: Estatísticas visuais
        self.ax4.axis('off')
        stats_text = f"""
ESTATÍSTICAS DA DISTRIBUIÇÃO

Centralidade:
  • Média:    {self.resultado['media']:.2f}
  • Mediana:  {self.resultado['mediana']:.2f}

Dispersão:
  • Desvio Padrão: {self.resultado['desvio_padrao']:.2f}
  • Entropia:      {self.resultado['entropia']:.2f}

Desigualdade:
  • Coef. Gini:    {self.resultado['gini']:.4f}
  • 90º Percentil: {self.resultado['percentil_90']:.2f}
  • 99º Percentil: {self.resultado['percentil_99']:.2f}
        """
        
        self.ax4.text(0.1, 0.5, stats_text, fontsize=11, family='monospace',
                     verticalalignment='center')
        
        # Redimensionar
        self.fig.tight_layout(pad=3.0)
        self.canvas.draw()
    
    def _atualizar_estatisticas(self):
        """Atualiza painel de estatísticas"""
        if not self.resultado:
            return
        
        texto = f"""
Média: {self.resultado['media']:.4f}  |  Mediana: {self.resultado['mediana']:.4f}  |  
Desvio Padrão: {self.resultado['desvio_padrao']:.4f}  |  Gini: {self.resultado['gini']:.4f}
        """.strip()
        
        self.label_stats.config(text=texto)
    
    def resetar_valores(self):
        """Reseta valores para padrão"""
        self.var_drift.set(0.5)
        self.var_difusao.set(0.2)
        self.var_riq_min.set(0.0)
        self.var_riq_max.set(100.0)
        self.var_tempo.set(10.0)
        self.var_n_pontos.set(500)
        self.var_dt.set(0.01)
        self.executar_simulacao()

    def carregar_dados_reais(self):
        """Carrega dados reais selecionados"""
        try:
            selecao = self.combo_dados.get()
            
            if "Brasil" in selecao:
                self.dados_reais = carregar_dados_brasil(2022)
            else:
                # Dados sintéticos para validação
                from dados_reais import GeradorDadosReais
                self.dados_reais = GeradorDadosReais.gerar_dados_sinteticos(0.3, 0.25)
            
            messagebox.showinfo("Sucesso", f"Dados de {self.dados_reais.pais} carregados!\nGini: {self.dados_reais.gini:.4f}")
            self._atualizar_graficos_dados()
            
        except Exception as e:
            messagebox.showerror("Erro", f"Erro ao carregar dados:\n{str(e)}")

    def ajustar_parametros_dados(self):
        """Realiza fitting dos parâmetros"""
        if not self.dados_reais:
            messagebox.showwarning("Aviso", "Carregue dados reais primeiro!")
            return
            
        try:
            resolucao = self.var_grid_res.get()
            
            # Mostrar loading (simplificado)
            self.root.config(cursor="wait")
            self.root.update()
            
            self.resultado_fitting = self.simulador.ajustar_a_dados(self.dados_reais, resolucao_grid=resolucao)
            
            # Atualizar labels
            self.lbl_fit_drift.config(text=f"Drift: {self.resultado_fitting['drift']:.4f}")
            self.lbl_fit_difusao.config(text=f"Difusão: {self.resultado_fitting['difusao']:.4f}")
            self.lbl_fit_r2.config(text=f"R²: {self.resultado_fitting['r2']:.6f}")
            self.lbl_fit_mse.config(text=f"MSE: {self.resultado_fitting['mse']:.6f}")
            
            self.root.config(cursor="")
            
            # Atualizar gráficos
            self._atualizar_graficos_dados()
            
            messagebox.showinfo("Fitting Concluído", 
                              f"Parâmetros Otimizados:\nDrift: {self.resultado_fitting['drift']:.4f}\nDifusão: {self.resultado_fitting['difusao']:.4f}")
            
        except Exception as e:
            self.root.config(cursor="")
            messagebox.showerror("Erro", f"Erro no fitting:\n{str(e)}")

    def _atualizar_graficos_dados(self):
        """Atualiza gráficos da aba de dados reais"""
        if not self.dados_reais:
            return
            
        # Limpar
        self.ax_dados1.clear()
        self.ax_dados2.clear()
        self.ax_dados3.clear()
        self.ax_dados4.clear()
        
        # 1. Distribuição (Dados vs Modelo)
        self.ax_dados1.plot(self.dados_reais.riqueza, self.dados_reais.frequencia, 'r--', label='Dados Reais', linewidth=2)
        self.ax_dados1.fill_between(self.dados_reais.riqueza, self.dados_reais.frequencia, alpha=0.2, color='red')
        
        if self.resultado_fitting:
            # Simular com parâmetros ajustados para pegar o resultado
            # Nota: ajustar_a_dados já deixa o simulador com o resultado final
            res_sim = self.simulador.resultado.contents
            N = res_sim.num_pontos
            riqueza_sim = np.array([res_sim.riqueza[i] for i in range(N)])
            dist_sim = np.array([res_sim.distribuicao[i] for i in range(N)])
            
            self.ax_dados1.plot(riqueza_sim, dist_sim, 'b-', label='Modelo Ajustado', linewidth=2)
            self.ax_dados1.fill_between(riqueza_sim, dist_sim, alpha=0.2, color='blue')
            
        self.ax_dados1.set_title('Distribuição: Modelo vs Dados')
        self.ax_dados1.legend()
        self.ax_dados1.grid(True, alpha=0.3)
        
        # 2. Curva de Lorenz
        # Dados reais
        freq_norm = self.dados_reais.frequencia / np.sum(self.dados_reais.frequencia)
        indices = np.argsort(self.dados_reais.riqueza)
        pop_acum = np.cumsum(freq_norm[indices])
        riq_acum = np.cumsum(self.dados_reais.riqueza[indices] * freq_norm[indices])
        riq_acum = riq_acum / riq_acum[-1]
        
        self.ax_dados2.plot(pop_acum, riq_acum, 'r--', label=f'Dados (Gini={self.dados_reais.gini:.3f})')
        self.ax_dados2.plot([0, 1], [0, 1], 'k--', alpha=0.3)
        
        if self.resultado_fitting:
            lorenz_x, lorenz_y = self.simulador.calcular_curva_lorenz()
            gini_modelo = self.resultado_fitting['gini_modelo']
            self.ax_dados2.plot(lorenz_x, lorenz_y, 'b-', label=f'Modelo (Gini={gini_modelo:.3f})')
            
        self.ax_dados2.set_title('Curva de Lorenz')
        self.ax_dados2.legend()
        self.ax_dados2.grid(True, alpha=0.3)
        
        # 3. Resíduos (se houver fitting)
        if self.resultado_fitting:
            # Interpolar modelo para grade de dados
            res_sim = self.simulador.resultado.contents
            N = res_sim.num_pontos
            riqueza_sim = np.array([res_sim.riqueza[i] for i in range(N)])
            dist_sim = np.array([res_sim.distribuicao[i] for i in range(N)])
            
            dist_interp = np.interp(self.dados_reais.riqueza, riqueza_sim, dist_sim)
            residuos = self.dados_reais.frequencia - dist_interp
            
            self.ax_dados3.bar(range(len(residuos)), residuos, color='purple', alpha=0.5)
            self.ax_dados3.axhline(0, color='k', linewidth=0.5)
            self.ax_dados3.set_title(f'Resíduos (MSE={self.resultado_fitting["mse"]:.6f})')
        else:
            self.ax_dados3.text(0.5, 0.5, "Realize o fitting para ver resíduos", ha='center')
            self.ax_dados3.axis('off')
            
        # 4. Estatísticas Comparativas
        self.ax_dados4.axis('off')
        if self.resultado_fitting:
            texto_stats = f"""
COMPARATIVO

Drift Ótimo:   {self.resultado_fitting['drift']:.4f}
Difusão Ótima: {self.resultado_fitting['difusao']:.4f}

Gini Dados:    {self.dados_reais.gini:.4f}
Gini Modelo:   {self.resultado_fitting['gini_modelo']:.4f}
Diferença:     {self.resultado_fitting['diff_gini']:.4f}

Qualidade Ajuste:
R²:  {self.resultado_fitting['r2']:.4f}
MSE: {self.resultado_fitting['mse']:.6f}
            """
            self.ax_dados4.text(0.1, 0.5, texto_stats, family='monospace', fontsize=10)
        else:
            self.ax_dados4.text(0.5, 0.5, "Aguardando ajuste...", ha='center')
            
        self.fig_dados.tight_layout(pad=3.0)
        self.canvas_dados.draw()


def main():
    """Função principal"""
    root = tk.Tk()
    app = InterfaceDistribuicaoRiqueza(root)
    root.mainloop()


if __name__ == "__main__":
    main()
