"""
teste_fitting.py - Teste de Fitting com Dados Reais
Autor: Luiz Tiago Wilcke

Script para testar o ajuste de parâmetros Fokker-Planck a dados reais
"""

import numpy as np
import matplotlib.pyplot as plt
from ltfp_wrapper import SimuladorFokkerPlanck
from dados_reais import carregar_dados_brasil, imprimir_estatisticas


def teste_fitting_basico():
    """Teste básico de fitting com dados do Brasil"""
    print("="*70)
    print(" TESTE DE FITTING: Fokker-Planck vs Dados Reais do Brasil")
    print("="*70)
    
    # Carregar dados reais do Brasil
    print("\n[1/4] Carregando dados do Brasil...")
    dados_brasil = carregar_dados_brasil(2022)
    imprimir_estatisticas(dados_brasil)
    
    # Criar simulador
    print("[2/4] Inicializando simulador Fokker-Planck...")
    sim = SimuladorFokkerPlanck()
    
    # Ajustar parâmetros aos dados
    print("[3/4] Ajustando parâmetros ao modelo (isso pode levar alguns segundos)...")
    resultado_ajuste = sim.ajustar_a_dados(dados_brasil, resolucao_grid=15)
    
    print("\n" + "="*70)
    print(" RESULTADOS DO AJUSTE")
    print("="*70)
    print(f"✓ Convergiu: {resultado_ajuste['convergiu']}")
    print(f"\nParâmetros Otimizados:")
    print(f"  • Drift (μ):     {resultado_ajuste['drift']:.4f}")
    print(f"  • Difusão (σ²):  {resultado_ajuste['difusao']:.4f}")
    print(f"\nMétricas de Ajuste:")
    print(f"  • MSE:           {resultado_ajuste['mse']:.6f}")
    print(f"  • R²:            {resultado_ajuste['r2']:.6f}")
    print(f"\nComparação de Gini:")
    print(f"  • Dados Reais:   {resultado_ajuste['gini_dados']:.4f}")
    print(f"  • Modelo FP:     {resultado_ajuste['gini_modelo']:.4f}")
    print(f"  • Diferença:     {resultado_ajuste['diff_gini']:.4f}")
    print("="*70)
    
    # Visualização
    print("\n[4/4] Gerando visualização comparativa...")
    visualizar_comparacao(sim, dados_brasil, resultado_ajuste)
    
    return resultado_ajuste


def visualizar_comparacao(sim, dados_reais, resultado_ajuste):
    """Gera gráficos comparativos entre modelo e dados"""
    # Simular com parâmetros ajustados
    resultado_sim = sim.simular()
    
    fig, axes = plt.subplots(2, 2, figsize=(15, 10))
    fig.suptitle(f'Comparação: Fokker-Planck vs Dados Reais ({dados_reais.pais} {dados_reais.ano})',
                 fontsize=16, fontweight='bold')
    
    # Gráfico 1: Sobreposição de distribuições
    ax1 = axes[0, 0]
    ax1.plot(resultado_sim['riqueza'], resultado_sim['distribuicao'], 
             'b-', linewidth=2, label='Modelo Fokker-Planck', alpha=0.8)
    ax1.plot(dados_reais.riqueza, dados_reais.frequencia,
             'r--', linewidth=2, label='Dados Reais', alpha=0.8)
    ax1.fill_between(resultado_sim['riqueza'], resultado_sim['distribuicao'], alpha=0.2)
    ax1.set_xlabel('Riqueza', fontsize=11)
    ax1.set_ylabel('Densidade de Probabilidade', fontsize=11)
    ax1.set_title('Distribuição de Riqueza: Modelo vs Dados', fontsize=12, fontweight='bold')
    ax1.legend()
    ax1.grid(True, alpha=0.3)
    
    # Gráfico 2: Resíduos (diferenças)
    ax2 = axes[0, 1]
    # Interpolar modelo para grade dos dados
    riqueza_modelo = resultado_sim['riqueza']
    dist_modelo = resultado_sim['distribuicao']
    dist_modelo_interp = np.interp(dados_reais.riqueza, riqueza_modelo, dist_modelo)
    
    residuos = dados_reais.frequencia - dist_modelo_interp
    ax2.bar(range(len(residuos)), residuos, alpha=0.7, color='purple')
    ax2.axhline(y=0, color='k', linestyle='-', linewidth=0.5)
    ax2.set_xlabel('Índice do ponto', fontsize=11)
    ax2.set_ylabel('Resíduo (Dados - Modelo)', fontsize=11)
    ax2.set_title(f'Resíduos (MSE = {resultado_ajuste["mse"]:.6f})', 
                  fontsize=12, fontweight='bold')
    ax2.grid(True, alpha=0.3)
    
    # Gráfico 3: Curvas de Lorenz comparadas
    ax3 = axes[1, 0]
    lorenz_x_modelo, lorenz_y_modelo = sim.calcular_curva_lorenz()
    
    # Calcular Lorenz dos dados reais
    freq_norm = dados_reais.frequencia / np.sum(dados_reais.frequencia)
    indices = np.argsort(dados_reais.riqueza)
    pop_acum = np.cumsum(freq_norm[indices])
    riq_acum = np.cumsum(dados_reais.riqueza[indices] * freq_norm[indices])
    riq_acum = riq_acum / riq_acum[-1]
    
    ax3.plot([0, 1], [0, 1], 'k--', label='Igualdade Perfeita', alpha=0.5)
    ax3.plot(lorenz_x_modelo, lorenz_y_modelo, 'b-', linewidth=2, 
             label=f'Modelo (Gini={resultado_ajuste["gini_modelo"]:.4f})', alpha=0.8)
    ax3.plot(pop_acum, riq_acum, 'r--', linewidth=2,
             label=f'Dados (Gini={resultado_ajuste["gini_dados"]:.4f})', alpha=0.8)
    ax3.fill_between(lorenz_x_modelo, lorenz_x_modelo, lorenz_y_modelo, alpha=0.2, color='blue')
    ax3.set_xlabel('Fração Acumulada da População', fontsize=11)
    ax3.set_ylabel('Fração Acumulada da Riqueza', fontsize=11)
    ax3.set_title('Curvas de Lorenz: Modelo vs Dados', fontsize=12, fontweight='bold')
    ax3.legend()
    ax3.grid(True, alpha=0.3)
    
    # Gráfico 4: Resumo de métricas
    ax4 = axes[1, 1]
    ax4.axis('off')
    
    metricas_text = f"""
PARÂMETROS OTIMIZADOS:
  Drift (μ):        {resultado_ajuste['drift']:.4f}
  Difusão (σ²):     {resultado_ajuste['difusao']:.4f}

QUALIDADE DO AJUSTE:
  MSE:              {resultado_ajuste['mse']:.6f}
  R²:               {resultado_ajuste['r2']:.6f}
  Convergiu:        {'Sim' if resultado_ajuste['convergiu'] else 'Não'}

ESTATÍSTICAS COMPARADAS:
                    Modelo      Dados       Diff
  Gini:            {resultado_sim['gini']:.4f}     {dados_reais.gini:.4f}     {abs(resultado_sim['gini']-dados_reais.gini):.4f}
  Média:           {resultado_sim['media']:.2f}    {dados_reais.media:.2f}    {abs(resultado_sim['media']-dados_reais.media):.2f}
  Mediana:         {resultado_sim['mediana']:.2f}    {dados_reais.mediana:.2f}    {abs(resultado_sim['mediana']-dados_reais.mediana):.2f}
  P90:             {resultado_sim['percentil_90']:.2f}    {dados_reais.percentil_90:.2f}    {abs(resultado_sim['percentil_90']-dados_reais.percentil_90):.2f}
    """
    
    ax4.text(0.1, 0.5, metricas_text, fontsize=10, family='monospace',
             verticalalignment='center',
             bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.3))
    
    plt.tight_layout()
    
    # Salvar figura
    filename = f"comparacao_fitting_{dados_reais.pais.lower()}_{dados_reais.ano}.png"
    plt.savefig(filename, dpi=150, bbox_inches='tight')
    print(f"✓ Figura salva em: {filename}")
    
    plt.show()


def teste_fitting_sintetico():
    """Teste com dados sintéticos (validação)"""
    print("\n" + "="*70)
    print(" TESTE DE VALIDAÇÃO: Dados Sintéticos com Parâmetros Conhecidos")
    print("="*70)
    
    from dados_reais import GeradorDadosReais
    
    # Parâmetros verdadeiros
    drift_real = 0.3
    difusao_real = 0.25
    
    print(f"\n[1/3] Gerando dados sintéticos com drift={drift_real}, difusão={difusao_real}")
    dados_sint = GeradorDadosReais.gerar_dados_sinteticos(drift_real, difusao_real, num_pontos=500)
    
    # Ajustar modelo
    print("[2/3] Ajustando modelo aos dados sintéticos...")
    sim = SimuladorFokkerPlanck()
    resultado = sim.ajustar_a_dados(dados_sint, resolucao_grid=12)
    
    print("\n[3/3] Resultados da validação:")
    print(f"  Drift verdadeiro:     {drift_real:.4f}")
    print(f"  Drift recuperado:     {resultado['drift']:.4f}")
    print(f"  Erro drift:           {abs(resultado['drift'] - drift_real):.4f}")
    print(f"\n  Difusão verdadeira:   {difusao_real:.4f}")
    print(f"  Difusão recuperada:   {resultado['difusao']:.4f}")
    print(f"  Erro difusão:         {abs(resultado['difusao'] - difusao_real):.4f}")
    print(f"\n  R²:                   {resultado['r2']:.6f}")
    
    if abs(resultado['drift'] - drift_real) < 0.2 and abs(resultado['difusao'] - difusao_real) < 0.1:
        print("\n✅ VALIDAÇÃO PASSOU: Parâmetros recuperados com sucesso!")
    else:
        print("\n⚠️  AVISO: Diferença significativa nos parâmetros recuperados")
    
    print("="*70)


if __name__ == "__main__":
    # Executar teste principal
    resultado = teste_fitting_basico()
    
    # Executar teste de validação
    teste_fitting_sintetico()
    
    print("\n✨ Testes concluídos com sucesso!\n")
