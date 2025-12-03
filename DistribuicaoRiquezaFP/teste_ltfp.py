"""
Teste da biblioteca ltFP
Demonstração sem interface gráfica

Autor: Luiz Tiago Wilcke
"""

import matplotlib
matplotlib.use('Agg')  # Backend sem GUI
import matplotlib.pyplot as plt
from ltfp_wrapper import SimuladorFokkerPlanck
import numpy as np

def main():
    print("=" * 70)
    print("  SIMULADOR DE DISTRIBUIÇÃO DE RIQUEZA - FOKKER-PLANCK")
    print("  Autor: Luiz Tiago Wilcke")
    print("=" * 70)
    print()
    
    # Criar simulador
    print("Criando simulador...")
    sim = SimuladorFokkerPlanck()
    
    # Configurar parâmetros
    print("Configurando parâmetros...")
    sim.configurar_parametros(
        drift=0.5,
        difusao=0.3,
        riqueza_min=0.0,
        riqueza_max=100.0,
        num_pontos=500,
        tempo_final=10.0,
        passo_tempo=0.01
    )
    
    # Executar simulação
    print("Executando simulação de Fokker-Planck...")
    resultado = sim.simular()
    
    # Imprimir estatísticas
    sim.imprimir_estatisticas()
    
    # Criar gráficos
    print("\nGerando gráficos...")
    
    fig, ((ax1, ax2), (ax3, ax4)) = plt.subplots(2, 2, figsize=(14, 10))
    fig.suptitle('Distribuição de Riqueza - Fokker-Planck', fontsize=16, fontweight='bold')
    
    riqueza = resultado['riqueza']
    dist = resultado['distribuicao']
    
    # Gráfico 1: Distribuição
    ax1.plot(riqueza, dist, 'b-', linewidth=2, label='P(x)')
    ax1.fill_between(riqueza, dist, alpha=0.3)
    ax1.axvline(resultado['media'], color='r', linestyle='--', 
                label=f"Média = {resultado['media']:.2f}")
    ax1.axvline(resultado['mediana'], color='g', linestyle='--',
                label=f"Mediana = {resultado['mediana']:.2f}")
    ax1.set_title('Distribuição de Riqueza', fontsize=12, fontweight='bold')
    ax1.set_xlabel('Riqueza (x)')
    ax1.set_ylabel('Densidade P(x)')
    ax1.legend()
    ax1.grid(True, alpha=0.3)
    
    # Gráfico 2: Curva de Lorenz
    lorenz_x, lorenz_y = sim.calcular_curva_lorenz()
    ax2.plot([0, 1], [0, 1], 'k--', label='Igualdade Perfeita', alpha=0.5)
    ax2.plot(lorenz_x, lorenz_y, 'r-', linewidth=2, label='Curva de Lorenz')
    ax2.fill_between(lorenz_x, lorenz_x, lorenz_y, alpha=0.3, color='red')
    ax2.set_title(f'Curva de Lorenz (Gini = {resultado["gini"]:.4f})', 
                  fontsize=12, fontweight='bold')
    ax2.set_xlabel('Fração Acumulada da População')
    ax2.set_ylabel('Fração Acumulada da Riqueza')
    ax2.legend()
    ax2.grid(True, alpha=0.3)
    
    # Gráfico 3: CDF
    cdf = np.cumsum(dist) / np.sum(dist)
    ax3.plot(riqueza, cdf, 'g-', linewidth=2)
    ax3.fill_between(riqueza, cdf, alpha=0.3, color='green')
    ax3.set_title('Distribuição Acumulada (CDF)', fontsize=12, fontweight='bold')
    ax3.set_xlabel('Riqueza (x)')
    ax3.set_ylabel('P(X ≤ x)')
    ax3.grid(True, alpha=0.3)
    
    # Gráfico 4: Histograma de riqueza
    ax4.bar(riqueza[::10], dist[::10], width=2.0, alpha=0.7, color='purple')
    ax4.set_title('Histograma da Distribuição', fontsize=12, fontweight='bold')
    ax4.set_xlabel('Riqueza (x)')
    ax4.set_ylabel('Densidade')
    ax4.grid(True, alpha=0.3, axis='y')
    
    plt.tight_layout()
    
    # Salvar figura
    output_file = 'distribuicao_riqueza.png'
    plt.savefig(output_file, dpi=300, bbox_inches='tight')
    print(f"\n✅ Gráficos salvos em: {output_file}")
    
    # Informações adicionais
    print("\n" + "=" * 70)
    print("RESUMO DA SIMULAÇÃO")
    print("=" * 70)
    print(f"Média:           {resultado['media']:.4f}")
    print(f"Mediana:         {resultado['mediana']:.4f}")
    print(f"Desvio Padrão:   {resultado['desvio_padrao']:.4f}")
    print(f"Coef. Gini:      {resultado['gini']:.4f}")
    print(f"Entropia:        {resultado['entropia']:.4f}")
    print(f"90º Percentil:   {resultado['percentil_90']:.4f}")
    print(f"99º Percentil:   {resultado['percentil_99']:.4f}")
    print("=" * 70)
    print()
    print("✅ Simulação concluída com sucesso!")
    print()

if __name__ == "__main__":
    main()
