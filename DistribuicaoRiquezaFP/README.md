# 📊 Distribuição de Riqueza - Equações de Fokker-Planck

**Software de Simulação de Distribuição de Riqueza**  
*Autor: Luiz Tiago Wilcke*

## 🎯 Descrição

Este é um software completo e profissional para modelar e visualizar a distribuição de riqueza em uma população usando a **Equação de Fokker-Planck** (Kolmogorov Forward). O projeto combina uma biblioteca de alto desempenho em C com uma interface gráfica moderna em Python.

## ✨ Características

### Biblioteca C (ltFP)
- ✅ Implementação da equação de Fokker-Planck
- ✅ Método numérico de Crank-Nicolson para estabilidade
- ✅ Cálculo do coeficiente de Gini
- ✅ Curva de Lorenz
- ✅ Estatísticas completas (média, mediana, percentis, entropia)
- ✅ Variáveis em **português**

### Interface Python
- ✅ Interface gráfica moderna com tkinter
- ✅ 4 painéis de visualização com matplotlib
- ✅ Controles interativos para todos os parâmetros
- ✅ Atualização em tempo real
- ✅ Estatísticas visuais

## 🔬 Teoria Matemática

### Equação de Fokker-Planck

A distribuição de riqueza P(x,t) evolui segundo:

```
∂P/∂t = -∂(μ(x)P)/∂x + (1/2)∂²(σ²(x)P)/∂x²
```

Onde:
- **μ(x)** = coeficiente de drift (tendência)
- **σ²(x)** = coeficiente de difusão (volatilidade)
- **P(x,t)** = densidade de probabilidade da riqueza

### Coeficiente de Gini

Mede a desigualdade na distribuição:
- **Gini = 0**: igualdade perfeita
- **Gini = 1**: desigualdade máxima

### Curva de Lorenz

Representa graficamente a distribuição cumulativa de riqueza versus população.

## 📁 Estrutura do Projeto

```
DistribuicaoRiquezaFP/
├── ltFP/                    # Biblioteca C
│   ├── ltFP.h              # Header
│   ├── ltFP.c              # Implementação
│   ├── Makefile            # Build system
│   └── libltFP.so          # Biblioteca compilada
├── ltfp_wrapper.py         # Wrapper Python (ctypes)
├── interface_grafica.py    # Interface gráfica
├── app.py                  # Script principal
└── README.md               # Este arquivo
```

## 🛠️ Requisitos

### Sistema
- Linux (testado em Ubuntu/Debian)
- GCC (compilador C)
- Python 3.x

### Python
```bash
pip install numpy matplotlib tkinter
```

> **Nota**: tkinter geralmente vem com Python, mas em alguns sistemas precisa ser instalado separadamente:
> ```bash
> sudo apt-get install python3-tk
> ```

## 📦 Instalação

### 1. Compilar Biblioteca C

```bash
cd ltFP
make
```

Isso criará `libltFP.so` (biblioteca compartilhada).

### 2. Verificar Compilação

```bash
ls -lh libltFP.so
```

## 🚀 Como Usar

### Executar o Aplicativo

```bash
python3 app.py
```

Ou diretamente:

```bash
python3 interface_grafica.py
```

### Controles da Interface

| Parâmetro | Descrição | Faixa Típica |
|-----------|-----------|--------------|
| **Drift (μ)** | Taxa de crescimento/decaimento da riqueza | -2.0 a 2.0 |
| **Difusão (σ²/2)** | Volatilidade/incerteza | 0.01 a 2.0 |
| **Riqueza Mínima** | Valor mínimo de riqueza | 0.0 |
| **Riqueza Máxima** | Valor máximo de riqueza | 100.0 |
| **Tempo Final** | Tempo de evolução da simulação | 1.0 a 50.0 |
| **Resolução Grade** | Número de pontos na discretização | 100 a 1000 |
| **Passo Temporal** | Δt para integração numérica | 0.001 a 0.1 |

### Botões

- **▶️ Executar Simulação**: Executa a simulação com parâmetros atuais
- **🔄 Resetar Valores**: Volta aos valores padrão

## 📊 Painéis de Visualização

### 1. Distribuição de Riqueza
Mostra a densidade de probabilidade P(x) e as linhas de média e mediana.

### 2. Curva de Lorenz
Visualiza a desigualdade com o coeficiente de Gini calculado.

### 3. Distribuição Acumulada (CDF)
Mostra a probabilidade acumulada P(X ≤ x).

### 4. Estatísticas
Painel com todas as métricas calculadas:
- Média, mediana
- Desvio padrão, entropia
- Coeficiente de Gini
- Percentis 90 e 99

## 🔧 API Python

### Uso Programático

```python
from ltfp_wrapper import SimuladorFokkerPlanck

# Criar simulador
sim = SimuladorFokkerPlanck()

# Configurar parâmetros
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
resultado = sim.simular()

# Acessar resultados
print(f"Média: {resultado['media']:.2f}")
print(f"Gini: {resultado['gini']:.4f}")

# Calcular curva de Lorenz
lorenz_x, lorenz_y = sim.calcular_curva_lorenz()

# Imprimir estatísticas
sim.imprimir_estatisticas()
```

## 🌍 Análise com Dados Reais

### Módulo de Dados Reais

O projeto inclui um módulo completo para trabalhar com dados reais de distribuição de riqueza:

```python
from dados_reais import carregar_dados_brasil, imprimir_estatisticas

# Carregar dados do Brasil (2022)
dados = carregar_dados_brasil(2022)
imprimir_estatisticas(dados)
```

### Fontes de Dados

- **Brasil**: Dados sintéticos baseados em estatísticas do IBGE e World Inequality Database
  - Gini: ~0.60 (refletindo desigualdade real)
  - Fonte: PNAD Contínua, Síntese de Indicadores Sociais, WID.world
- **Extensível**: Estrutura preparada para integração com APIs públicas

### Ajuste de Parâmetros (Fitting)

O sistema pode ajustar automaticamente os parâmetros drift e difusão para se adequar aos dados reais:

```python
from ltfp_wrapper import SimuladorFokkerPlanck
from dados_reais import carregar_dados_brasil

# Carregar dados reais
dados = carregar_dados_brasil(2022)

# Criar simulador
sim = SimuladorFokkerPlanck()

# Ajustar parâmetros automaticamente (grid search)
resultado_ajuste = sim.ajustar_a_dados(dados, resolucao_grid=15)

print(f"Drift ótimo: {resultado_ajuste['drift']:.4f}")
print(f"Difusão ótima: {resultado_ajuste['difusao']:.4f}")
print(f"R²: {resultado_ajuste['r2']:.6f}")
print(f"MSE: {resultado_ajuste['mse']:.6f}")
```

### Comparação com Dados Empíricos

```python
# Simular com parâmetros específicos
sim.configurar_parametros(drift=0.5, difusao=0.3)
sim.simular()

# Comparar com dados reais
metricas = sim.comparar_com_dados(dados)

print(f"MSE: {metricas['mse']:.6f}")
print(f"R²: {metricas['r2']:.6f}")
print(f"Diferença Gini: {metricas['diff_gini']:.4f}")
```

### Teste Completo de Fitting

Execute o script de teste completo:

```bash
python3 teste_fitting.py
```

Este script:
1. Carrega dados reais do Brasil
2. Ajusta parâmetros automaticamente
3. Gera visualizações comparativas (modelo vs dados)
4. Executa validação com dados sintéticos
5. Salva figuras em formato PNG

### Métricas de Qualidade

- **MSE (Mean Squared Error)**: Erro quadrático médio entre modelo e dados
- **R² (Coeficiente de Determinação)**: Qualidade do ajuste (0-1, quanto maior melhor)
- **Diferença de Gini**: Comparação direta da desigualdade

### Estrutura de Arquivos Atualizada

```
DistribuicaoRiquezaFP/
├── ltFP/                        # Biblioteca C
│   ├── ltFP.h                   # Header + funções de fitting
│   ├── ltFP.c                   # Implementação + otimização
│   ├── Makefile                 
│   └── libltFP.so               
├── ltfp_wrapper.py              # Wrapper Python + métodos de fitting
├── dados_reais.py               # ✨ NOVO: Módulo de dados reais
├── teste_fitting.py             # ✨ NOVO: Teste de fitting
├── interface_grafica.py         
├── app.py                       
├── .cache_dados/                # Cache de dados processados
└── README.md                    
```

## 📈 Exemplos de Uso

### Exemplo 1: Sociedade Igualitária
```
Drift = 0.5
Difusão = 0.1
→ Gini baixo (~0.2-0.3)
```

### Exemplo 2: Sociedade Desigual
```
Drift = 1.0
Difusão = 0.5
→ Gini alto (~0.6-0.8)
```

### Exemplo 3: Volatilidade Alta
```
Drift = 0.0
Difusão = 1.0
→ Distribuição ampla
```

## 🧪 Detalhes Técnicos

### Método Numérico

Implementação do **método de Crank-Nicolson** (implícito):
- Estabilidade incondicional
- Precisão de 2ª ordem no espaço e tempo
- Sistema tridiagonal resolvido com algoritmo de Thomas

### Condições de Contorno

Condições de **fluxo zero** nas fronteiras:
```
∂P/∂x = 0  em  x = x_min e x = x_max
```

### Performance

- **500 pontos**: ~0.1s
- **1000 pontos**: ~0.3s
- **Tempo final 50.0**: ~1-2s

## 🐛 Solução de Problemas

### Erro: "biblioteca não encontrada"
```bash
cd ltFP
make clean
make
```

### Erro: "M_PI undeclared"
Já corrigido no código com `#define M_PI`.

### Interface não abre
Verifique se tkinter está instalado:
```bash
python3 -m tkinter
```

## 📚 Referências

1. Risken, H. (1996). *The Fokker-Planck Equation*. Springer.
2. Gardiner, C. (2009). *Stochastic Methods*. Springer.
3. Bouchaud, J.P., Mézard, M. (2000). "Wealth condensation in a simple model of economy". *Physica A*.

## 📝 Licença

Desenvolvido por **Luiz Tiago Wilcke** - 2025

---

**Explore a dinâmica da distribuição de riqueza! 💰📊**
