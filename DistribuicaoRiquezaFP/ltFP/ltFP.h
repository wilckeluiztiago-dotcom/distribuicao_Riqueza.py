/**
 * ltFP - Biblioteca de Equações de Fokker-Planck para Distribuição de Riqueza
 * Autor: Luiz Tiago Wilcke
 * 
 * Esta biblioteca implementa a equação de Fokker-Planck (Kolmogorov Forward)
 * para modelar a distribuição de riqueza em uma população.
 */

#ifndef LTFP_H
#define LTFP_H

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

/**
 * Estrutura para parâmetros da equação de Fokker-Planck
 */
typedef struct {
    double drift;           // Coeficiente de drift (μ)
    double difusao;         // Coeficiente de difusão (σ²/2)
    double riqueza_minima;  // Riqueza mínima
    double riqueza_maxima;  // Riqueza máxima
    int num_pontos;         // Número de pontos da grade
    double tempo_final;     // Tempo final de simulação
    double passo_tempo;     // Passo de tempo (Δt)
} ParametrosFP;

/**
 * Estrutura para resultados da simulação
 */
typedef struct {
    double* riqueza;           // Grade de riqueza
    double* distribuicao;      // Distribuição de probabilidade
    int num_pontos;            // Número de pontos
    
    // Estatísticas
    double media;              // Riqueza média
    double mediana;            // Riqueza mediana
    double variancia;          // Variância
    double desvio_padrao;      // Desvio padrão
    double gini;               // Coeficiente de Gini
    double entropia;           // Entropia de Shannon
    double percentil_90;       // 90º percentil
    double percentil_99;       // 99º percentil
    double razao_palma;        // Razão de Palma (top 10% / bottom 40%)
} ResultadoSimulacao;

/**
 * Inicializa parâmetros com valores padrão
 */
ParametrosFP* criar_parametros_padrao(void);

/**
 * Cria resultado de simulação vazio
 */
ResultadoSimulacao* criar_resultado(int num_pontos);

/**
 * Libera memória dos parâmetros
 */
void liberar_parametros(ParametrosFP* params);

/**
 * Libera memória do resultado
 */
void liberar_resultado(ResultadoSimulacao* resultado);

/**
 * Resolve a equação de Fokker-Planck usando diferenças finitas
 * Usa o método de Crank-Nicolson para estabilidade
 */
int resolver_fokker_planck(const ParametrosFP* params, ResultadoSimulacao* resultado);

/**
 * Calcula o coeficiente de Gini
 */
double calcular_gini(const double* riqueza, const double* distribuicao, int num_pontos);

/**
 * Calcula a curva de Lorenz
 */
void calcular_lorenz(const double* riqueza, const double* distribuicao, 
                     int num_pontos, double* lorenz_x, double* lorenz_y);

/**
 * Calcula estatísticas da distribuição
 */
void calcular_estatisticas(ResultadoSimulacao* resultado);

/**
 * Calcula a entropia de Shannon
 */
double calcular_entropia(const double* distribuicao, int num_pontos, double dx);

/**
 * Calcula percentil
 */
double calcular_percentil(const double* riqueza, const double* distribuicao, 
                          int num_pontos, double percentil);

/**
 * Normaliza a distribuição
 */
void normalizar_distribuicao(double* distribuicao, int num_pontos, double dx);

/**
 * Imprime estatísticas no console
 */
void imprimir_estatisticas(const ResultadoSimulacao* resultado);

/**
 * Estrutura para dados empíricos de distribuição
 */
typedef struct {
    double* riqueza_obs;      // Valores observados de riqueza
    double* frequencia_obs;   // Frequências/densidades observadas
    int num_pontos_obs;       // Número de observações
} DadosEmpiricos;

/**
 * Cria estrutura de dados empíricos
 */
DadosEmpiricos* criar_dados_empiricos(int num_pontos);

/**
 * Libera memória dos dados empíricos
 */
void liberar_dados_empiricos(DadosEmpiricos* dados);

/**
 * Interpola distribuição simulada para grade de dados observados
 */
void interpolar_distribuicao(const ResultadoSimulacao* resultado,
                            const DadosEmpiricos* dados,
                            double* dist_interpolada);

/**
 * Calcula erro quadrático médio (MSE) entre modelo e dados
 */
double calcular_mse(const ResultadoSimulacao* resultado, 
                   const DadosEmpiricos* dados);

/**
 * Calcula coeficiente de determinação (R²)
 */
double calcular_r2(const ResultadoSimulacao* resultado, 
                  const DadosEmpiricos* dados);

/**
 * Estrutura para armazenar resultados de otimização
 */
typedef struct {
    double drift_otimo;
    double difusao_otima;
    double mse_final;
    double r2_final;
    int convergiu;
} ResultadoOtimizacao;

/**
 * Otimiza parâmetros (drift e difusão) para ajustar dados empíricos
 * Usa método de grid search
 */
ResultadoOtimizacao ajustar_parametros(const DadosEmpiricos* dados,
                                       ParametrosFP* params,
                                       int resolucao_grid);

#endif // LTFP_H
