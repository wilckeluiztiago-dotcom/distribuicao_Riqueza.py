/**
 * ltFP - Implementação da Biblioteca de Fokker-Planck
 * Autor: Luiz Tiago Wilcke
 */

#define _USE_MATH_DEFINES
#include "ltFP.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/**
 * Inicializa parâmetros com valores padrão
 */
ParametrosFP* criar_parametros_padrao(void) {
    ParametrosFP* params = (ParametrosFP*)malloc(sizeof(ParametrosFP));
    if (!params) return NULL;
    
    params->drift = 0.5;
    params->difusao = 0.2;
    params->riqueza_minima = 0.0;
    params->riqueza_maxima = 100.0;
    params->num_pontos = 500;
    params->tempo_final = 10.0;
    params->passo_tempo = 0.01;
    
    return params;
}

/**
 * Cria resultado de simulação vazio
 */
ResultadoSimulacao* criar_resultado(int num_pontos) {
    ResultadoSimulacao* resultado = (ResultadoSimulacao*)malloc(sizeof(ResultadoSimulacao));
    if (!resultado) return NULL;
    
    resultado->riqueza = (double*)malloc(num_pontos * sizeof(double));
    resultado->distribuicao = (double*)malloc(num_pontos * sizeof(double));
    
    if (!resultado->riqueza || !resultado->distribuicao) {
        free(resultado->riqueza);
        free(resultado->distribuicao);
        free(resultado);
        return NULL;
    }
    
    resultado->num_pontos = num_pontos;
    memset(resultado->riqueza, 0, num_pontos * sizeof(double));
    memset(resultado->distribuicao, 0, num_pontos * sizeof(double));
    
    return resultado;
}

/**
 * Libera memória dos parâmetros
 */
void liberar_parametros(ParametrosFP* params) {
    if (params) free(params);
}

/**
 * Libera memória do resultado
 */
void liberar_resultado(ResultadoSimulacao* resultado) {
    if (resultado) {
        free(resultado->riqueza);
        free(resultado->distribuicao);
        free(resultado);
    }
}

/**
 * Normaliza a distribuição
 */
void normalizar_distribuicao(double* distribuicao, int num_pontos, double dx) {
    double soma = 0.0;
    for (int i = 0; i < num_pontos; i++) {
        soma += distribuicao[i] * dx;
    }
    
    if (soma > 1e-10) {
        for (int i = 0; i < num_pontos; i++) {
            distribuicao[i] /= soma;
        }
    }
}

/**
 * Resolve a equação de Fokker-Planck usando o método de Crank-Nicolson
 * 
 * Equação: ∂P/∂t = -∂(μ(x)P)/∂x + (1/2)∂²(σ²(x)P)/∂x²
 * 
 * Onde:
 * - P(x,t) é a distribuição de probabilidade
 * - μ(x) é o coeficiente de drift
 * - σ²(x) é o coeficiente de difusão
 */
int resolver_fokker_planck(const ParametrosFP* params, ResultadoSimulacao* resultado) {
    int N = params->num_pontos;
    double dx = (params->riqueza_maxima - params->riqueza_minima) / (N - 1);
    double dt = params->passo_tempo;
    int num_passos = (int)(params->tempo_final / dt);
    
    // Criar grade de riqueza
    for (int i = 0; i < N; i++) {
        resultado->riqueza[i] = params->riqueza_minima + i * dx;
    }
    
    // Condição inicial: distribuição gaussiana centrada
    double x0 = (params->riqueza_minima + params->riqueza_maxima) / 2.0;
    double sigma0 = (params->riqueza_maxima - params->riqueza_minima) / 10.0;
    
    for (int i = 0; i < N; i++) {
        double x = resultado->riqueza[i];
        resultado->distribuicao[i] = exp(-0.5 * pow((x - x0) / sigma0, 2)) / (sigma0 * sqrt(2.0 * M_PI));
    }
    
    // Arrays temporários
    double* P_novo = (double*)malloc(N * sizeof(double));
    double* P_antigo = (double*)malloc(N * sizeof(double));
    double* diagonal_a = (double*)malloc(N * sizeof(double));
    double* diagonal_b = (double*)malloc(N * sizeof(double));
    double* diagonal_c = (double*)malloc(N * sizeof(double));
    double* rhs = (double*)malloc(N * sizeof(double));
    
    if (!P_novo || !P_antigo || !diagonal_a || !diagonal_b || !diagonal_c || !rhs) {
        free(P_novo); free(P_antigo); free(diagonal_a);
        free(diagonal_b); free(diagonal_c); free(rhs);
        return -1;
    }
    
    memcpy(P_antigo, resultado->distribuicao, N * sizeof(double));
    
    // Coeficientes para Crank-Nicolson
    double mu = params->drift;
    double D = params->difusao;
    
    double alpha = dt * D / (dx * dx);
    double beta = dt * mu / (2.0 * dx);
    
    // Integração temporal
    for (int passo = 0; passo < num_passos; passo++) {
        // Montar sistema tridiagonal (Crank-Nicolson implícito)
        for (int i = 1; i < N - 1; i++) {
            diagonal_a[i] = -0.5 * alpha + 0.25 * beta;
            diagonal_b[i] = 1.0 + alpha;
            diagonal_c[i] = -0.5 * alpha - 0.25 * beta;
            
            rhs[i] = (0.5 * alpha - 0.25 * beta) * P_antigo[i-1]
                   + (1.0 - alpha) * P_antigo[i]
                   + (0.5 * alpha + 0.25 * beta) * P_antigo[i+1];
        }
        
        // Condições de contorno: fluxo zero nas fronteiras
        P_novo[0] = P_antigo[0];
        P_novo[N-1] = P_antigo[N-1];
        
        // Resolver sistema tridiagonal usando algoritmo de Thomas
        double* cp = (double*)malloc(N * sizeof(double));
        double* dp = (double*)malloc(N * sizeof(double));
        
        if (!cp || !dp) {
            free(cp); free(dp);
            continue;
        }
        
        cp[1] = diagonal_c[1] / diagonal_b[1];
        dp[1] = rhs[1] / diagonal_b[1];
        
        for (int i = 2; i < N - 1; i++) {
            double m = 1.0 / (diagonal_b[i] - diagonal_a[i] * cp[i-1]);
            cp[i] = diagonal_c[i] * m;
            dp[i] = (rhs[i] - diagonal_a[i] * dp[i-1]) * m;
        }
        
        P_novo[N-2] = dp[N-2];
        for (int i = N - 3; i >= 1; i--) {
            P_novo[i] = dp[i] - cp[i] * P_novo[i+1];
        }
        
        free(cp);
        free(dp);
        
        // Garantir não-negatividade
        for (int i = 0; i < N; i++) {
            if (P_novo[i] < 0.0) P_novo[i] = 0.0;
        }
        
        // Normalizar
        normalizar_distribuicao(P_novo, N, dx);
        
        // Atualizar para próximo passo
        memcpy(P_antigo, P_novo, N * sizeof(double));
    }
    
    // Copiar resultado final
    memcpy(resultado->distribuicao, P_novo, N * sizeof(double));
    
    // Liberar memória temporária
    free(P_novo);
    free(P_antigo);
    free(diagonal_a);
    free(diagonal_b);
    free(diagonal_c);
    free(rhs);
    
    // Calcular estatísticas
    calcular_estatisticas(resultado);
    
    return 0;
}

/**
 * Calcula o coeficiente de Gini
 */
double calcular_gini(const double* riqueza, const double* distribuicao, int num_pontos) {
    double* cdf = (double*)malloc(num_pontos * sizeof(double));
    double* riqueza_acum = (double*)malloc(num_pontos * sizeof(double));
    
    if (!cdf || !riqueza_acum) {
        free(cdf);
        free(riqueza_acum);
        return 0.0;
    }
    
    // Calcular CDF e riqueza acumulada
    cdf[0] = distribuicao[0];
    riqueza_acum[0] = riqueza[0] * distribuicao[0];
    
    for (int i = 1; i < num_pontos; i++) {
        cdf[i] = cdf[i-1] + distribuicao[i];
        riqueza_acum[i] = riqueza_acum[i-1] + riqueza[i] * distribuicao[i];
    }
    
    // Normalizar
    double riqueza_total = riqueza_acum[num_pontos - 1];
    if (riqueza_total < 1e-10) {
        free(cdf);
        free(riqueza_acum);
        return 0.0;
    }
    
    for (int i = 0; i < num_pontos; i++) {
        riqueza_acum[i] /= riqueza_total;
    }
    
    // Calcular área sob curva de Lorenz usando regra do trapézio
    double area_lorenz = 0.0;
    for (int i = 1; i < num_pontos; i++) {
        area_lorenz += 0.5 * (riqueza_acum[i] + riqueza_acum[i-1]) * (cdf[i] - cdf[i-1]);
    }
    
    double gini = 1.0 - 2.0 * area_lorenz;
    
    free(cdf);
    free(riqueza_acum);
    
    return gini;
}

/**
 * Calcula a curva de Lorenz
 */
void calcular_lorenz(const double* riqueza, const double* distribuicao, 
                     int num_pontos, double* lorenz_x, double* lorenz_y) {
    double* riqueza_acum = (double*)malloc(num_pontos * sizeof(double));
    
    if (!riqueza_acum) return;
    
    // População acumulada e riqueza acumulada
    lorenz_x[0] = distribuicao[0];
    riqueza_acum[0] = riqueza[0] * distribuicao[0];
    
    for (int i = 1; i < num_pontos; i++) {
        lorenz_x[i] = lorenz_x[i-1] + distribuicao[i];
        riqueza_acum[i] = riqueza_acum[i-1] + riqueza[i] * distribuicao[i];
    }
    
    // Normalizar
    double pop_total = lorenz_x[num_pontos - 1];
    double riq_total = riqueza_acum[num_pontos - 1];
    
    if (pop_total > 1e-10 && riq_total > 1e-10) {
        for (int i = 0; i < num_pontos; i++) {
            lorenz_x[i] /= pop_total;
            lorenz_y[i] = riqueza_acum[i] / riq_total;
        }
    }
    
    free(riqueza_acum);
}

/**
 * Calcula percentil
 */
double calcular_percentil(const double* riqueza, const double* distribuicao, 
                          int num_pontos, double percentil) {
    double* cdf = (double*)malloc(num_pontos * sizeof(double));
    if (!cdf) return 0.0;
    
    cdf[0] = distribuicao[0];
    for (int i = 1; i < num_pontos; i++) {
        cdf[i] = cdf[i-1] + distribuicao[i];
    }
    
    double cdf_total = cdf[num_pontos - 1];
    double alvo = percentil * cdf_total;
    
    for (int i = 0; i < num_pontos - 1; i++) {
        if (cdf[i] >= alvo) {
            free(cdf);
            return riqueza[i];
        }
    }
    
    free(cdf);
    return riqueza[num_pontos - 1];
}

/**
 * Calcula a entropia de Shannon
 */
double calcular_entropia(const double* distribuicao, int num_pontos, double dx) {
    double entropia = 0.0;
    
    for (int i = 0; i < num_pontos; i++) {
        if (distribuicao[i] > 1e-10) {
            entropia -= distribuicao[i] * log(distribuicao[i] * dx) * dx;
        }
    }
    
    return entropia;
}

/**
 * Calcula estatísticas da distribuição
 */
void calcular_estatisticas(ResultadoSimulacao* resultado) {
    int N = resultado->num_pontos;
    double dx = (resultado->riqueza[N-1] - resultado->riqueza[0]) / (N - 1);
    
    // Média
    resultado->media = 0.0;
    for (int i = 0; i < N; i++) {
        resultado->media += resultado->riqueza[i] * resultado->distribuicao[i] * dx;
    }
    
    // Variância
    resultado->variancia = 0.0;
    for (int i = 0; i < N; i++) {
        double diff = resultado->riqueza[i] - resultado->media;
        resultado->variancia += diff * diff * resultado->distribuicao[i] * dx;
    }
    resultado->desvio_padrao = sqrt(resultado->variancia);
    
    // Gini
    resultado->gini = calcular_gini(resultado->riqueza, resultado->distribuicao, N);
    
    // Entropia
    resultado->entropia = calcular_entropia(resultado->distribuicao, N, dx);
    
    // Percentis
    resultado->mediana = calcular_percentil(resultado->riqueza, resultado->distribuicao, N, 0.5);
    resultado->percentil_90 = calcular_percentil(resultado->riqueza, resultado->distribuicao, N, 0.9);
    resultado->percentil_99 = calcular_percentil(resultado->riqueza, resultado->distribuicao, N, 0.99);
    
    // Razão de Palma (simplificada)
    double p90 = calcular_percentil(resultado->riqueza, resultado->distribuicao, N, 0.9);
    double p40 = calcular_percentil(resultado->riqueza, resultado->distribuicao, N, 0.4);
    resultado->razao_palma = (p90 > 1e-10) ? (resultado->media / p40) : 0.0;
}

/**
 * Imprime estatísticas no console
 */
void imprimir_estatisticas(const ResultadoSimulacao* resultado) {
    printf("\n=== ESTATÍSTICAS DA DISTRIBUIÇÃO DE RIQUEZA ===\n");
    printf("Média:          %.4f\n", resultado->media);
    printf("Mediana:        %.4f\n", resultado->mediana);
    printf("Desvio Padrão:  %.4f\n", resultado->desvio_padrao);
    printf("Coef. Gini:     %.4f\n", resultado->gini);
    printf("Entropia:       %.4f\n", resultado->entropia);
    printf("90º Percentil:  %.4f\n", resultado->percentil_90);
    printf("99º Percentil:  %.4f\n", resultado->percentil_99);
    printf("Razão Palma:    %.4f\n", resultado->razao_palma);
    printf("===============================================\n\n");
}

/**
 * Cria estrutura de dados empíricos
 */
DadosEmpiricos* criar_dados_empiricos(int num_pontos) {
    DadosEmpiricos* dados = (DadosEmpiricos*)malloc(sizeof(DadosEmpiricos));
    if (!dados) return NULL;
    
    dados->riqueza_obs = (double*)malloc(num_pontos * sizeof(double));
    dados->frequencia_obs = (double*)malloc(num_pontos * sizeof(double));
    
    if (!dados->riqueza_obs || !dados->frequencia_obs) {
        free(dados->riqueza_obs);
        free(dados->frequencia_obs);
        free(dados);
        return NULL;
    }
    
    dados->num_pontos_obs = num_pontos;
    memset(dados->riqueza_obs, 0, num_pontos * sizeof(double));
    memset(dados->frequencia_obs, 0, num_pontos * sizeof(double));
    
    return dados;
}

/**
 * Libera memória dos dados empíricos
 */
void liberar_dados_empiricos(DadosEmpiricos* dados) {
    if (dados) {
        free(dados->riqueza_obs);
        free(dados->frequencia_obs);
        free(dados);
    }
}

/**
 * Interpola distribuição simulada para grade de dados observados
 * Usa interpolação linear
 */
void interpolar_distribuicao(const ResultadoSimulacao* resultado,
                            const DadosEmpiricos* dados,
                            double* dist_interpolada) {
    const double* x_sim = resultado->riqueza;
    const double* y_sim = resultado->distribuicao;
    int N_sim = resultado->num_pontos;
    
    const double* x_obs = dados->riqueza_obs;
    int N_obs = dados->num_pontos_obs;
    
    for (int i = 0; i < N_obs; i++) {
        double x = x_obs[i];
        
        // Verificar limites
        if (x <= x_sim[0]) {
            dist_interpolada[i] = y_sim[0];
            continue;
        }
        if (x >= x_sim[N_sim - 1]) {
            dist_interpolada[i] = y_sim[N_sim - 1];
            continue;
        }
        
        // Encontrar intervalo [x_sim[j], x_sim[j+1]] que contém x
        int j = 0;
        while (j < N_sim - 1 && x_sim[j+1] < x) {
            j++;
        }
        
        // Interpolação linear
        double t = (x - x_sim[j]) / (x_sim[j+1] - x_sim[j]);
        dist_interpolada[i] = (1.0 - t) * y_sim[j] + t * y_sim[j+1];
    }
}

/**
 * Calcula erro quadrático médio (MSE) entre modelo e dados
 */
double calcular_mse(const ResultadoSimulacao* resultado, 
                   const DadosEmpiricos* dados) {
    int N = dados->num_pontos_obs;
    
    // Interpolar distribuição simulada para grade observada
    double* dist_interp = (double*)malloc(N * sizeof(double));
    if (!dist_interp) return -1.0;
    
    interpolar_distribuicao(resultado, dados, dist_interp);
    
    // Calcular MSE
    double mse = 0.0;
    for (int i = 0; i < N; i++) {
        double erro = dados->frequencia_obs[i] - dist_interp[i];
        mse += erro * erro;
    }
    mse /= (double)N;
    
    free(dist_interp);
    return mse;
}

/**
 * Calcula coeficiente de determinação (R²)
 */
double calcular_r2(const ResultadoSimulacao* resultado, 
                  const DadosEmpiricos* dados) {
    int N = dados->num_pontos_obs;
    
    // Interpolar distribuição simulada
    double* dist_interp = (double*)malloc(N * sizeof(double));
    if (!dist_interp) return -1.0;
    
    interpolar_distribuicao(resultado, dados, dist_interp);
    
    // Calcular média dos dados observados
    double media_obs = 0.0;
    for (int i = 0; i < N; i++) {
        media_obs += dados->frequencia_obs[i];
    }
    media_obs /= (double)N;
    
    // Calcular SS_res e SS_tot
    double ss_res = 0.0;
    double ss_tot = 0.0;
    
    for (int i = 0; i < N; i++) {
        double erro = dados->frequencia_obs[i] - dist_interp[i];
        ss_res += erro * erro;
        
        double desvio = dados->frequencia_obs[i] - media_obs;
        ss_tot += desvio * desvio;
    }
    
    free(dist_interp);
    
    // R² = 1 - (SS_res / SS_tot)
    if (ss_tot < 1e-10) return 0.0;
    
    double r2 = 1.0 - (ss_res / ss_tot);
    return r2;
}

/**
 * Otimiza parâmetros (drift e difusão) usando grid search
 */
ResultadoOtimizacao ajustar_parametros(const DadosEmpiricos* dados,
                                       ParametrosFP* params,
                                       int resolucao_grid) {
    ResultadoOtimizacao resultado_otim;
    resultado_otim.convergiu = 0;
    resultado_otim.mse_final = 1e10;
    resultado_otim.r2_final = -1.0;
    resultado_otim.drift_otimo = params->drift;
    resultado_otim.difusao_otima = params->difusao;
    
    // Limites de busca
    double drift_min = -2.0;
    double drift_max = 2.0;
    double difusao_min = 0.01;
    double difusao_max = 2.0;
    
    double melhor_mse = 1e10;
    double melhor_drift = params->drift;
    double melhor_difusao = params->difusao;
    
    printf("\nIniciando otimização de parâmetros (grid %dx%d)...\n", 
           resolucao_grid, resolucao_grid);
    
    // Grid search
    for (int i = 0; i < resolucao_grid; i++) {
        double drift = drift_min + (drift_max - drift_min) * i / (resolucao_grid - 1);
        
        for (int j = 0; j < resolucao_grid; j++) {
            double difusao = difusao_min + (difusao_max - difusao_min) * j / (resolucao_grid - 1);
            
            // Configurar parâmetros
            params->drift = drift;
            params->difusao = difusao;
            
            // Criar resultado temporário
            ResultadoSimulacao* res_temp = criar_resultado(params->num_pontos);
            if (!res_temp) continue;
            
            // Resolver equação
            int status = resolver_fokker_planck(params, res_temp);
            if (status != 0) {
                liberar_resultado(res_temp);
                continue;
            }
            
            // Calcular MSE
            double mse = calcular_mse(res_temp, dados);
            
            // Atualizar melhor resultado
            if (mse < melhor_mse) {
                melhor_mse = mse;
                melhor_drift = drift;
                melhor_difusao = difusao;
                
                // Calcular R² para o melhor
                resultado_otim.r2_final = calcular_r2(res_temp, dados);
            }
            
            liberar_resultado(res_temp);
        }
        
        // Progresso
        if ((i + 1) % (resolucao_grid / 10) == 0 || i == resolucao_grid - 1) {
            printf("Progresso: %.0f%% (MSE atual: %.6f)\n", 
                   100.0 * (i + 1) / resolucao_grid, melhor_mse);
        }
    }
    
    // Armazenar melhores parâmetros
    resultado_otim.drift_otimo = melhor_drift;
    resultado_otim.difusao_otima = melhor_difusao;
    resultado_otim.mse_final = melhor_mse;
    resultado_otim.convergiu = 1;
    
    // Restaurar parâmetros ótimos
    params->drift = melhor_drift;
    params->difusao = melhor_difusao;
    
    printf("\nOtimização concluída!\n");
    printf("Drift ótimo:    %.4f\n", resultado_otim.drift_otimo);
    printf("Difusão ótima:  %.4f\n", resultado_otim.difusao_otima);
    printf("MSE final:      %.6f\n", resultado_otim.mse_final);
    printf("R² final:       %.6f\n\n", resultado_otim.r2_final);
    
    return resultado_otim;
}
