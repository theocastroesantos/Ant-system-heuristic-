#include <float.h>
#include <math.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 15
#define NUM_FORMIGAS N
#define MAX_ITERACOES 200

#define ALPHA 1.0
#define BETA 5.0
#define RHO 0.5
#define Q_CONST 100.0
#define TAU_0 1e-6

typedef struct {
    int caminho[N];
    bool visitado[N];
    double fitness;
} Formiga;

static bool carregar_matriz_distancias(const char *caminho_arquivo,
                                       int dist[N][N]) {
    FILE *fp = fopen(caminho_arquivo, "r");
    if (fp == NULL) {
        fprintf(stderr, "Erro: nao foi possivel abrir o arquivo '%s'.\n",
                caminho_arquivo);
        return false;
    }

    int lidos = 0;
    int total = N * N;
    char linha[1024];

    while (lidos < total && fgets(linha, sizeof(linha), fp) != NULL) {
        char *p = linha;
        while (*p == ' ' || *p == '\t') {
            p++;
        }
        if (*p == '\0' || *p == '\n' || *p == '\r' || *p == '#') {
            continue;
        }

        char *fim = NULL;
        while (lidos < total) {
            long val = strtol(p, &fim, 10);
            if (fim == p) {
                break;
            }
            dist[lidos / N][lidos % N] = (int)val;
            lidos++;
            p = fim;
        }
    }

    fclose(fp);

    if (lidos != total) {
        fprintf(stderr,
                "esperados %d valores na matriz, mas foram lidos %d.\n",
                total, lidos);
        return false;
    }

    return true;
}

static void inicializar_matrizes(int dist[N][N],
                                 double feromonio[N][N],
                                 double heuristica[N][N]) {
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < N; j++) {
            if (i == j) {
                feromonio[i][j] = 0.0;
                heuristica[i][j] = 0.0;
            } else {
                feromonio[i][j] = TAU_0;
                heuristica[i][j] = (dist[i][j] > 0) ? (1.0 / (double)dist[i][j]) : 0.0;
            }
        }
    }
}

static double calcular_fitness(const int caminho[N], int dist[N][N]) {
    double distancia_total = 0.0;
    for (int i = 0; i < N - 1; i++) {
        distancia_total += (double)dist[caminho[i]][caminho[i + 1]];
    }
    distancia_total += (double)dist[caminho[N - 1]][caminho[0]];
    return distancia_total;
}

static int selecionar_proxima_cidade(const Formiga *f,
                                     int cidade_atual,
                                     double feromonio[N][N],
                                     double heuristica[N][N]) {
    double pesos[N];
    double soma_pesos = 0.0;
    int ultimo_factivel = -1;

    for (int j = 0; j < N; j++) {
        if (!f->visitado[j]) {
            ultimo_factivel = j;
            double tau_a = pow(feromonio[cidade_atual][j], ALPHA);
            double eta_b = pow(heuristica[cidade_atual][j], BETA);
            pesos[j] = tau_a * eta_b;
            soma_pesos += pesos[j];
        } else {
            pesos[j] = 0.0;
        }
    }

    if (soma_pesos <= 0.0) {
        return ultimo_factivel;
    }

    double sorteio = ((double)rand() / ((double)RAND_MAX + 1.0)) * soma_pesos;
    double acumulado = 0.0;

    for (int j = 0; j < N; j++) {
        if (!f->visitado[j]) {
            acumulado += pesos[j];
            if (acumulado >= sorteio) {
                return j;
            }
        }
    }

    return ultimo_factivel;
}

static void construir_solucao(Formiga *f,
                              double feromonio[N][N],
                              double heuristica[N][N]) {
    for (int i = 0; i < N; i++) {
        f->visitado[i] = false;
    }

    int cidade_inicial = rand() % N;
    f->caminho[0] = cidade_inicial;
    f->visitado[cidade_inicial] = true;

    for (int passo = 1; passo < N; passo++) {
        int cidade_atual = f->caminho[passo - 1];
        int proxima = selecionar_proxima_cidade(f, cidade_atual, feromonio, heuristica);
        f->caminho[passo] = proxima;
        f->visitado[proxima] = true;
    }
}

static void atualizar_feromonios(double feromonio[N][N],
                                 const Formiga colonia[NUM_FORMIGAS]) {
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < N; j++) {
            feromonio[i][j] *= (1.0 - RHO);
        }
    }

    for (int k = 0; k < NUM_FORMIGAS; k++) {
        double delta = Q_CONST / colonia[k].fitness;

        for (int passo = 0; passo < N; passo++) {
            int origem = colonia[k].caminho[passo];
            int destino = colonia[k].caminho[(passo + 1) % N];

            feromonio[origem][destino] += delta;
            feromonio[destino][origem] += delta;
        }
    }
}

int main(int argc, char *argv[]) {
    const char *arquivo_instancia = (argc > 1) ? argv[1] : "lau15_dist.txt";
    unsigned int semente = (argc > 2) ? (unsigned int)strtoul(argv[2], NULL, 10)
                                      : (unsigned int)time(NULL);
    srand(semente);

    int dist[N][N];
    double feromonio[N][N];
    double heuristica[N][N];
    Formiga colonia[NUM_FORMIGAS];
    Formiga melhor_global;
    melhor_global.fitness = DBL_MAX;

    if (!carregar_matriz_distancias(arquivo_instancia, dist)) {
        return EXIT_FAILURE;
    }

    inicializar_matrizes(dist, feromonio, heuristica);

    for (int t = 1; t <= MAX_ITERACOES; t++) {
        for (int k = 0; k < NUM_FORMIGAS; k++) {
            construir_solucao(&colonia[k], feromonio, heuristica);
            colonia[k].fitness = calcular_fitness(colonia[k].caminho, dist);

            if (colonia[k].fitness < melhor_global.fitness) {
                melhor_global = colonia[k];
            }
        }

        atualizar_feromonios(feromonio, colonia);
    }

    printf("Ant System (%s) \n", arquivo_instancia);
    printf("Parametros: N=%d, m=%d, iter=%d, alpha=%.1f, beta=%.1f, rho=%.2f, Q=%.1f, tau0=%.1e\n",
           N, NUM_FORMIGAS, MAX_ITERACOES, ALPHA, BETA, RHO, Q_CONST, TAU_0);
    printf("Seed: %u\n", semente);
    printf("Melhor distancia (L): %.0f\n", melhor_global.fitness);
    printf("Melhor circuito (S, indices 0 -> %d): ", N - 1);
    for (int i = 0; i < N; i++) {
        printf("%d -> ", melhor_global.caminho[i]);
    }
    printf("%d\n", melhor_global.caminho[0]);

    return EXIT_SUCCESS;
}