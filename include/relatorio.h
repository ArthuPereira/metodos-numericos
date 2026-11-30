#ifndef RELATORIO_H
#define RELATORIO_H

#include <string>
#include <vector>
#include "sistema.h"

// Impressão formatada de matrizes, vetores e diagnóstico de convergência
void imprimir_matriz(const Matriz& M, const std::string& titulo = "");
void imprimir_vetor(const Vetor& v, const std::string& titulo = "");
void imprimir_diagnostico(const DiagnosticoConvergencia& diag);

// Item d): quadro resposta por método (A^-1, d, status seguro/dano grave)
void quadro_resposta(const std::vector<ResultadoMetodo>& resultados);

// Quadro comparativo entre Gauss-Jacobi e Gauss-Seidel
void quadro_comparativo(const std::vector<ResultadoMetodo>& resultados);

// Item e): análise do movimento físico para o sistema resolvido
void analise_fisica(const std::vector<ResultadoMetodo>& resultados);

// Exportação de CSVs para geração de gráficos
void gerar_csvs(const std::string& pasta = "saida", double eps = EPS_PADRAO);
void exportar_resultados_csv(const std::vector<ResultadoMetodo>& resultados, const std::string& pasta = "saida");

#endif
