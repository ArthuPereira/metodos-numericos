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
void quadro_comparativo_lote(const std::vector<ResultadoLote>& lote, double eps = EPS_PADRAO);

// Item e): análise do movimento físico para o sistema resolvido
void analise_fisica(const std::vector<ResultadoMetodo>& resultados);

// Exportação de CSVs da execução atual (A, b e resultados por método)
void gerar_csvs(
    const Matriz& A,
    const Vetor& b,
    const std::vector<ResultadoMetodo>& resultados,
    const std::string& pasta = "saida"
);

#endif
