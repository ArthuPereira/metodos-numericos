#include "../include/criterios.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

// ---------------------------------------------------------------
// Verifica se todos os elementos da diagonal principal são não-nulos
// ---------------------------------------------------------------
bool verificar_diagonal(const Matriz& A) {
    const std::size_t n = A.size();
    if (n == 0) return false;

    for (std::size_t i = 0; i < n; ++i) {
        if (A[i].size() != n) return false;      // garante matriz quadrada
        if (A[i][i] == 0.0) return false;        // a_ii deve ser != 0
    }
    return true;
}

// ---------------------------------------------------------------
// Critério das Linhas:
//   alpha_i = sum_{j != i} |a_ij| / |a_ii|
//   retorna max_i alpha_i
// Se a diagonal for inválida, retorna +infinito (convergência não garantida).
// ---------------------------------------------------------------
double criterio_linhas(const Matriz& A) {
    const std::size_t n = A.size();
    if (n == 0 || !verificar_diagonal(A)) {
        return std::numeric_limits<double>::infinity();
    }

    double max_alpha = 0.0;

    for (std::size_t i = 0; i < n; ++i) {
        double soma = 0.0;
        for (std::size_t j = 0; j < n; ++j) {
            if (j != i) {
                soma += std::fabs(A[i][j]);
            }
        }
        const double alpha_i = soma / std::fabs(A[i][i]);
        max_alpha = std::max(max_alpha, alpha_i);
    }
    return max_alpha;
}

// ---------------------------------------------------------------
// Critério de Sassenfeld:
//   beta_1 = |a_12| + |a_13| + ... + |a_1n| / |a_11|
//   beta_i = ( sum_{j < i} |a_ij| * beta_j + sum_{j > i} |a_ij| ) / |a_ii|
//   retorna max_i beta_i
// Se a diagonal for inválida, retorna +infinito.
// ---------------------------------------------------------------
double criterio_sassenfeld(const Matriz& A) {
    const std::size_t n = A.size();
    if (n == 0 || !verificar_diagonal(A)) {
        return std::numeric_limits<double>::infinity();
    }

    std::vector<double> beta(n, 0.0);
    double max_beta = 0.0;

    for (std::size_t i = 0; i < n; ++i) {
        double soma = 0.0;

        // j < i : usa beta_j já calculado (dependência encadeada)
        for (std::size_t j = 0; j < i; ++j) {
            soma += std::fabs(A[i][j]) * beta[j];
        }
        // j > i : usa o coeficiente bruto
        for (std::size_t j = i + 1; j < n; ++j) {
            soma += std::fabs(A[i][j]);
        }

        beta[i] = soma / std::fabs(A[i][i]);
        max_beta = std::max(max_beta, beta[i]);
    }
    return max_beta;
}

// ---------------------------------------------------------------
// Avalia todos os critérios de convergência para a matriz A
// (usado no item c do Tema 2 para calibrar o sistema com a matriz padrão)
// ---------------------------------------------------------------
DiagnosticoConvergencia analisar_convergencia(const Matriz& A) {
    DiagnosticoConvergencia diag;

    diag.diagonal_valida = verificar_diagonal(A);

    if (!diag.diagonal_valida) {
        // Sem diagonal válida, nem se calculam os critérios
        diag.max_linhas      = std::numeric_limits<double>::infinity();
        diag.passa_linhas    = false;
        diag.max_sassenfeld  = std::numeric_limits<double>::infinity();
        diag.passa_sassenfeld = false;
        return diag;
    }

    diag.max_linhas      = criterio_linhas(A);
    diag.passa_linhas    = (diag.max_linhas < 1.0);

    diag.max_sassenfeld  = criterio_sassenfeld(A);
    diag.passa_sassenfeld = (diag.max_sassenfeld < 1.0);

    return diag;
}
