#include "../include/gauss_jacobi.h"

#include <algorithm>
#include <cmath>
#include <limits>

namespace {

bool possui_diagonal_valida(const Matriz& A) {
    const std::size_t n = A.size();
    for (std::size_t i = 0; i < n; ++i) {
        if (A[i][i] == 0.0) {
            return false;
        }
    }
    return true;
}

} // namespace

// ---------------------------------------------------------------
// Resolve A * x = rhs pelo método iterativo de Gauss-Jacobi:
//   x_i^(k) = (rhs_i - sum_{j != i} a_ij * x_j^(k-1)) / a_ii
// Critério de parada: erro absoluto E erro relativo < eps
//   erro_abs = ||x^(k) - x^(k-1)||_inf
//   erro_rel = erro_abs / ||x^(k)||_inf
// ---------------------------------------------------------------
Vetor resolver_coluna_jacobi(
    const Matriz& A, const Vetor& rhs,
    double eps, int itmax,
    int& iteracoes, double& erro_final,
    bool& convergiu, std::string& motivo_falha,
    int coluna,
    std::vector<IteracaoColuna>* historico
) {
    iteracoes = 0;
    erro_final = 0.0;
    convergiu = false;
    motivo_falha.clear();

    const std::size_t n = A.size();
    if (n == 0 || rhs.size() != n) {
        motivo_falha = "Dimensoes invalidas da matriz A ou do vetor independente.";
        return {};
    }
    for (std::size_t i = 0; i < n; ++i) {
        if (A[i].size() != n) {
            motivo_falha = "A matriz A deve ser quadrada.";
            return {};
        }
    }
    if (eps <= 0.0 || itmax <= 0) {
        motivo_falha = "Parametros eps e itmax devem ser positivos.";
        return Vetor(n, 0.0);
    }
    if (!possui_diagonal_valida(A)) {
        motivo_falha = "Elemento nulo na diagonal principal (a_ii == 0).";
        return Vetor(n, 0.0);
    }

    Vetor x_atual(n, 0.0);
    Vetor x_prox(n, 0.0);

    for (int k = 1; k <= itmax; ++k) {
        for (std::size_t i = 0; i < n; ++i) {
            double soma = 0.0;
            for (std::size_t j = 0; j < n; ++j) {
                if (j != i) {
                    soma += A[i][j] * x_atual[j];
                }
            }
            x_prox[i] = (rhs[i] - soma) / A[i][i];

            if (!std::isfinite(x_prox[i])) {
                iteracoes = k;
                erro_final = std::numeric_limits<double>::infinity();
                convergiu = false;
                motivo_falha = "Divergencia numerica (valor nao finito durante as iteracoes).";
                return x_prox;
            }
        }

        double erro_abs = 0.0;
        double norma_x = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            erro_abs = std::max(erro_abs, std::fabs(x_prox[i] - x_atual[i]));
            norma_x = std::max(norma_x, std::fabs(x_prox[i]));
        }

        const double erro_rel = (norma_x > 0.0) ? (erro_abs / norma_x) : erro_abs;
        const double erro_criterio = std::max(erro_abs, erro_rel);

        if (historico != nullptr) {
            historico->push_back(IteracaoColuna{coluna, k, erro_abs, erro_rel});
        }

        x_atual = x_prox;
        iteracoes = k;
        erro_final = erro_criterio;

        if (erro_abs < eps && erro_rel < eps) {
            convergiu = true;
            return x_atual;
        }

        if (erro_abs > 1e12) {
            convergiu = false;
            motivo_falha = "Metodo divergiu (erro excedeu limite de estabilidade).";
            return x_atual;
        }
    }

    convergiu = false;
    motivo_falha = "Numero maximo de iteracoes atingido sem atingir a precisao eps.";
    return x_atual;
}

// ---------------------------------------------------------------
// Item a): calcula A^-1 coluna a coluna via Gauss-Jacobi
//          e obtém d = A^-1 * b
// ---------------------------------------------------------------
ResultadoMetodo gauss_jacobi(
    const Matriz& A, const Vetor& b,
    double eps, int itmax,
    bool registrar_historico
) {
    ResultadoMetodo r;
    r.metodo = "Gauss-Jacobi";
    r.eps = eps;

    const std::size_t n = A.size();
    if (n == 0 || b.size() != n) {
        r.convergiu = false;
        r.motivo_falha = "Dimensoes invalidas da matriz A ou do vetor b.";
        return r;
    }
    for (std::size_t i = 0; i < n; ++i) {
        if (A[i].size() != n) {
            r.convergiu = false;
            r.motivo_falha = "A matriz A deve ser quadrada.";
            return r;
        }
    }

    r.n = static_cast<int>(n);
    r.A_inv.assign(n, Vetor(n, 0.0));
    r.iter_por_col.assign(n, 0);

    if (eps <= 0.0 || itmax <= 0) {
        r.convergiu = false;
        r.motivo_falha = "Parametros eps e itmax devem ser positivos.";
        finalizar_resultado(r, A, b);
        return r;
    }

    if (!possui_diagonal_valida(A)) {
        r.convergiu = false;
        r.motivo_falha = "Elemento nulo na diagonal principal (a_ii == 0).";
        finalizar_resultado(r, A, b);
        return r;
    }

    r.convergiu = true;
    std::vector<IteracaoColuna>* hist_ptr = registrar_historico ? &r.historico : nullptr;

    for (std::size_t col = 0; col < n; ++col) {
        Vetor e_col(n, 0.0);
        e_col[col] = 1.0;

        int iters_col = 0;
        double erro_col = 0.0;
        bool conv_col = false;
        std::string falha_col;

        Vetor x_col = resolver_coluna_jacobi(
            A, e_col, eps, itmax,
            iters_col, erro_col, conv_col, falha_col,
            static_cast<int>(col), hist_ptr
        );

        if (x_col.size() == n) {
            for (std::size_t i = 0; i < n; ++i) {
                r.A_inv[i][col] = x_col[i];
            }
        }

        r.iter_por_col[col] = iters_col;
        r.iter_total += iters_col;
        r.erro_final_max = std::max(r.erro_final_max, erro_col);

        if (!conv_col) {
            r.convergiu = false;
            if (r.motivo_falha.empty()) {
                r.motivo_falha = "Coluna " + std::to_string(col + 1) + ": " + falha_col;
            }
        }
    }

    finalizar_resultado(r, A, b);
    return r;
}
