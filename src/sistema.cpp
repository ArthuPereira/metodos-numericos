#include "../include/sistema.h"
#include "../include/gauss_jacobi.h"
#include "../include/gauss_seidel.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>

Matriz matriz_padrao() {
    return {
        {5.0, 3.0, 1.0},
        {5.0, 6.0, 1.0},
        {1.0, 6.0, 7.0}
    };
}

Vetor vetor_b_padrao() {
    return {1.0, 2.0, 3.0};
}

Vetor multiplicar_matriz_vetor(const Matriz& M, const Vetor& v) {
    const std::size_t linhas = M.size();
    Vetor res(linhas, 0.0);
    for (std::size_t i = 0; i < linhas; ++i) {
        if (M[i].size() != v.size()) return {};
        double soma = 0.0;
        for (std::size_t j = 0; j < v.size(); ++j) {
            soma += M[i][j] * v[j];
        }
        res[i] = soma;
    }
    return res;
}

double norma_inf_vetor(const Vetor& v) {
    double m = 0.0;
    for (double t : v) {
        if (!std::isfinite(t)) return std::numeric_limits<double>::infinity();
        m = std::max(m, std::fabs(t));
    }
    return m;
}

double calcular_residuo_sistema(const Matriz& A, const Vetor& d, const Vetor& b) {
    if (A.empty() || d.size() != A.size() || b.size() != A.size()) {
        return std::numeric_limits<double>::infinity();
    }
    const Vetor Ad = multiplicar_matriz_vetor(A, d);
    if (Ad.size() != b.size()) return std::numeric_limits<double>::infinity();

    Vetor diff(b.size(), 0.0);
    for (std::size_t i = 0; i < b.size(); ++i) {
        diff[i] = Ad[i] - b[i];
    }
    return norma_inf_vetor(diff);
}

double calcular_residuo_inversa(const Matriz& A, const Matriz& A_inv) {
    const std::size_t n = A.size();
    if (n == 0 || A_inv.size() != n) {
        return std::numeric_limits<double>::infinity();
    }
    for (std::size_t i = 0; i < n; ++i) {
        if (A[i].size() != n || A_inv[i].size() != n) {
            return std::numeric_limits<double>::infinity();
        }
    }

    double max_soma_linha = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        double soma_linha = 0.0;
        for (std::size_t j = 0; j < n; ++j) {
            double prod = 0.0;
            for (std::size_t k = 0; k < n; ++k) {
                prod += A[i][k] * A_inv[k][j];
            }
            const double esperado = (i == j) ? 1.0 : 0.0;
            const double erro = std::fabs(prod - esperado);
            if (!std::isfinite(erro)) return std::numeric_limits<double>::infinity();
            soma_linha += erro;
        }
        max_soma_linha = std::max(max_soma_linha, soma_linha);
    }
    return max_soma_linha;
}

void finalizar_resultado(ResultadoMetodo& r, const Matriz& A, const Vetor& b) {
    const std::size_t n = A.size();
    if (n == 0 || b.size() != n || r.A_inv.size() != n) {
        r.d.clear();
        r.residuo_inversa = std::numeric_limits<double>::infinity();
        r.residuo_sistema = std::numeric_limits<double>::infinity();
        r.max_deslocamento = 0.0;
        r.parte_critica = -1;
        r.dano_grave = false;
        return;
    }

    r.d = multiplicar_matriz_vetor(r.A_inv, b);
    r.residuo_inversa = calcular_residuo_inversa(A, r.A_inv);
    r.residuo_sistema = calcular_residuo_sistema(A, r.d, b);

    r.max_deslocamento = 0.0;
    r.parte_critica = -1;
    for (std::size_t i = 0; i < r.d.size(); ++i) {
        const double mag = std::fabs(r.d[i]);
        if (!std::isfinite(mag)) {
            r.max_deslocamento = std::numeric_limits<double>::infinity();
            r.parte_critica = static_cast<int>(i) + 1;
            r.dano_grave = true;
            return;
        }
        if (r.parte_critica == -1 || mag > r.max_deslocamento) {
            r.max_deslocamento = mag;
            r.parte_critica = static_cast<int>(i) + 1;
        }
    }
    r.dano_grave = (r.max_deslocamento > LIMITE_DESLOCAMENTO);
}

std::vector<ResultadoMetodo> executar_metodos(
    const Matriz& A,
    const Vetor& b,
    double eps,
    int itmax,
    bool registrar_historico
) {
    return {
        gauss_jacobi(A, b, eps, itmax, registrar_historico),
        gauss_seidel(A, b, eps, itmax, registrar_historico)
    };
}

std::vector<ResultadoMetodo> teste_padrao(double eps, int itmax, bool registrar_historico) {
    return executar_metodos(matriz_padrao(), vetor_b_padrao(), eps, itmax, registrar_historico);
}
