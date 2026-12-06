#include "../include/gauss_jacobi.h"
#include "../include/criterios.h"
#include "../include/iterativo_utils.h"

#include <algorithm>
#include <cmath>
#include <limits>

using namespace iterativo;

Vetor resolver_coluna_jacobi(
    const Matriz& A, const Vetor& rhs,
    double eps, int itmax,
    int& iteracoes, double& erro_final,
    bool& convergiu, std::string& motivo_falha,
    int coluna,
    std::vector<IteracaoColuna>* historico
) {
    const std::size_t n = rhs.size();
    Vetor x_atual(n, 0.0);
    iteracoes = 0;
    erro_final = 0.0;
    convergiu = false;
    motivo_falha.clear();

    if (A.size() != n || !e_quadrada(A)) {
        motivo_falha = "dimensoes incompativeis entre A e o termo independente";
        return x_atual;
    }
    if (eps <= 0.0 || itmax <= 0) {
        motivo_falha = "parametros eps e itmax devem ser positivos";
        return x_atual;
    }
    if (!verificar_diagonal(A)) {
        motivo_falha = "elemento nulo na diagonal de A";
        return x_atual;
    }

    Vetor x_prox(n, 0.0);

    for (int k = 1; k <= itmax; ++k) {
        for (std::size_t i = 0; i < n; ++i) {
            double soma = 0.0;
            for (std::size_t j = 0; j < n; ++j) {
                if (j != i) soma += A[i][j] * x_atual[j];
            }
            x_prox[i] = (rhs[i] - soma) / A[i][i];
        }

        // Divergência: mantém a última iteração válida e interrompe
        if (!todos_finitos(x_prox) || norma_inf_vetor(x_prox) > LIMITE_DIVERGENCIA) {
            iteracoes = k;
            erro_final = std::numeric_limits<double>::infinity();
            motivo_falha = "divergiu na iteracao " + std::to_string(k) +
                           " (valores nao finitos ou ||x|| > 1e12)";
            return x_atual;
        }

        double erro_abs = 0.0;
        for (std::size_t i = 0; i < n; ++i)
            erro_abs = std::max(erro_abs, std::fabs(x_prox[i] - x_atual[i]));

        const double norma_x = norma_inf_vetor(x_prox);
        double erro_rel;
        if (norma_x > 0.0) erro_rel = erro_abs / norma_x;
        else erro_rel = (erro_abs == 0.0) ? 0.0 : std::numeric_limits<double>::infinity();

        x_atual = x_prox;
        iteracoes = k;
        erro_final = erro_rel;
        if (historico) historico->push_back({coluna, k, erro_abs, erro_rel});

        if (erro_rel <= eps) {
            convergiu = true;
            return x_atual;
        }
    }

    motivo_falha = "nao convergiu em " + std::to_string(itmax) +
                   " iteracoes (erro relativo = " + formatar(erro_final) + ")";
    return x_atual;
}

ResultadoMetodo gauss_jacobi(
    const Matriz& A,
    const Vetor& b,
    double eps,
    int itmax,
    bool registrar_historico
) {
    ResultadoMetodo r;
    r.metodo = "Gauss-Jacobi";
    r.n = static_cast<int>(A.size());
    r.eps = eps;

    const std::size_t n = A.size();
    if (!e_quadrada(A) || b.size() != n) {
        r.motivo_falha = "dimensoes incompativeis entre A e b";
        return r;
    }

    r.A_inv.assign(n, Vetor(n, 0.0));
    r.iter_por_col.assign(n, 0);

    if (eps <= 0.0 || itmax <= 0) {
        r.motivo_falha = "parametros eps e itmax devem ser positivos";
        finalizar_resultado(r, A, b);
        return r;
    }
    if (!verificar_diagonal(A)) {
        r.motivo_falha = "elemento nulo na diagonal de A";
        finalizar_resultado(r, A, b);
        return r;
    }

    bool todas_convergiram = true;
    std::string motivos;

    for (std::size_t j = 0; j < n; ++j) {
        Vetor e_j(n, 0.0);
        e_j[j] = 1.0;

        int iteracoes = 0;
        double erro = 0.0;
        bool convergiu = false;
        std::string motivo;

        const Vetor coluna = resolver_coluna_jacobi(
            A, e_j, eps, itmax, iteracoes, erro, convergiu, motivo,
            static_cast<int>(j), registrar_historico ? &r.historico : nullptr);

        for (std::size_t i = 0; i < n; ++i) r.A_inv[i][j] = coluna[i];
        r.iter_por_col[j] = iteracoes;
        r.iter_total += iteracoes;
        r.erro_final_max = std::max(r.erro_final_max, erro);

        if (!convergiu) {
            todas_convergiram = false;
            if (!motivos.empty()) motivos += "; ";
            motivos += "coluna " + std::to_string(j + 1) + ": " + motivo;
        }
    }

    if (!todas_convergiram)
        motivos += " [" + descrever_criterios(analisar_convergencia(A)) + "]";

    r.convergiu = todas_convergiram;
    r.motivo_falha = motivos;
    finalizar_resultado(r, A, b);
    return r;
}
