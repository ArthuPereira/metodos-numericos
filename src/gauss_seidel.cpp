#include "../include/gauss_seidel.h"
#include "../include/criterios.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <sstream>

namespace {

// Se ||x||_inf passar deste valor, a iteração é considerada divergente
constexpr double LIMITE_DIVERGENCIA = 1e12;

double norma_inf(const Vetor& v) {
    double m = 0.0;
    for (double t : v) m = std::max(m, std::fabs(t));
    return m;
}

bool todos_finitos(const Vetor& v) {
    return std::all_of(v.begin(), v.end(), [](double t) { return std::isfinite(t); });
}

std::string formatar(double valor) {
    std::ostringstream os;
    os.precision(3);
    os << std::scientific << valor;
    return os.str();
}

std::string formatar_fixo(double valor) {
    std::ostringstream os;
    os.precision(3);
    os << std::fixed << valor;
    return os.str();
}

// Resume o resultado de analisar_convergencia() para acompanhar o motivo da falha
std::string descrever_criterios(const DiagnosticoConvergencia& diag) {
    return "criterio das linhas = " + formatar_fixo(diag.max_linhas) +
           (diag.passa_linhas ? " (satisfeito)" : " (nao satisfeito)") +
           ", Sassenfeld = " + formatar_fixo(diag.max_sassenfeld) +
           (diag.passa_sassenfeld ? " (satisfeito)" : " (nao satisfeito)");
}

bool e_quadrada(const Matriz& A) {
    if (A.empty()) return false;
    for (const Vetor& linha : A)
        if (linha.size() != A.size()) return false;
    return true;
}

}  // namespace

// Gauss-Seidel para A * x = rhs, partindo de x^(0) = 0.
// A cada iteração, x_i^(k+1) = (rhs_i - sum_{j<i} a_ij x_j^(k+1) - sum_{j>i} a_ij x_j^(k)) / a_ii,
// ou seja, os valores já atualizados na própria iteração são usados imediatamente.
// Para quando o erro relativo ||x^(k) - x^(k-1)||_inf / ||x^(k)||_inf <= eps.
Vetor resolver_coluna_seidel(
    const Matriz& A, const Vetor& rhs,
    double eps, int itmax,
    int& iteracoes, double& erro_final,
    bool& convergiu, std::string& motivo_falha,
    int coluna,
    std::vector<IteracaoColuna>* historico
) {
    const std::size_t n = rhs.size();
    Vetor x(n, 0.0);
    iteracoes = 0;
    erro_final = 0.0;
    convergiu = false;
    motivo_falha.clear();

    if (A.size() != n || !e_quadrada(A)) {
        motivo_falha = "dimensoes incompativeis entre A e o termo independente";
        return x;
    }
    if (!verificar_diagonal(A)) {
        motivo_falha = "elemento nulo na diagonal de A";
        return x;
    }

    for (int k = 1; k <= itmax; ++k) {
        const Vetor anterior = x;

        for (std::size_t i = 0; i < n; ++i) {
            double soma = 0.0;
            for (std::size_t j = 0; j < n; ++j) {
                if (j != i) soma += A[i][j] * x[j];
            }
            x[i] = (rhs[i] - soma) / A[i][i];
        }

        // Divergência: volta para a última iteração válida e interrompe
        if (!todos_finitos(x) || norma_inf(x) > LIMITE_DIVERGENCIA) {
            x = anterior;
            iteracoes = k;
            motivo_falha = "divergiu na iteracao " + std::to_string(k) +
                           " (valores nao finitos ou ||x|| > 1e12)";
            return x;
        }

        double erro_abs = 0.0;
        for (std::size_t i = 0; i < n; ++i)
            erro_abs = std::max(erro_abs, std::fabs(x[i] - anterior[i]));

        const double norma_x = norma_inf(x);
        double erro_rel;
        if (norma_x > 0.0) erro_rel = erro_abs / norma_x;
        else erro_rel = (erro_abs == 0.0) ? 0.0 : std::numeric_limits<double>::infinity();

        iteracoes = k;
        erro_final = erro_rel;
        if (historico) historico->push_back({coluna, k, erro_abs, erro_rel});

        if (erro_rel <= eps) {
            convergiu = true;
            return x;
        }
    }

    motivo_falha = "nao convergiu em " + std::to_string(itmax) +
                   " iteracoes (erro relativo = " + formatar(erro_final) + ")";
    return x;
}

// Item b): resolve A * x = e_j para cada coluna j da identidade, monta A^-1 e obtém d = A^-1 * b.
// Se alguma coluna falhar, convergiu = false e motivo_falha lista as colunas com problema,
// seguidas do diagnóstico dos critérios das linhas e de Sassenfeld (criterios.h).
ResultadoMetodo gauss_seidel(
    const Matriz& A,
    const Vetor& b,
    double eps,
    int itmax,
    bool registrar_historico
) {
    ResultadoMetodo r;
    r.metodo = "Gauss-Seidel";
    r.n = static_cast<int>(A.size());
    r.eps = eps;

    const std::size_t n = A.size();
    if (!e_quadrada(A) || b.size() != n) {
        r.motivo_falha = "dimensoes incompativeis entre A e b";
        return r;
    }

    r.A_inv.assign(n, Vetor(n, 0.0));
    r.iter_por_col.assign(n, 0);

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

        const Vetor coluna = resolver_coluna_seidel(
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
