#ifndef ITERATIVO_UTILS_H
#define ITERATIVO_UTILS_H

#include "sistema.h"

#include <algorithm>
#include <cmath>
#include <sstream>
#include <string>

namespace iterativo {

// Se ||x||_inf passar deste valor, a iteração é considerada divergente
inline constexpr double LIMITE_DIVERGENCIA = 1e12;

inline double norma_inf(const Vetor& v) {
    double m = 0.0;
    for (double t : v) m = std::max(m, std::fabs(t));
    return m;
}

inline bool todos_finitos(const Vetor& v) {
    return std::all_of(v.begin(), v.end(), [](double t) { return std::isfinite(t); });
}

inline std::string formatar(double valor) {
    std::ostringstream os;
    os.precision(3);
    os << std::scientific << valor;
    return os.str();
}

inline std::string formatar_fixo(double valor) {
    std::ostringstream os;
    os.precision(3);
    os << std::fixed << valor;
    return os.str();
}

inline std::string descrever_criterios(const DiagnosticoConvergencia& diag) {
    return "criterio das linhas = " + formatar_fixo(diag.max_linhas) +
           (diag.passa_linhas ? " (satisfeito)" : " (nao satisfeito)") +
           ", Sassenfeld = " + formatar_fixo(diag.max_sassenfeld) +
           (diag.passa_sassenfeld ? " (satisfeito)" : " (nao satisfeito)");
}

inline bool e_quadrada(const Matriz& A) {
    if (A.empty()) return false;
    for (const Vetor& linha : A)
        if (linha.size() != A.size()) return false;
    return true;
}

}  // namespace iterativo

#endif
