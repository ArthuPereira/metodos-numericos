#ifndef GAUSS_SEIDEL_H
#define GAUSS_SEIDEL_H

#include <string>
#include <vector>
#include "sistema.h"

// Resolve um sistema linear A * x = rhs pelo método iterativo de Gauss-Seidel
Vetor resolver_coluna_seidel(
    const Matriz& A, const Vetor& rhs,
    double eps, int itmax,
    int& iteracoes, double& erro_final,
    bool& convergiu, std::string& motivo_falha,
    int coluna = 0,
    std::vector<IteracaoColuna>* historico = nullptr
);

// Item b): calcula A^-1 coluna a coluna via Gauss-Seidel e obtém d = A^-1 * b
ResultadoMetodo gauss_seidel(
    const Matriz& A, 
    const Vetor& b,
    double eps = EPS_PADRAO,
    int itmax = ITMAX_PADRAO,
    bool registrar_historico = false
);

#endif
