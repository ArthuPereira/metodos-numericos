#ifndef GAUSS_JACOBI_H
#define GAUSS_JACOBI_H

#include <string>
#include <vector>
#include "sistema.h"

// Resolve um sistema linear A * x = rhs pelo método iterativo de Gauss-Jacobi
Vetor resolver_coluna_jacobi(
    const Matriz& A, const Vetor& rhs,
    double eps, int itmax,
    int& iteracoes, double& erro_final,
    bool& convergiu, std::string& motivo_falha,
    int coluna = 0,
    std::vector<IteracaoColuna>* historico = nullptr
);

// Item a): calcula A^-1 coluna a coluna via Gauss-Jacobi e obtém d = A^-1 * b
ResultadoMetodo gauss_jacobi(
    const Matriz& A, const Vetor& b,
    double eps = EPS_PADRAO,
    int itmax = ITMAX_PADRAO,
    bool registrar_historico = false
);

#endif
