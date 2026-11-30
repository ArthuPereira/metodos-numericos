#ifndef CRITERIOS_H
#define CRITERIOS_H

#include "sistema.h"

// Verifica se todos os elementos da diagonal principal são não-nulos (a_ii != 0)
bool verificar_diagonal(const Matriz& A);

// Critério das Linhas: retorna max_i (sum_{j != i} |a_ij| / |a_ii|)
double criterio_linhas(const Matriz& A);

// Critério de Sassenfeld: retorna max_i beta_i
double criterio_sassenfeld(const Matriz& A);

// Avalia todos os critérios de convergência para a matriz A
DiagnosticoConvergencia analisar_convergencia(const Matriz& A);

#endif
