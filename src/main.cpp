#include "../include/criterios.h"
#include "../include/gauss_jacobi.h"
#include "../include/gauss_seidel.h"
#include "../include/relatorio.h"
#include "../include/sistema.h"

#include <iostream>

int main() {
    std::cout << "Sistema linear A * d = b  (Limite seguro: |d_i| <= "
              << LIMITE_DESLOCAMENTO << " cm)\n"
              << "Metodos: Gauss-Jacobi | Gauss-Seidel\n\n";

    // auto res_padrao = teste_padrao(EPS_PADRAO);
    // quadro_resposta(res_padrao);
    // quadro_comparativo(res_padrao);
    // analise_fisica(res_padrao);

    int n = 0;
    std::cout << "Informe a ordem n do sistema [0 para encerrar]: ";
    if (!(std::cin >> n) || n <= 0) {
        return 0;
    }

    Matriz A(static_cast<std::size_t>(n), Vetor(static_cast<std::size_t>(n), 0.0));
    Vetor b(static_cast<std::size_t>(n), 0.0);

    std::cout << "Informe os termos da matriz A (" << n << "x" << n << "):\n";
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            if (!(std::cin >> A[i][j])) {
                std::cerr << "Erro ao ler A[" << i << "][" << j << "].\n";
                return 1;
            }
        }
    }

    std::cout << "Informe os termos do vetor b (" << n << " valores):\n";
    for (int i = 0; i < n; ++i) {
        if (!(std::cin >> b[i])) {
            std::cerr << "Erro ao ler b[" << i << "].\n";
            return 1;
        }
    }

    double eps = EPS_PADRAO;
    std::cout << "Informe a precisao eps (ex: 1e-4): ";
    if (!(std::cin >> eps) || eps <= 0.0) {
        std::cerr << "Precisao invalida.\n";
        return 1;
    }

    // DiagnosticoConvergencia diag = analisar_convergencia(A);
    // imprimir_diagnostico(diag);
    //
    // auto resultados = executar_metodos(A, b, eps);
    // quadro_resposta(resultados);
    // quadro_comparativo(resultados);
    // analise_fisica(resultados);

    return 0;
}
