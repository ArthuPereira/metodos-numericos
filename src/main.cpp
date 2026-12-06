#include "../include/criterios.h"
#include "../include/relatorio.h"
#include "../include/sistema.h"

#include <iostream>
#include <string>

namespace {

void imprimir_ajuda(const char* prog) {
    std::cout << "Uso:\n"
              << "  " << prog << "                Execucao interativa (teste padrao + entrada do usuario)\n"
              << "  " << prog << " --padrao       Executa apenas o teste padrao e atualiza os CSVs\n"
              << "  " << prog << " --testes       Executa bateria comparativa em massa (sem alterar CSVs)\n"
              << "  " << prog << " --csv [pasta]  Gera apenas os CSVs do teste padrao (padrao: saida)\n"
              << "  " << prog << " --help         Exibe esta ajuda\n";
}

void executar_e_relatar(
    const Matriz& A,
    const Vetor& b,
    double eps,
    const std::string& pasta_csv = "saida"
) {
    const DiagnosticoConvergencia diag = analisar_convergencia(A);
    imprimir_diagnostico(diag);

    const auto resultados = executar_metodos(A, b, eps, ITMAX_PADRAO, true);
    quadro_resposta(resultados);
    quadro_comparativo(resultados);
    analise_fisica(resultados);
    gerar_csvs(A, b, resultados, pasta_csv);
}

}  // namespace

int main(int argc, char* argv[]) {
    if (argc >= 2) {
        const std::string flag = argv[1];
        if (flag == "--help" || flag == "-h") {
            imprimir_ajuda(argv[0]);
            return 0;
        }
        if (flag == "--csv") {
            const std::string pasta = (argc >= 3) ? argv[2] : "saida";
            const Matriz A = matriz_padrao();
            const Vetor b = vetor_b_padrao();
            const auto resultados = executar_metodos(A, b, EPS_PADRAO, ITMAX_PADRAO, true);
            gerar_csvs(A, b, resultados, pasta);
            return 0;
        }
        if (flag == "--padrao") {
            executar_e_relatar(matriz_padrao(), vetor_b_padrao(), EPS_PADRAO);
            return 0;
        }
        if (flag == "--testes") {
            const auto lote = executar_lote(gerar_casos_lote(), EPS_PADRAO);
            quadro_comparativo_lote(lote, EPS_PADRAO);
            return 0;
        }
        std::cerr << "Opcao desconhecida: " << flag << "\n";
        imprimir_ajuda(argv[0]);
        return 1;
    }

    std::cout << "Sistema linear A * d = b  (Limite seguro: |d_i| <= "
              << LIMITE_DESLOCAMENTO << " cm)\n"
              << "Metodos: Gauss-Jacobi | Gauss-Seidel\n\n";

    executar_e_relatar(matriz_padrao(), vetor_b_padrao(), EPS_PADRAO);

    while (true) {
        int n = 0;
        std::cout << "\nInforme a ordem n do sistema [0 para encerrar]: ";
        if (!(std::cin >> n) || n <= 0) {
            break;
        }

        Matriz A(static_cast<std::size_t>(n), Vetor(static_cast<std::size_t>(n), 0.0));
        Vetor b(static_cast<std::size_t>(n), 0.0);

        std::cout << "\nInforme os termos da matriz A (" << n << "x" << n << "):\n";
        for (int i = 0; i < n; ++i) {
            for (int j = 0; j < n; ++j) {
                if (!(std::cin >> A[i][j])) {
                    std::cerr << "Erro ao ler A[" << i << "][" << j << "].\n";
                    return 1;
                }
            }
        }

        std::cout << "\nInforme os termos do vetor b (" << n << " valores):\n";
        for (int i = 0; i < n; ++i) {
            if (!(std::cin >> b[i])) {
                std::cerr << "Erro ao ler b[" << i << "].\n";
                return 1;
            }
        }

        double eps = EPS_PADRAO;
        std::cout << "\nInforme a precisao eps (ex: 1e-4): ";
        if (!(std::cin >> eps) || eps <= 0.0) {
            std::cerr << "Precisao invalida.\n";
            return 1;
        }

        std::cout << "\n";
        executar_e_relatar(A, b, eps);
    }

    return 0;
}
