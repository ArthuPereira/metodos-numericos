#include "../include/relatorio.h"
#include "../include/criterios.h"

#include <cmath>
#include <cstdio>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace {

std::string fmt_fixo(double v, int casas = 6) {
    if (!std::isfinite(v)) return "NaN/Inf";
    std::ostringstream oss;
    oss << std::fixed << std::setprecision(casas) << v;
    return oss.str();
}

std::string fmt_sci(double v, int casas = 3) {
    if (!std::isfinite(v)) return "NaN/Inf";
    std::ostringstream oss;
    oss << std::scientific << std::setprecision(casas) << v;
    return oss.str();
}

double finito_ou_zero(double v) {
    return std::isfinite(v) ? v : 0.0;
}

bool matriz_finita(const Matriz& M) {
    if (M.empty()) return false;
    for (const Vetor& linha : M) {
        if (linha.size() != M.size()) return false;
        for (double v : linha) {
            if (!std::isfinite(v)) return false;
        }
    }
    return true;
}

std::size_t indice_critico_execucao(
    const std::vector<ResultadoMetodo>& resultados,
    std::size_t n
) {
    if (n == 0) return 0;

    int escolhido = -1;
    for (const ResultadoMetodo& r : resultados) {
        if (r.convergiu && r.parte_critica >= 1 && static_cast<std::size_t>(r.parte_critica) <= n) {
            escolhido = r.parte_critica - 1;
            if (r.metodo.find("Seidel") != std::string::npos) break;
        }
    }
    return (escolhido >= 0) ? static_cast<std::size_t>(escolhido) : 0;
}

FILE* abrir_csv(const std::string& pasta, const std::string& nome) {
    std::error_code ec;
    std::filesystem::create_directories(pasta, ec);
    const std::string caminho = pasta + "/" + nome;
    FILE* fp = std::fopen(caminho.c_str(), "w");
    if (!fp) {
        std::cerr << "[CSV] Erro ao abrir '" << caminho << "' para escrita.\n";
    }
    return fp;
}

void exportar_resumo(const std::vector<ResultadoMetodo>& resultados, const std::string& pasta) {
    FILE* fp = abrir_csv(pasta, "resumo_padrao.csv");
    if (!fp) return;

    std::fprintf(fp, "metodo,n,eps,iter_total,erro_final_max,residuo_inversa,residuo_sistema,max_deslocamento,parte_critica,convergiu,dano_grave\n");
    for (const ResultadoMetodo& r : resultados) {
        std::fprintf(fp, "%s,%d,%.12g,%d,%.12g,%.12g,%.12g,%.12g,%d,%d,%d\n",
                     r.metodo.c_str(), r.n, r.eps, r.iter_total,
                     finito_ou_zero(r.erro_final_max),
                     finito_ou_zero(r.residuo_inversa),
                     finito_ou_zero(r.residuo_sistema),
                     finito_ou_zero(r.max_deslocamento),
                     r.parte_critica,
                     static_cast<int>(r.convergiu),
                     static_cast<int>(r.dano_grave));
    }
    std::fclose(fp);
}

void exportar_inversa(const std::vector<ResultadoMetodo>& resultados, const std::string& pasta) {
    FILE* fp = abrir_csv(pasta, "inversa_padrao.csv");
    if (!fp) return;

    std::fprintf(fp, "metodo,linha,coluna,valor\n");
    for (const ResultadoMetodo& r : resultados) {
        if ((!r.convergiu && r.iter_total == 0) || !matriz_finita(r.A_inv)) continue;
        for (std::size_t i = 0; i < r.A_inv.size(); ++i) {
            for (std::size_t j = 0; j < r.A_inv[i].size(); ++j) {
                std::fprintf(fp, "%s,%zu,%zu,%.12g\n",
                             r.metodo.c_str(), i + 1, j + 1, r.A_inv[i][j]);
            }
        }
    }
    std::fclose(fp);
}

void exportar_historico(const std::vector<ResultadoMetodo>& resultados, const std::string& pasta) {
    FILE* fp = abrir_csv(pasta, "historico_convergencia.csv");
    if (!fp) return;

    std::fprintf(fp, "metodo,coluna,iteracao,erro_abs,erro_rel\n");
    for (const ResultadoMetodo& r : resultados) {
        for (const IteracaoColuna& it : r.historico) {
            if (!std::isfinite(it.erro_abs) || !std::isfinite(it.erro_rel)) continue;
            std::fprintf(fp, "%s,%d,%d,%.12g,%.12g\n",
                         r.metodo.c_str(), it.coluna + 1, it.k, it.erro_abs, it.erro_rel);
        }
    }
    std::fclose(fp);
}

void exportar_deslocamentos_cenarios(
    const Matriz& A,
    const Vetor& b,
    const std::vector<ResultadoMetodo>& resultados_base,
    double eps,
    const std::string& pasta
) {
    FILE* fp = abrir_csv(pasta, "deslocamentos_cenarios.csv");
    if (!fp) return;

    std::fprintf(fp, "cenario,metodo,indice,deslocamento,abs_deslocamento,limite,dano_grave\n");

    auto gravar = [&](const std::string& cenario, const std::vector<ResultadoMetodo>& res) {
        for (const ResultadoMetodo& r : res) {
            if (!r.convergiu) continue;
            for (std::size_t i = 0; i < r.d.size(); ++i) {
                if (!std::isfinite(r.d[i])) continue;
                const double abs_d = std::fabs(r.d[i]);
                std::fprintf(fp, "%s,%s,%zu,%.12g,%.12g,%.12g,%d\n",
                             cenario.c_str(), r.metodo.c_str(), i + 1,
                             r.d[i], abs_d, LIMITE_DESLOCAMENTO,
                             static_cast<int>(abs_d > LIMITE_DESLOCAMENTO));
            }
        }
    };

    gravar("Atual (1.0x)", resultados_base);

    const std::vector<std::pair<std::string, double>> escalas = {
        {"Carga 0.5x", 0.5},
        {"Carga 1.5x", 1.5},
        {"Carga 2.0x", 2.0}
    };
    for (const auto& [nome, fator] : escalas) {
        Vetor b_mod = b;
        for (double& v : b_mod) v *= fator;
        gravar(nome, executar_metodos(A, b_mod, eps, ITMAX_PADRAO, false));
    }

    std::fclose(fp);
}

void exportar_sensibilidade_b(
    const Matriz& A,
    const Vetor& b,
    std::size_t idx_critico,
    double eps,
    const std::string& pasta
) {
    FILE* fp = abrir_csv(pasta, "sensibilidade_b.csv");
    if (!fp) return;

    std::fprintf(fp, "indice_b,valor_b,metodo,max_deslocamento,parte_critica,iter_total,convergiu,dano_grave\n");

    const double base = b[idx_critico];
    const double amplitude = (base != 0.0) ? std::fabs(base) : 1.0;

    constexpr int PASSOS = 20;
    for (int p = 0; p <= PASSOS; ++p) {
        const double t = -1.0 + 2.0 * static_cast<double>(p) / PASSOS;
        const double novo_val = base + t * amplitude;

        Vetor b_mod = b;
        b_mod[idx_critico] = novo_val;

        const auto res = executar_metodos(A, b_mod, eps, ITMAX_PADRAO, false);
        for (const ResultadoMetodo& r : res) {
            const bool ok = r.convergiu && std::isfinite(r.max_deslocamento);
            std::fprintf(fp, "%zu,%.12g,%s,%.12g,%d,%d,%d,%d\n",
                         idx_critico + 1, novo_val, r.metodo.c_str(),
                         ok ? r.max_deslocamento : 0.0,
                         r.parte_critica, r.iter_total,
                         static_cast<int>(ok), static_cast<int>(ok && r.dano_grave));
        }
    }

    std::fclose(fp);
}

void exportar_sensibilidade_diag(
    const Matriz& A,
    const Vetor& b,
    std::size_t idx_critico,
    double eps,
    const std::string& pasta
) {
    FILE* fp = abrir_csv(pasta, "sensibilidade_diag.csv");
    if (!fp) return;

    std::fprintf(fp, "indice_diag,valor_diag,metodo,max_linhas,max_sassenfeld,max_deslocamento,iter_total,convergiu,dano_grave\n");

    const double base = A[idx_critico][idx_critico];
    const double sinal = (base < 0.0) ? -1.0 : 1.0;
    const double mag = (base != 0.0) ? std::fabs(base) : 1.0;

    constexpr int PASSOS = 18;
    for (int p = 0; p <= PASSOS; ++p) {
        const double fator = 0.2 + 1.8 * static_cast<double>(p) / PASSOS;
        const double novo_val = sinal * mag * fator;

        Matriz A_mod = A;
        A_mod[idx_critico][idx_critico] = novo_val;

        const DiagnosticoConvergencia diag = analisar_convergencia(A_mod);
        const auto res = executar_metodos(A_mod, b, eps, ITMAX_PADRAO, false);
        for (const ResultadoMetodo& r : res) {
            const bool ok = r.convergiu && std::isfinite(r.max_deslocamento);
            std::fprintf(fp, "%zu,%.12g,%s,%.12g,%.12g,%.12g,%d,%d,%d\n",
                         idx_critico + 1, novo_val, r.metodo.c_str(),
                         finito_ou_zero(diag.max_linhas),
                         finito_ou_zero(diag.max_sassenfeld),
                         ok ? r.max_deslocamento : 0.0,
                         r.iter_total,
                         static_cast<int>(ok), static_cast<int>(ok && r.dano_grave));
        }
    }

    std::fclose(fp);
}

}  // namespace

void imprimir_matriz(const Matriz& M, const std::string& titulo) {
    if (!titulo.empty()) std::cout << titulo << ":\n";
    for (const Vetor& linha : M) {
        std::cout << "  [";
        for (std::size_t j = 0; j < linha.size(); ++j) {
            std::cout << std::setw(12) << fmt_fixo(linha[j], 6);
            if (j + 1 < linha.size()) std::cout << " ";
        }
        std::cout << " ]\n";
    }
}

void imprimir_vetor(const Vetor& v, const std::string& titulo) {
    if (!titulo.empty()) std::cout << titulo << ":\n";
    for (std::size_t i = 0; i < v.size(); ++i) {
        std::cout << "  d_" << (i + 1) << " = " << std::setw(11) << fmt_fixo(v[i], 6)
                  << " cm  (|d_" << (i + 1) << "| = " << fmt_fixo(std::fabs(v[i]), 6)
                  << " cm)\n";
    }
}

void imprimir_diagnostico(const DiagnosticoConvergencia& diag) {
    std::cout << "=== Diagnostico de Convergencia ===\n";
    std::cout << "  Diagonal valida (a_ii != 0): " << (diag.diagonal_valida ? "SIM" : "NAO") << "\n";
    std::cout << "  Criterio das Linhas (max alpha): " << fmt_fixo(diag.max_linhas, 4)
              << " -> " << (diag.passa_linhas ? "SATISFEITO (< 1)" : "NAO SATISFEITO (>= 1)") << "\n";
    std::cout << "  Criterio de Sassenfeld (max beta): " << fmt_fixo(diag.max_sassenfeld, 4)
              << " -> " << (diag.passa_sassenfeld ? "SATISFEITO (< 1)" : "NAO SATISFEITO (>= 1)") << "\n\n";
}

void quadro_resposta(const std::vector<ResultadoMetodo>& resultados) {
    std::cout << "=== Quadro Resposta ===\n";
    for (const ResultadoMetodo& r : resultados) {
        std::cout << "\n[" << r.metodo << "] (n=" << r.n << ", eps=" << fmt_sci(r.eps, 1) << ")\n";
        if (!r.convergiu) {
            std::cout << "  Status: NAO CONVERGIU — " << r.motivo_falha << "\n";
            continue;
        }
        imprimir_matriz(r.A_inv, "  Matriz Inversa A^-1");
        std::cout << "\n";
        imprimir_vetor(r.d, "  Vetor de Deslocamentos d = A^-1 * b");
        std::cout << "\n";
        std::cout << "  Iteracoes totais: " << r.iter_total << " (por coluna:";
        for (int it : r.iter_por_col) std::cout << " " << it;
        std::cout << ")\n";
        std::cout << "  Residuo ||A*A^-1 - I||_inf: " << fmt_sci(r.residuo_inversa)
                  << " | Residuo ||A*d - b||_inf: " << fmt_sci(r.residuo_sistema) << "\n";
        std::cout << "  Maior deslocamento: |d_" << r.parte_critica << "| = "
                  << fmt_fixo(r.max_deslocamento, 6) << " cm -> "
                  << (r.dano_grave ? "DANO GRAVE (> 0.4 cm)" : "SEGURO (<= 0.4 cm)") << "\n";
    }
    std::cout << "\n";
}

void quadro_comparativo(const std::vector<ResultadoMetodo>& resultados) {
    std::cout << "=== Quadro Comparativo ===\n";
    std::cout << std::left
              << std::setw(16) << "Metodo"
              << std::setw(10) << "Conv."
              << std::setw(10) << "Iter."
              << std::setw(14) << "Erro Max"
              << std::setw(14) << "Res. A^-1"
              << std::setw(14) << "Res. Sist."
              << std::setw(14) << "max|d_i|"
              << "Status\n";
    std::cout << std::string(104, '-') << "\n";

    for (const ResultadoMetodo& r : resultados) {
        const std::string status = !r.convergiu
            ? "FALHOU"
            : (r.dano_grave ? "DANO GRAVE" : "SEGURO");
        std::cout << std::left
                  << std::setw(16) << r.metodo
                  << std::setw(10) << (r.convergiu ? "SIM" : "NAO")
                  << std::setw(10) << r.iter_total
                  << std::setw(14) << fmt_sci(r.erro_final_max)
                  << std::setw(14) << fmt_sci(r.residuo_inversa)
                  << std::setw(14) << fmt_sci(r.residuo_sistema)
                  << std::setw(14) << fmt_fixo(r.max_deslocamento, 6)
                  << status << "\n";
    }
    std::cout << "\n";
}

void quadro_comparativo_lote(const std::vector<ResultadoLote>& lote, double eps) {
    auto resumir_metodo = [](const ResultadoMetodo& r) -> std::string {
        if (r.convergiu) return "SIM (" + std::to_string(r.iter_total) + ")";
        if (r.motivo_falha.find("diagonal") != std::string::npos) return "NAO (diag)";
        if (r.motivo_falha.find("divergiu") != std::string::npos) return "NAO (div)";
        return "NAO (max)";
    };

    std::cout << "=== Quadro Comparativo (Bateria de " << lote.size()
              << " Testes, eps=" << fmt_sci(eps, 1) << ") ===\n\n";
    std::cout << std::left
              << std::setw(18) << "Caso"
              << std::setw(4)  << "n"
              << std::setw(9)  << "Linhas"
              << std::setw(9)  << "Sassen."
              << std::setw(14) << "Jacobi"
              << std::setw(14) << "Seidel"
              << std::setw(11) << "max|d_i|"
              << std::setw(7)  << "Crit."
              << "Status\n";
    std::cout << std::string(96, '-') << "\n";

    std::string grupo_anterior;
    for (const ResultadoLote& item : lote) {
        if (!grupo_anterior.empty() && item.grupo != grupo_anterior) {
            std::cout << std::string(96, '-') << "\n";
        }
        grupo_anterior = item.grupo;

        const ResultadoMetodo* ref = nullptr;
        if (item.seidel.convergiu) ref = &item.seidel;
        else if (item.jacobi.convergiu) ref = &item.jacobi;

        const std::string lin_str = item.diag.diagonal_valida ? fmt_fixo(item.diag.max_linhas, 3) : "-";
        const std::string sas_str = item.diag.diagonal_valida ? fmt_fixo(item.diag.max_sassenfeld, 3) : "-";
        const std::string max_d   = ref ? fmt_fixo(ref->max_deslocamento, 4) : "-";
        const std::string crit    = ref ? ("d_" + std::to_string(ref->parte_critica)) : "-";
        const std::string status  = !ref
            ? (item.diag.diagonal_valida ? "DIVERGIU" : "DIAG. NULA")
            : (ref->dano_grave ? "DANO GRAVE" : "SEGURO");

        std::cout << std::left
                  << std::setw(18) << item.nome
                  << std::setw(4)  << item.n
                  << std::setw(9)  << lin_str
                  << std::setw(9)  << sas_str
                  << std::setw(14) << resumir_metodo(item.jacobi)
                  << std::setw(14) << resumir_metodo(item.seidel)
                  << std::setw(11) << max_d
                  << std::setw(7)  << crit
                  << status << "\n";
    }
    std::cout << "\n";
}

void analise_fisica(const std::vector<ResultadoMetodo>& resultados) {
    std::cout << "=== Analise Fisica do Movimento ===\n";
    const ResultadoMetodo* ref = nullptr;
    for (const ResultadoMetodo& r : resultados) {
        if (r.convergiu) {
            ref = &r;
            if (r.metodo.find("Seidel") != std::string::npos) break;
        }
    }

    if (!ref) {
        std::cout << "  Nenhum metodo convergiu para o sistema informado; nao e possivel concluir o estado fisico.\n\n";
        return;
    }

    std::cout << "  Referencia (" << ref->metodo << "): parte critica = d_" << ref->parte_critica
              << " com |d_" << ref->parte_critica << "| = " << fmt_fixo(ref->max_deslocamento, 6)
              << " cm (limite seguro = " << fmt_fixo(LIMITE_DESLOCAMENTO, 2) << " cm).\n";
    if (ref->dano_grave) {
        std::cout << "  Conclusao: O deslocamento excede 0.4 cm -> HA RISCO DE DANO GRAVE NA ESTRUTURA.\n\n";
    } else {
        std::cout << "  Conclusao: Todos os deslocamentos permanecem <= 0.4 cm -> ESTRUTURA SEGURA.\n\n";
    }
}

void gerar_csvs(
    const Matriz& A,
    const Vetor& b,
    const std::vector<ResultadoMetodo>& resultados,
    const std::string& pasta
) {
    if (A.empty() || b.size() != A.size()) return;

    const double eps = resultados.empty() ? EPS_PADRAO : resultados.front().eps;

    bool tem_historico = !resultados.empty();
    for (const ResultadoMetodo& r : resultados) {
        if (r.historico.empty()) {
            tem_historico = false;
            break;
        }
    }

    const std::vector<ResultadoMetodo> com_hist =
        tem_historico ? resultados : executar_metodos(A, b, eps, ITMAX_PADRAO, true);

    const std::size_t idx_critico = indice_critico_execucao(com_hist, A.size());

    exportar_resumo(com_hist, pasta);
    exportar_inversa(com_hist, pasta);
    exportar_historico(com_hist, pasta);
    exportar_deslocamentos_cenarios(A, b, com_hist, eps, pasta);
    exportar_sensibilidade_b(A, b, idx_critico, eps, pasta);
    exportar_sensibilidade_diag(A, b, idx_critico, eps, pasta);

    std::cout << "[CSV] Arquivos atualizados em '" << pasta << "/'\n";
}
