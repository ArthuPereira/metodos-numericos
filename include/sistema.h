#ifndef SISTEMA_H
#define SISTEMA_H

#include <string>
#include <vector>

using Vetor  = std::vector<double>;
using Matriz = std::vector<Vetor>;

inline constexpr double LIMITE_DESLOCAMENTO = 0.4; // |d_i| > 0.4 cm -> dano grave
inline constexpr double EPS_PADRAO          = 1e-4;
inline constexpr int    ITMAX_PADRAO        = 500;

struct DiagnosticoConvergencia {
    bool diagonal_valida = true;     // nenhum a_ii == 0
    double max_linhas = 0.0;         // max alpha_i (Critério das Linhas)
    bool passa_linhas = false;       // max_linhas < 1
    double max_sassenfeld = 0.0;     // max beta_i (Critério de Sassenfeld)
    bool passa_sassenfeld = false;   // max_sassenfeld < 1
};

struct IteracaoColuna {
    int coluna = 0;                  // índice da coluna j (0..n-1)
    int k = 0;                       // número da iteração
    double erro_abs = 0.0;           // ||x^(k) - x^(k-1)||_inf
    double erro_rel = 0.0;           // erro_abs / ||x^(k)||_inf
};

struct ResultadoMetodo {
    std::string metodo;              // "Gauss-Jacobi" ou "Gauss-Seidel"
    int n = 0;
    double eps = EPS_PADRAO;
    Matriz A_inv;                    // matriz inversa n x n calculada
    Vetor d;                         // d = A_inv * b
    std::vector<int> iter_por_col;   // iterações gastas em cada coluna j
    int iter_total = 0;
    double erro_final_max = 0.0;     // maior erro de parada entre as n colunas
    double residuo_inversa = 0.0;    // ||A * A_inv - I||_inf
    double residuo_sistema = 0.0;    // ||A * d - b||_inf
    double max_deslocamento = 0.0;   // max |d_i|
    int parte_critica = -1;          // índice (1..n) da parte com maior |d_i|
    bool convergiu = false;
    bool dano_grave = false;         // max_deslocamento > LIMITE_DESLOCAMENTO
    std::string motivo_falha;        // preenchido se !convergiu
    std::vector<IteracaoColuna> historico; // opcional, usado nos CSVs/gráficos
};

// Dados padrão do item c)
Matriz matriz_padrao();
Vetor  vetor_b_padrao();

// Utilitários de álgebra linear
Vetor  multiplicar_matriz_vetor(const Matriz& M, const Vetor& v);
double norma_inf_vetor(const Vetor& v);
double calcular_residuo_sistema(const Matriz& A, const Vetor& d, const Vetor& b);
double calcular_residuo_inversa(const Matriz& A, const Matriz& A_inv);

// Finaliza métricas de um ResultadoMetodo (calcula d, resíduos e dano_grave)
void finalizar_resultado(ResultadoMetodo& r, const Matriz& A, const Vetor& b);

// Orquestração: executa Gauss-Jacobi e Gauss-Seidel para (A, b, eps)
std::vector<ResultadoMetodo> executar_metodos(
    const Matriz& A, const Vetor& b,
    double eps, int itmax = ITMAX_PADRAO,
    bool registrar_historico = false
);

// Item c): executa os métodos no sistema padrão
std::vector<ResultadoMetodo> teste_padrao(
    double eps = EPS_PADRAO,
    int itmax = ITMAX_PADRAO,
    bool registrar_historico = false
);

struct CasoTesteLote {
    std::string grupo;
    std::string nome;
    Matriz A;
    Vetor b;
};

struct ResultadoLote {
    std::string grupo;
    std::string nome;
    int n = 0;
    DiagnosticoConvergencia diag;
    ResultadoMetodo jacobi;
    ResultadoMetodo seidel;
};

std::vector<CasoTesteLote> gerar_casos_lote();
std::vector<ResultadoLote> executar_lote(
    const std::vector<CasoTesteLote>& casos,
    double eps = EPS_PADRAO,
    int itmax = ITMAX_PADRAO
);

#endif
