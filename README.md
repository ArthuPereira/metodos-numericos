# Métodos Numéricos I — Trabalho 2 (Sistemas Lineares)

Resolução de sistemas lineares $A \mathbf{d} = \mathbf{b}$ via cálculo da matriz inversa $A^{-1}$ pelos métodos iterativos de **Gauss-Jacobi** e **Gauss-Seidel**, com avaliação dos critérios de convergência (Linhas e Sassenfeld), análise física de deslocamentos (limite seguro $|d_i| \le 0{,}4\text{ cm}$), bateria de 20 casos comparativos e geração automática de CSVs e gráficos.

---

## 1. Compilação e Atalhos (`Makefile`)

Requisitos: compilador `g++` com suporte a **C++17** (e `python3` com `matplotlib` + `numpy`, ou ambiente `.venv`, apenas para gerar os gráficos).

```bash
make            # Compila o projeto e gera o binário ./main
make static     # Compila com linkagem estática (./main_static)
make run        # Compila (se necessário) e executa ./main no modo interativo
make testes     # Executa a bateria comparativa de 20 sistemas distintos (sem alterar CSVs)
make csv        # Gera os 6 CSVs do sistema padrão em saida/
make plot       # Plota os 4 gráficos PNG a partir dos CSVs atuais em saida/
make graficos   # Gera os CSVs do sistema padrão e plota os 4 gráficos PNG em saida/
make clean      # Remove os executáveis e os arquivos gerados em saida/
```

---

## 2. Modos de Execução

### Sinopse
```bash
./main                  # Modo interativo (sistema padrão + sistemas digitados pelo usuário)
./main --padrao         # Executa apenas o sistema padrão e atualiza os CSVs em saida/
./main --testes         # Executa a bateria de 20 sistemas distintos (n = 2..6), sem alterar CSVs
./main --csv [pasta]    # Gera apenas os CSVs do sistema padrão (padrão: saida)
./main --help           # Exibe a ajuda de uso
```

### 2.1. Execução Interativa (`./main`)
1. **Sistema padrão:** executa automaticamente o caso de calibração ($3\times 3$, $\varepsilon = 10^{-4}$):
   $$A = \begin{bmatrix} 5 & 3 & 1 \\ 5 & 6 & 1 \\ 1 & 6 & 7 \end{bmatrix}, \qquad \mathbf{b} = \begin{bmatrix} 1 \\ 2 \\ 3 \end{bmatrix}$$
   exibindo o diagnóstico de convergência, quadro resposta, quadro comparativo, análise física e atualizando os CSVs em `saida/`.
2. **Sistemas do usuário (em loop):** solicita ordem `n` (`0` para encerrar), matriz `A` ($n \times n$), vetor `b` ($n$ valores) e precisão `eps`. A cada execução, os CSVs em `saida/` são atualizados com os dados daquela rodada.

### 2.2. Execução via Redirecionamento / Pipe
```bash
# Resolve um sistema 2x2 e encerra com n=0
printf "2\n4 1\n1 3\n1 2\n1e-4\n0\n" | ./main
```

### 2.3. Bateria de 20 Casos Comparativos (`./main --testes` ou `make testes`)
Executa 20 sistemas distintos com ordens variadas ($n = 2, 3, 4, 5, 6$), agrupados em 4 blocos (Referência/Escalabilidade, Estruturas Clássicas, Fronteiras de Convergência e Dano/Sinais/Falhas), imprimindo um único quadro comparativo no terminal sem modificar `saida/`.

---

## 3. Legenda das Saídas no Terminal

- **`SEGURO`**: todos os deslocamentos satisfazem $|d_i| \le 0{,}4\text{ cm}$.
- **`DANO GRAVE`**: ao menos uma parte ultrapassa $|d_i| > 0{,}4\text{ cm}$ (a parte crítica $d_{i^*}$ é indicada).
- **`SIM (N)`**: método convergiu em todas as colunas de $A^{-1}$ gastando `N` iterações totais.
- **`NAO (diag)` / `DIAG. NULA`**: existe elemento nulo na diagonal principal ($a_{ii} = 0$).
- **`NAO (div)` / `DIVERGIU`**: valores não finitos ou $\|x\|_\infty > 10^{12}$ durante as iterações.
- **`NAO (max)`**: atingiu `ITMAX_PADRAO = 500` iterações sem alcançar o erro relativo $\le \varepsilon$.

---

## 4. Arquivos CSV e Gráficos (`saida/`)

A cada execução (`./main`, `--padrao` ou `--csv`), os 6 arquivos abaixo são atualizados em `saida/`:

| Arquivo CSV | Conteúdo | Gráfico gerado (`make graficos`) |
| :--- | :--- | :--- |
| `inversa_padrao.csv` | Entradas $(i, j)$ de $A^{-1}$ por método | `grafico_1_heatmap_inversa.png` |
| `historico_convergencia.csv` | Erro absoluto e relativo por iteração e coluna | `grafico_2_convergencia.png` |
| `resumo_padrao.csv` | Métricas globais, resíduos, $\varepsilon$ e status | Linha de referência $\varepsilon$ no Gráfico 2 |
| `deslocamentos_cenarios.csv` | $|d_i|$ na carga atual e em escalas ($0{,}5\times, 1{,}5\times, 2{,}0\times$) | `grafico_3_deslocamentos.png` |
| `sensibilidade_b.csv` | Varredura na força $b_{i^*}$ da parte crítica | `grafico_4_sensibilidade.png` (painel esquerdo) |
| `sensibilidade_diag.csv` | Varredura na rigidez diagonal $a_{i^*, i^*}$ | `grafico_4_sensibilidade.png` (painel direito) |

---

## 5. Estrutura do Projeto

```text
include/          Headers (.h): sistema, criterios, gauss_jacobi, gauss_seidel, relatorio, iterativo_utils
src/              Implementações (.cpp) e main.cpp
ferramentas/      Script Python (graficos.py) para geração dos 4 gráficos
saida/            CSVs e gráficos PNG gerados pela execução
Makefile          Automação de build, testes, CSVs e gráficos
```
