# Guia e Roteiro de Apresentação — Tema 2

Este documento reúne o roteiro completo da apresentação (17 slides · ~15 minutos + 5 minutos para perguntas), organizado nos mesmos **6 blocos temáticos** dos slides, junto da fundamentação matemática, dos resultados reais do executável e da interpretação de cada gráfico gerado por `ferramentas/graficos.py`.

---

## Visão Geral dos Blocos (~2 min 30 s por bloco)

| Bloco | Tema | Slides | Conteúdo Principal |
| :---: | :--- | :---: | :--- |
| **01** | **Introdução** | 1 – 3 | Problema físico ($A\mathbf{d} = \mathbf{b}$), critério de segurança, sistema padrão e pilha tecnológica |
| **02** | **Arquitetura** | 4 – 6 | Diagrama de funções e estruturas, contrato comum (`sistema.h`), critérios e proteções |
| **03** | **Gauss-Jacobi** | 7 – 9 | Inversão coluna a coluna, formulação, implementação e execução real no caso padrão |
| **04** | **Gauss-Seidel** | 10 – 12 | Atualização *in-place*, quadro comparativo no console e convergência em escala logarítmica |
| **05** | **Interpretação** | 13 – 14 | Matriz inversa $A^{-1}$ como mapa de flexibilidade (Gráfico 1) e cenários de carga (Gráfico 3) |
| **06** | **Sensibilidade e Conclusão** | 15 – 17 | Varredura de $b_2$ e $a_{2,2}$ (Gráfico 4), síntese dos resultados e considerações finais |

---

## 01 · Introdução *(Slides 1 – 3)*

### Slide 1 — Capa: Sistemas Lineares e Deslocamentos
- **Objetivo:** abrir a apresentação situando o tema (resolução de sistemas lineares $A\mathbf{d} = \mathbf{b}$ via inversão matricial $A^{-1}$ com Gauss-Jacobi e Gauss-Seidel) e antecipar o percurso pelos 6 blocos.

### Slide 2 — O Problema Físico e o Sistema Padrão
- **Fundamentação:** o comportamento mecânico de uma estrutura discretizada em $n$ partes interligadas é modelado por:
  $$A \mathbf{d} = \mathbf{b} \implies \mathbf{d} = A^{-1}\mathbf{b}$$
  - **$A = [a_{ij}] \in \mathbb{R}^{n \times n}$:** matriz de rigidez e acoplamento. Na $i$-ésima equação ($a_{i1}d_1 + \dots + a_{ii}d_i + \dots + a_{in}d_n = b_i$), o termo diagonal **$a_{ii}d_i$** representa a rigidez própria da parte $i$, enquanto os termos fora da diagonal **$a_{ij}d_j$ ($j \neq i$)** representam forças internas transmitidas pelo movimento das demais partes conectadas. Se $A$ fosse diagonal, as partes seriam independentes ($d_i = b_i / a_{ii}$).
  - **$\mathbf{b} \in \mathbb{R}^n$:** vetor de carregamentos (forças externas).
  - **$\mathbf{d} \in \mathbb{R}^n$:** vetor de deslocamentos resultantes (em $\text{cm}$), avaliados em módulo por ocorrerem nos dois sentidos.
- **Critério físico de segurança:** avaliado pela norma infinito $\|\mathbf{d}\|_\infty = \max_{1 \le i \le n} |d_i|$:
  - $\|\mathbf{d}\|_\infty \le 0{,}40\text{ cm}$ → **movimento seguro**.
  - $\|\mathbf{d}\|_\infty > 0{,}40\text{ cm}$ → **dano grave**, sendo $i^* = \arg\max_i |d_i|$ a **parte crítica**.
- **Sistema padrão de calibração ($\varepsilon = 10^{-4}$):**
  $$A = \begin{bmatrix} 5 & 3 & 1 \\ 5 & 6 & 1 \\ 1 & 6 & 7 \end{bmatrix}, \qquad \mathbf{b} = \begin{bmatrix} 1 \\ 2 \\ 3 \end{bmatrix}$$

### Slide 3 — Tecnologias Utilizadas: Problema → Ferramenta
Conectar cada escolha tecnológica a um problema concreto resolvido no projeto:
- **C++17:** desempenho em cálculos iterativos, controle direto de precisão em `double` e organização modular em headers.
- **Makefile + Linkagem Estática:** compilação padronizada (`make`, `make static`, `make csv`, `make graficos`) e geração de executável portátil (`./main_static`) sem dependências dinâmicas.
- **Exportação em CSV (`saida/*.csv`):** desacopla o motor numérico em C++ da camada visual, gravando tabelas padronizadas a cada execução.
- **Python + NumPy + Matplotlib (`ferramentas/graficos.py`):** transforma os CSVs nos 4 gráficos de análise (heatmap de $A^{-1}$, convergência em escala log, cenários de carga e sensibilidade).

---

## 02 · Arquitetura *(Slides 4 – 6)*

### Slide 4 — Diagrama de Funções e Estruturas do Código
- **Ideia central:** em vez de implementar dois programas isolados para Gauss-Jacobi e Gauss-Seidel, o código foi estruturado em torno de **estruturas de dados compartilhadas** (`DiagnosticoConvergencia`, `ResultadoMetodo`, `IteracaoColuna`) consumidas por todas as rotinas de validação, cálculo, relatório e exportação.
- **Fluxo principal:**
  1. `analisar_convergencia()` chama `verificar_diagonal()`, `criterio_linhas()` e `criterio_sassenfeld()` e preenche `DiagnosticoConvergencia`.
  2. `gauss_jacobi()` e `gauss_seidel()` compartilham as proteções de `iterativo_utils.h` (`todos_finitos()`, `e_quadrada()`, `LIMITE_DIVERGENCIA`) e retornam o mesmo tipo `ResultadoMetodo` (com histórico opcional em `IteracaoColuna`).
  3. `finalizar_resultado()` calcula $\mathbf{d} = A^{-1}\mathbf{b}$, os resíduos e o indicador de dano grave em um único lugar, entregando dados prontos para `quadro_resposta()`, `quadro_comparativo()`, `analise_fisica()` e `gerar_csvs()`.

### Slide 5 — Contrato Comum em `include/sistema.h`
- **O que destacar no código:**
  - `ResultadoMetodo` concentra `A_inv`, `d`, `iter_por_col`, `iter_total`, `erro_final_max`, `residuo_inversa`, `residuo_sistema`, `max_deslocamento`, `parte_critica`, `convergiu`, `dano_grave` e `motivo_falha`.
  - `finalizar_resultado(r, A, b)` garante que ambos os métodos sejam avaliados sob exatamente as mesmas fórmulas de resíduo e segurança física, sem duplicação de código.

### Slide 6 — Validação Prévia e Proteções Compartilhadas
- **`include/criterios.h`:**
  - `verificar_diagonal(A)`: bloqueia divisão por zero ($a_{ii} = 0$) antes de iniciar iterações.
  - `criterio_linhas(A)`: calcula $\max_i \alpha_i = \max_i \left(\sum_{j \neq i} |a_{ij}| / |a_{ii}|\right)$.
  - `criterio_sassenfeld(A)`: calcula $\max_i \beta_i$.
- **`include/iterativo_utils.h`:**
  - `LIMITE_DIVERGENCIA = 1e12` e `todos_finitos(v)` interrompem divergências sem propagar `NaN`/`Inf` para o console ou CSVs.
- **Diagnóstico real da matriz padrão:**
  - Diagonal principal: **válida** ($a_{ii} \neq 0$).
  - Critério das Linhas: **$\max \alpha_i = 1{,}000$** (não satisfeito — condição suficiente, não necessária).
  - Critério de Sassenfeld: **$\max \beta_i = 0{,}833 < 1$** (satisfeito — garante convergência do Gauss-Seidel).

---

## 03 · Gauss-Jacobi *(Slides 7 – 9)*

### Slide 7 — Inversão Coluna a Coluna e Formulação de Jacobi
- **Inversão matricial:** como $A A^{-1} = I$, obtemos cada coluna $\mathbf{x}^{(j)}$ de $A^{-1}$ resolvendo $n$ sistemas independentes $A\mathbf{x}^{(j)} = \mathbf{e}_j$ ($j = 1, \dots, n$), onde $\mathbf{e}_j$ é a $j$-ésima coluna da matriz identidade. Com $A^{-1}$ montada, calculamos $\mathbf{d} = A^{-1}\mathbf{b}$.
- **Fórmula iterativa de Gauss-Jacobi (atualização simultânea):**
  $$x_i^{(k+1)} = \frac{1}{a_{ii}}\left(e_{j,i} - \sum_{m \neq i} a_{im} x_m^{(k)}\right), \qquad \mathbf{x}^{(0)} = \mathbf{0}$$
- **Critério de parada:** erro relativo na norma infinito
  $$\frac{\|\mathbf{x}^{(k)} - \mathbf{x}^{(k-1)}\|_\infty}{\|\mathbf{x}^{(k)}\|_\infty} \le \varepsilon \quad (\varepsilon = 10^{-4},\; \text{itmax} = 500)$$

### Slide 8 — Implementação do Núcleo Iterativo (`src/gauss_jacobi.cpp`)
- **Pontos-chave no código:**
  - **Linhas 41–48:** dois vetores distintos (`x_atual` e `x_prox`) garantem que todas as componentes da nova iteração leiam exclusivamente os valores da iteração anterior.
  - **Linhas 50–57:** guarda de divergência (`!todos_finitos(x_prox)` ou `norma_inf_vetor(x_prox) > LIMITE_DIVERGENCIA`) preserva a última iteração válida e registra `motivo_falha`.
  - **Linhas 73–76:** encerra a coluna assim que `erro_rel <= eps`.

### Slide 9 — Execução Real do Gauss-Jacobi no Caso Padrão
- **Dados reais de `./main --padrao` ($\varepsilon = 10^{-4}$):**
  - **Iterações totais:** `274` (por coluna: `93`, `92` e `89`).
  - **Erro relativo final máx.:** `9,789e-05` ($\le 10^{-4}$).
  - **Resíduo da inversa** $\|A\tilde{A}^{-1} - I\|_\infty$: `5,205e-04`.
  - **Resíduo do sistema** $\|A\tilde{\mathbf{d}} - \mathbf{b}\|_\infty$: `7,754e-05`.
  - **Deslocamentos:** $d_1 = -0{,}029407\text{ cm}$, **$d_2 = +0{,}333339\text{ cm}$** (parte crítica), $d_3 = +0{,}147065\text{ cm}$ → **SEGURO** ($\le 0{,}40\text{ cm}$).
- **Por que convergiu, mas exigiu 274 iterações?**
  - Na forma iterativa $\mathbf{x}^{(k)} = C\mathbf{x}^{(k-1)} + \mathbf{g}$, o erro evolui por $\mathbf{e}^{(k)} = C^k \mathbf{e}^{(0)}$ e converge para qualquer chute inicial se, e somente se, o **raio espectral** $\rho(C) = \max_m |\lambda_m| < 1$.
  - O Critério das Linhas falhou ($\alpha = 1{,}000$), mas é apenas condição **suficiente**. Como $\rho(C_J) < 1$, o método converge, porém com $\rho(C_J)$ próximo de $1$ — o que explica a queda lenta do erro (~91 iterações por coluna).

---

## 04 · Gauss-Seidel *(Slides 10 – 12)*

### Slide 10 — Atualização *In-Place* e Implementação (`src/gauss_seidel.cpp`)
- **Diferença matemática para Jacobi:**
  $$x_i^{(k+1)} = \frac{1}{a_{ii}}\left(e_{j,i} - \sum_{m < i} a_{im} x_m^{(k+1)} - \sum_{m > i} a_{im} x_m^{(k)}\right)$$
- **Diferença prática no código:**
  - Atualiza `x[i]` diretamente no próprio vetor, reaproveitando imediatamente os valores recém-calculados nas equações seguintes da mesma varredura.
  - Salva `const Vetor anterior = x;` antes do laço para restaurar o último estado válido em caso de divergência.

### Slide 11 — Quadro Comparativo no Console (`./main --padrao`)
| Método | Conv. | Iter. (por coluna) | Erro Máx. | Res. $A^{-1}$ | Res. Sist. | $\max|d_i|$ | Status |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Gauss-Jacobi** | SIM | 274 (93 · 92 · 89) | `9,789e-05` | `5,205e-04` | `7,754e-05` | `0,333339 cm` | SEGURO |
| **Gauss-Seidel** | SIM | **33** (14 · 14 · 5) | `6,104e-05` | `9,257e-05` | `4,652e-05` | `0,333313 cm` | SEGURO |

- **Destaques:**
  - **−88,0% iterações** no Gauss-Seidel (~8× mais rápido).
  - **Menores resíduos** tanto na inversa (`9,26e-5` vs. `5,21e-4`) quanto no sistema (`4,65e-5` vs. `7,75e-5`).
  - **Consistência física:** diferença máxima $\|d_{\text{Jacobi}} - d_{\text{Seidel}}\|_\infty = 2{,}57\times 10^{-5}\text{ cm}$, ambos confirmando movimento seguro (margem de `0,066687 cm`).

### Slide 12 — Comportamento da Convergência por Coluna (Gráfico 2)
- **Arquivo:** `saida/grafico_2_convergencia.png` (gerado a partir de `historico_convergencia.csv`).
- **O que explicar no gráfico:**
  - **Retas em escala logarítmica:** para $k$ grande, $\log_{10}\|\mathbf{e}^{(k)}\| \approx k\log_{10}\rho(C) + \text{const}$. A inclinação muito mais íngreme das curvas verdes (Seidel) frente às laranjas (Jacobi) evidencia visualmente o menor raio espectral do Gauss-Seidel.
  - **Coluna 3 de Seidel em apenas 5 iterações:** projeção pequena de $\mathbf{e}_3$ no autovetor dominante de $C_{GS}$ (somada ao fato de $x_2^{(3)} = 0$) acelera drasticamente a parada dessa coluna.
  - **Validação em sistemas variados:** no modo interativo (`./main`), o usuário pode variar $A$, $\mathbf{b}$ e $\varepsilon$ livremente, verificando convergência rápida sob dominância diagonal e tratamento seguro de falhas em casos de diagonal nula ou divergência.

---

## 05 · Interpretação: Flexibilidade e Cargas *(Slides 13 – 14)*

### Slide 13 — Matriz Inversa $A^{-1}$ como Mapa de Flexibilidade (Gráfico 1)
- **Arquivo:** `saida/grafico_1_heatmap_inversa.png` (gerado a partir de `inversa_padrao.csv`).
- **Fundamentação por combinação linear:** expandindo $\mathbf{d} = A^{-1}\mathbf{b}$ com $c_{ij} = (A^{-1})_{ij}$:
  $$d_i = c_{i1} b_1 + c_{i2} b_2 + c_{i3} b_3$$
  Cada entrada $c_{ij} = (A^{-1})_{ij}$ funciona como o **fator de influência (peso)** que indica quanto o deslocamento $d_i$ varia para cada unidade de força aplicada em $b_j$ (vermelho: aumento positivo; azul: efeito negativo/oposto; branco: sem influência).
- **O que destacar no sistema padrão:**
  - **Zero estrutural em $(A^{-1})_{2,3} = 0{,}0000$:** a força $b_3$ não altera $d_2$ (subtraindo a 1ª equação da 2ª, obtém-se $3d_2 = b_2 - b_1$, independente de $b_3$).
  - **Maiores influências:** $c_{1,1} \approx +0{,}3529$, $c_{2,2} \approx +0{,}3333$ e $c_{2,1} \approx -0{,}3333$ — a parte 2 reage com mesma intensidade e sentidos opostos a $b_1$ e $b_2$.
  - **Efeito compensatório em $c_{3,2} \approx -0{,}2647 < 0$:** aumentar $b_2$ **reduz** o deslocamento $d_3$ gerado por $b_1$ e $b_3$ (gancho direto para o Gráfico 4).
  - **Consistência entre métodos:** os dois painéis coincidem até a 4ª casa decimal.

### Slide 14 — Deslocamentos por Cenário e Limiar de Sobrecarga (Gráfico 3)
- **Arquivo:** `saida/grafico_3_deslocamentos.png` (gerado a partir de `deslocamentos_cenarios.csv`).
- **Fundamentação (linearidade):** multiplicar todas as cargas por um fator $\lambda > 0$ multiplica todos os deslocamentos na mesma proporção:
  $$\mathbf{d}(\lambda \mathbf{b}) = A^{-1}(\lambda \mathbf{b}) = \lambda \mathbf{d}(\mathbf{b})$$
- **O que destacar no sistema padrão:**
  - **`Atual (1.0x)`:** $|d_1| \approx 0{,}029\text{ cm}$, $|d_2| \approx 0{,}333\text{ cm}$, $|d_3| \approx 0{,}147\text{ cm}$ → **seguro**, mas $d_2$ já consome **83,3%** do limite de $0{,}40\text{ cm}$ (folga de apenas $0{,}0667\text{ cm}$).
  - **`Carga 0.5x`:** todos os deslocamentos caem pela metade ($|d_2| \approx 0{,}167\text{ cm}$).
  - **Limiar exato de sobrecarga:** $\lambda_{\text{crit}} = 0{,}4 / (1/3) = 1{,}20$ — bastam **+20% de carga** para romper o limite.
  - **`Carga 1.5x` e `2.0x`:** falha **localizada** exclusivamente em $d_2$ ($0{,}500\text{ cm}$ e $0{,}667\text{ cm}$, barras vermelhas), enquanto $d_1$ e $d_3$ seguem seguros.

---

## 06 · Sensibilidade e Conclusão *(Slides 15 – 17)*

### Slide 15 — Sensibilidade à Força $b_2$ e à Rigidez Diagonal $a_{2,2}$ (Gráfico 4)
- **Arquivo:** `saida/grafico_4_sensibilidade.png` (gerado a partir de `sensibilidade_b.csv` e `sensibilidade_diag.csv`, ambos atuando automaticamente sobre a parte crítica $i^* = 2$).
- **Painel esquerdo — Variação da força $b_2$ (curva em "V"):**
  - $\max_i |d_i|$ forma o envelope superior de retas em módulo; as quinas indicam troca da parte crítica.
  - **Dano paradoxal ao reduzir $b_2 \to 0$:** remover $b_2$ elimina o efeito compensatório ($c_{3,2} < 0$) visto no Gráfico 1 e faz $|d_3|$ subir para $\approx 0{,}676\text{ cm}$, trocando a parte crítica de $d_2$ para $d_3$.
  - Acima de $b_2 \approx 2{,}2$, o dano grave volta a ocorrer em $d_2$.
  - Como a matriz $A$ não muda nessa varredura, o número de iterações permanece constante.
- **Painel direito — Variação da rigidez diagonal $a_{2,2}$:**
  - **À esquerda ($a_{2,2}$ baixo):** a perda de dominância diagonal leva $\rho(C) \ge 1$ e causa divergência. Gauss-Seidel sobrevive até valores menores de $a_{2,2}$ que Gauss-Jacobi (Sassenfeld menos restritivo).
  - **À direita ($a_{2,2}$ alto — ganho duplo):** reforçar a rigidez diagonal reduz **fisicamente** $\max |d_i|$ abaixo de $0{,}40\text{ cm}$ e reduz **numericamente** o número de iterações (diminuindo $\rho(C)$).

### Slide 16 — Síntese: Arquitetura, Métodos e Comportamento Físico
Amarrar o trabalho em três conclusões diretas:
1. **Arquitetura modular:** `ResultadoMetodo` e `DiagnosticoConvergencia` unificaram validação, resíduos, relatórios e CSVs, mantendo o núcleo C++17 separado da análise visual em Python.
2. **Superioridade do Gauss-Seidel:** 88,0% menos iterações (`33` vs. `274`), menores resíduos e maior margem de convergência sob redução de rigidez diagonal.
3. **Leitura física:** caso padrão seguro com margem estreita em $d_2$ (+20% leva a dano grave), forte acoplamento entre $b_2$ e $d_3$, e benefício duplo do reforço estrutural na diagonal.

### Slide 17 — Considerações Finais
- Fechamento conciso reforçando que ambos os métodos obtiveram $A^{-1}$ e confirmaram o movimento seguro no caso padrão, com destaque para a eficiência do Gauss-Seidel, seguido de abertura para perguntas.

---

## Apêndice — Referência dos CSVs Gerados em `saida/`

A cada execução (`./main`, `./main --padrao` ou `./main --csv saida`), os 6 arquivos abaixo são atualizados automaticamente e lidos por `ferramentas/graficos.py`:

| Arquivo CSV | Principais Colunas | Uso na Análise |
| :--- | :--- | :--- |
| `resumo_padrao.csv` | `metodo`, `n`, `eps`, `iter_total`, `erro_final_max`, `residuo_inversa`, `residuo_sistema`, `max_deslocamento`, `parte_critica`, `convergiu`, `dano_grave` | Métricas consolidadas e linha de referência $\varepsilon$ no Gráfico 2 |
| `inversa_padrao.csv` | `metodo`, `linha`, `coluna`, `valor` | Entradas $c_{ij} = (\tilde{A}^{-1})_{ij}$ para o Gráfico 1 (heatmap) |
| `historico_convergencia.csv` | `metodo`, `coluna`, `iteracao`, `erro_abs`, `erro_rel` | Curvas de erro relativo por coluna para o Gráfico 2 |
| `deslocamentos_cenarios.csv` | `cenario`, `metodo`, `indice`, `deslocamento`, `abs_deslocamento`, `limite`, `dano_grave` | Regimes `1.0x`, `0.5x`, `1.5x`, `2.0x` para o Gráfico 3 |
| `sensibilidade_b.csv` | `indice_b`, `valor_b`, `metodo`, `max_deslocamento`, `parte_critica`, `iter_total`, `convergiu`, `dano_grave` | Varredura da força $b_{i^*}$ no painel esquerdo do Gráfico 4 |
| `sensibilidade_diag.csv` | `indice_diag`, `valor_diag`, `metodo`, `max_linhas`, `max_sassenfeld`, `max_deslocamento`, `iter_total`, `convergiu`, `dano_grave` | Varredura da rigidez $a_{i^*,i^*}$ no painel direito do Gráfico 4 |
