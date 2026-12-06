# Guia Integrado de Estudo e Roteiro de Apresentação — Tema 2

Este documento contêm a fundamentação matemática e física do problema, o significado de cada arquivo CSV gerado em `saida/`, junto de interpretações dos 4 gráficos de `ferramentas/graficos.py`.

---

## Parte 1 — Fundamentos Matemáticos e Físicos do Modelo

O comportamento mecânico de uma estrutura discretizada em $n$ partes interligadas é modelado pelo sistema linear:

$$A \mathbf{d} = \mathbf{b}$$

- $A = [a_{ij}] \in \mathbb{R}^{n \times n}$: **matriz de rigidez (ou acoplamento)** da estrutura.
- $\mathbf{b} = [b_1, \dots, b_n]^T \in \mathbb{R}^n$: **vetor de carregamentos** (forças externas aplicadas).
- $\mathbf{d} = [d_1, \dots, d_n]^T \in \mathbb{R}^n$: **vetor de deslocamentos resultantes** (em $\text{cm}$), obtido por $\mathbf{d} = A^{-1}\mathbf{b}$.

No sistema padrão de calibração:

$$A = \begin{bmatrix} 5 & 3 & 1 \\ 5 & 6 & 1 \\ 1 & 6 & 7 \end{bmatrix}, \qquad \mathbf{b} = \begin{bmatrix} 1 \\ 2 \\ 3 \end{bmatrix}, \qquad \varepsilon = 10^{-4}$$

### 1.1. Acoplamento na Matriz $A$
Escrevendo a $i$-ésima equação do sistema:

$$a_{i1} d_1 + \dots + a_{ii} d_i + \dots + a_{in} d_n = b_i$$

- **$a_{ii} d_i$ (diagonal):** rigidez direta da parte $i$ — resistência elástica própria ao seu deslocamento.
- **$a_{ij} d_j$ ($j \neq i$, fora da diagonal):** **acoplamento estrutural** — força interna transmitida à parte $i$ pelo movimento da parte $j$ por estarem fisicamente conectadas.
- Se $A$ fosse diagonal ($a_{ij} = 0$ para $i \neq j$), as partes seriam independentes (desacopladas) e $d_i = b_i / a_{ii}$.

### 1.2. Flexibilidade e Derivada Parcial $\dfrac{\partial d_i}{\partial b_j} = (A^{-1})_{ij}$
Expandindo $\mathbf{d} = A^{-1}\mathbf{b}$ com $c_{ij} = (A^{-1})_{ij}$:

$$d_i = c_{i1} b_1 + c_{i2} b_2 + \dots + c_{ij} b_j + \dots + c_{in} b_n \implies \frac{\partial d_i}{\partial b_j} = c_{ij} = (A^{-1})_{ij}$$

Por ser um modelo linear, **o código não precisa calcular derivadas numericamente**: resolver $A\mathbf{x} = \mathbf{e}_j$ (força unitária apenas em $b_j$) já produz diretamente a coluna $j$ da **matriz de flexibilidade** $A^{-1}$, cujas entradas medem quanto $d_i$ varia por unidade de força aplicada em $b_j$.

### 1.3. Linearidade e Sobrecarga Proporcional
Pela homogeneidade do sistema linear, multiplicar todas as cargas por $\lambda > 0$ multiplica todos os deslocamentos pelo mesmo fator:

$$\mathbf{d}(\lambda \mathbf{b}) = A^{-1}(\lambda \mathbf{b}) = \lambda \mathbf{d}(\mathbf{b})$$

### 1.4. Critério Físico de Segurança
A segurança estrutural é avaliada por $\|\mathbf{d}\|_\infty = \max_{1 \le i \le n} |d_i|$:
- $\|\mathbf{d}\|_\infty \le 0{,}4\text{ cm}$: **estrutura segura**.
- $\|\mathbf{d}\|_\infty > 0{,}4\text{ cm}$: **dano grave**, sendo $i^* = \arg\max_i |d_i|$ a **parte crítica**.

### 1.5. Autovalores, Raio Espectral e Convergência Iterativa
Gauss-Jacobi e Gauss-Seidel têm a forma $\mathbf{x}^{(k)} = C\mathbf{x}^{(k-1)} + \mathbf{g}$, de modo que o erro $\mathbf{e}^{(k)} = \mathbf{x}^{(k)} - \mathbf{x}^*$ evolui por $\mathbf{e}^{(k)} = C^k \mathbf{e}^{(0)}$. Decompondo $\mathbf{e}^{(0)} = \sum_m \gamma_m \mathbf{v}_m$ nos autovetores de $C$ (com $C\mathbf{v}_m = \lambda_m \mathbf{v}_m$):

$$\mathbf{e}^{(k)} = \sum_{m=1}^{n} \gamma_m \lambda_m^k \mathbf{v}_m$$

- **Raio espectral** $\rho(C) = \max_m |\lambda_m|$: o método converge para qualquer chute inicial se, e somente se, $\rho(C) < 1$.
- **Inclinação em escala logarítmica:** para $k$ grande, $\log_{10}\|\mathbf{e}^{(k)}\| \approx k\log_{10}\rho(C) + \text{const}$ (quanto menor $\rho(C)$, mais íngreme a reta e menos iterações).
- **Critérios das Linhas ($\max \alpha_i < 1$) e de Sassenfeld ($\max \beta_i < 1$):** condições **suficientes** (não necessárias) que garantem $\rho(C) < 1$ sem precisar calcular autovalores.

---

## Parte 2 — Dados (CSVs), Gráficos e Interpretação dos Eventos

A cada execução (`./main`, `./main --padrao` ou `./main --csv saida`), os 6 CSVs em `saida/` são sobrescritos com os resultados daquela rodada e lidos por `ferramentas/graficos.py`.

---

### 2.1. Métricas Consolidadas (`resumo_padrao.csv`)

Consolida desempenho numérico, resíduos e diagnóstico físico por método (além de fornecer `eps` para a linha de referência do Gráfico 2).

| Coluna | Definição Matemática | Significado no Estudo do Movimento |
| :--- | :--- | :--- |
| `metodo` | `Gauss-Jacobi` ou `Gauss-Seidel`. | Identifica o esquema iterativo comparado. |
| `n` | Ordem do sistema ($A \in \mathbb{R}^{n \times n}$). | Número de partes acopladas da estrutura. |
| `eps` | Tolerância $\varepsilon > 0$ do erro relativo. | Precisão exigida na parada iterativa. |
| `iter_total` | $\sum_{j=1}^n k_j$ nas $n$ colunas de $A^{-1}$. | Custo computacional total da inversão. |
| `erro_final_max` | $\max_j \dfrac{\lVert \mathbf{x}^{(j,k_j)} - \mathbf{x}^{(j,k_j-1)} \rVert_\infty}{\lVert \mathbf{x}^{(j,k_j)} \rVert_\infty}$. | Maior erro relativo de parada entre as colunas ($\le \varepsilon$). |
| `residuo_inversa` | $\lVert A\tilde{A}^{-1} - I \rVert_\infty = \max_i \sum_j \lvert (A\tilde{A}^{-1} - I)_{ij} \rvert$. | Precisão global da matriz inversa numérica. |
| `residuo_sistema` | $\lVert A\tilde{\mathbf{d}} - \mathbf{b} \rVert_\infty$. | Desbalanço residual no equilíbrio de forças. |
| `max_deslocamento` | $\lVert \mathbf{d} \rVert_\infty = \max_i \lvert d_i \rvert$ (cm). | Maior deslocamento sofrido pela estrutura. |
| `parte_critica` | Índice $i^* = \arg\max_i \lvert d_i \rvert$. | Parte estrutural mais solicitada. |
| `convergiu` | `1` (sim) ou `0` (não). | Indica convergência em todas as $n$ colunas. |
| `dano_grave` | `1` se $\lVert \mathbf{d} \rVert_\infty > 0{,}4$, senão `0`. | Diagnóstico binário de segurança estrutural. |

---

### 2.2. Matriz Inversa e Mapa de Calor (`inversa_padrao.csv` → Gráfico 1)

| Coluna | Definição Matemática | Significado |
| :--- | :--- | :--- |
| `metodo` | `Gauss-Jacobi` ou `Gauss-Seidel`. | Permite verificar visualmente se ambos chegaram à mesma inversa. |
| `linha` | Índice $i \in \{1, \dots, n\}$. | Deslocamento observado $d_i$ (eixo Y do heatmap). |
| `coluna` | Índice $j \in \{1, \dots, n\}$. | Força aplicada $b_j$ (eixo X do heatmap). |
| `valor` | $c_{ij} = (\tilde{A}^{-1})_{ij} = \dfrac{\partial d_i}{\partial b_j}$. | Sensibilidade de $d_i$ à força $b_j$ (vermelho: $+$, azul: $-$, branco: $\approx 0$). |

**O que destacar na apresentação (sistema padrão):**
- **$(A^{-1})_{2,3} = 0{,}0000$:** a força $b_3$ não altera $d_2$ (subtraindo a 1ª equação da 2ª, $3d_2 = b_2 - b_1$ independe de $b_3$).
- **Maiores sensibilidades:** $c_{1,1} \approx +0{,}3529$, $c_{2,2} \approx +0{,}3333$ e $c_{2,1} \approx -0{,}3333$ (a parte 2 reage com mesma intensidade e sentidos opostos a $b_1$ e $b_2$).
- **Efeito compensatório em $d_3$:** $c_{3,2} \approx -0{,}2647 < 0$ mostra que $b_2$ reduz o deslocamento $d_3$ gerado por $b_1$ e $b_3$ (chave para entender o Gráfico 4).
- **Consistência entre métodos:** os dois painéis são idênticos até a 4ª casa decimal.

---

### 2.3. Convergência por Coluna (`historico_convergencia.csv` → Gráfico 2)

| Coluna | Definição Matemática | Significado |
| :--- | :--- | :--- |
| `metodo` | `Gauss-Jacobi` ou `Gauss-Seidel`. | Separa as curvas laranja (Jacobi) e verde (Seidel). |
| `coluna` | Índice $j \in \{1, \dots, n\}$ de $A\mathbf{x}^{(j)} = \mathbf{e}_j$. | Diferencia a trajetória de cada coluna da inversa. |
| `iteracao` | Passo $k \ge 1$. | Eixo X do gráfico. |
| `erro_abs` | $\lVert \mathbf{x}^{(k)} - \mathbf{x}^{(k-1)} \rVert_\infty$. | Variação absoluta máxima entre iterações consecutivas. |
| `erro_rel` | $\dfrac{\lVert \mathbf{x}^{(k)} - \mathbf{x}^{(k-1)} \rVert_\infty}{\lVert \mathbf{x}^{(k)} \rVert_\infty}$. | Eixo Y em escala logarítmica; critério de parada $\le \varepsilon$. |

**O que destacar na apresentação (sistema padrão):**
- **Retas em escala log:** confirmam convergência linear com taxa dada por $\log_{10} \rho(C)$.
- **Seidel (33 it.) vs. Jacobi (274 it.):** o uso imediato dos valores atualizados reduz drasticamente $\rho(C)$, tornando Gauss-Seidel cerca de **8x mais rápido**.
- **Critérios de convergência:** Linhas $= 1{,}0$ (não satisfeito) e Sassenfeld $= 0{,}8333$ (satisfeito). Gauss-Jacobi ainda converge porque o Critério das Linhas é apenas suficiente, mas o $\rho(C_J)$ próximo de $1$ explica sua lentidão (~90 iterações por coluna).
- **Coluna 3 de Seidel em 5 iterações:** projeção pequena de $\mathbf{e}_3$ no autovetor dominante de $C_{GS}$ (e $x_2^{(3)} = 0$) acelera drasticamente a parada dessa coluna.

---

### 2.4. Deslocamentos por Cenário (`deslocamentos_cenarios.csv` → Gráfico 3)

| Coluna | Definição Matemática | Significado |
| :--- | :--- | :--- |
| `cenario` | `Atual (1.0x)`, `Carga 0.5x`, `Carga 1.5x`, `Carga 2.0x`. | Regimes proporcionais de carga $\lambda \mathbf{b}$ (eixo X). |
| `metodo` | Método iterativo usado. | No Gráfico 3, prioriza-se Gauss-Seidel para não duplicar barras. |
| `indice` | Componente $i \in \{1, \dots, n\}$. | Identifica cada parte da estrutura individualmente. |
| `deslocamento` | Componente $d_i$ (cm, com sinal). | Intensidade e sentido do movimento. |
| `abs_deslocamento` | $\lvert d_i \rvert$ (cm). | Altura da barra comparada ao limite crítico. |
| `limite` | `0.4` cm. | Linha tracejada vermelha e base da zona de dano grave. |
| `dano_grave` | `1` se $\lvert d_i \rvert > 0{,}4$, senão `0`. | Define a cor da barra (azul = seguro; vermelho = dano grave). |

**O que destacar na apresentação (sistema padrão):**
- **`Atual (1.0x)`:** $|d_1| \approx 0{,}029$, $|d_2| \approx 0{,}333$, $|d_3| \approx 0{,}147\text{ cm}$ — **seguro**, mas $d_2$ já consome $83{,}3\%$ do limite.
- **`Carga 0.5x`:** todos os deslocamentos caem pela metade ($|d_2| \approx 0{,}167\text{ cm}$).
- **`Carga 1.5x` e `2.0x`:** falha **localizada** em $d_2$ ($0{,}500\text{ cm}$ e $0{,}667\text{ cm}$, barras vermelhas), enquanto $d_1$ e $d_3$ permanecem seguros.
- **Limiar exato de sobrecarga:** $\lambda_{\text{crit}} = 0{,}4 / (1/3) = 1{,}20$ (+20% de carga leva ao dano grave).

---

### 2.5. Análise de Sensibilidade (`sensibilidade_b.csv` e `sensibilidade_diag.csv` → Gráfico 4)

Ambas as varreduras atuam automaticamente sobre o índice da **parte crítica** $i^*$ da execução atual ($i^* = 2$ no sistema padrão).

#### Painel Esquerdo — `sensibilidade_b.csv` (variação da força $b_{i^*}$)

| Coluna | Definição Matemática | Significado |
| :--- | :--- | :--- |
| `indice_b` | Índice fixo $i^*$ da força perturbada. | Foca na força da parte crítica. |
| `valor_b` | Valor testado de $b_{i^*}$ (eixo X). | Intensidade do carregamento local. |
| `metodo` | `Gauss-Jacobi` ou `Gauss-Seidel`. | Verifica concordância entre os métodos. |
| `max_deslocamento` | $\lVert \mathbf{d}(b_{i^*}) \rVert_\infty$ (cm, eixo Y). | Resposta máxima da estrutura em função de $b_{i^*}$. |
| `parte_critica` | $\arg\max_i \lvert d_i(b_{i^*}) \rvert$. | Detecta troca da parte crítica (quinas na curva). |
| `iter_total` | Iterações totais para inverter $A$. | Constante nesta varredura, pois $A$ não muda. |
| `convergiu` / `dano_grave` | Indicadores binários (`0` ou `1`). | Filtram pontos válidos e delimitam a faixa segura. |

#### Painel Direito — `sensibilidade_diag.csv` (reforço estrutural em $a_{i^*, i^*}$)

| Coluna | Definição Matemática | Significado |
| :--- | :--- | :--- |
| `indice_diag` | Índice fixo $i^*$ da rigidez diagonal. | Componente estrutural reforçado ou degradado. |
| `valor_diag` | Novo valor de $a_{i^*,i^*}$ ($0{,}2\times$ a $2{,}0\times$, eixo X). | Rigidez local simulada. |
| `metodo` | `Gauss-Jacobi` ou `Gauss-Seidel`. | Compara estabilidade e custo iterativo de cada método. |
| `max_linhas` | $\max_i \alpha_i$ (Critério das Linhas). | Mede a dominância diagonal; diminui com o reforço. |
| `max_sassenfeld` | $\max_i \beta_i$ (Critério de Sassenfeld). | Condição suficiente para Gauss-Seidel. |
| `max_deslocamento` | $\lVert \mathbf{d}(a_{i^*,i^*}) \rVert_\infty$ (cm, eixo Y esquerdo). | Mostra a redução física do deslocamento com o reforço. |
| `iter_total` | Iterações totais (eixo Y direito). | Mostra a queda do custo numérico com o reforço. |
| `convergiu` / `dano_grave` | Indicadores binários (`0` ou `1`). | Marcam a fronteira de divergência e a rigidez mínima segura. |

**O que destacar na apresentação (sistema padrão):**
- **Formato em "V" no painel esquerdo ($b_2$):** $\max_i |d_i|$ é o envelope superior de funções afins em módulo. Reduzir $b_2 \to 0$ causa **dano paradoxal** ($|d_3| \approx 0{,}676\text{ cm}$): como $c_{3,2} < 0$, remover $b_2$ elimina o efeito compensatório sobre $d_3$, trocando a parte crítica de $d_2$ para $d_3$. Acima de $b_2 \approx 2{,}2$, volta a ocorrer dano grave em $d_2$.
- **Divergência à esquerda no painel direito ($a_{2,2}$ baixo):** perda de dominância diagonal leva $\rho(C) \ge 1$. Gauss-Seidel sobrevive até valores menores de $a_{2,2}$ que Gauss-Jacobi (Sassenfeld menos restritivo).
- **Ganho duplo do reforço estrutural ($a_{2,2}$ alto):** aumentar a rigidez reduz **fisicamente** $\max |d_i|$ abaixo de $0{,}4\text{ cm}$ e reduz **numericamente** o número de iterações (diminuindo $\rho(C)$).
