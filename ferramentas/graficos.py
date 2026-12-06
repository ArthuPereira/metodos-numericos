#!/usr/bin/env python3
"""
Gera os 4 gráficos do 2º Trabalho de Métodos Numéricos I (Tema 2)
a partir dos CSVs produzidos em saida/.

Uso:
    python3 ferramentas/graficos_tema2.py [pasta_saida]
    uv run ferramentas/graficos_tema2.py [pasta_saida]
"""

import csv
import os
import sys
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


PASTA = sys.argv[1] if len(sys.argv) > 1 else "saida"
DPI = 180
LIMITE_PADRAO = 0.4

COR_JACOBI = "#d95f02"
COR_SEIDEL = "#1b9e77"
COR_SEGURO = "#2b8cbe"
COR_PERIGO = "#d7301f"


def ler_csv(caminho):
    """Lê um CSV e retorna lista de dicionários; retorna [] se não existir ou estiver vazio."""
    if not os.path.isfile(caminho):
        print(f"[aviso] Arquivo não encontrado: {caminho}")
        return []
    with open(caminho, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def parse_bool(valor):
    return str(valor).strip().lower() in {"1", "true", "sim", "yes"}


def obter_eps_padrao(pasta):
    linhas = ler_csv(os.path.join(pasta, "resumo_padrao.csv"))
    for row in linhas:
        try:
            eps = float(row["eps"])
            if eps > 0:
                return eps
        except (KeyError, ValueError):
            pass
    return None


def grafico_1_heatmap_inversa(pasta):
    """Gráfico 1: Heatmap da matriz inversa A^-1 (sensibilidade d = A^-1 * b)."""
    linhas = ler_csv(os.path.join(pasta, "inversa_padrao.csv"))
    if not linhas:
        print("[pular] inversa_padrao.csv sem dados para o Gráfico 1.")
        return

    por_metodo = defaultdict(list)
    for row in linhas:
        por_metodo[row["metodo"]].append(
            (int(row["linha"]), int(row["coluna"]), float(row["valor"]))
        )

    metodos = list(por_metodo.keys())
    n_met = len(metodos)
    fig, axes = plt.subplots(1, n_met, figsize=(5.5 * n_met, 4.8), squeeze=False)

    for idx, metodo in enumerate(metodos):
        ax = axes[0, idx]
        itens = por_metodo[metodo]
        min_idx = min(min(r, c) for r, c, _ in itens)
        offset = 1 if min_idx >= 1 else 0
        n = max(max(r, c) for r, c, _ in itens) + (0 if offset else 1)

        M = np.zeros((n, n), dtype=float)
        for r, c, v in itens:
            M[r - offset, c - offset] = v

        vmax = max(np.max(np.abs(M)), 1e-12)
        im = ax.imshow(M, cmap="RdBu_r", vmin=-vmax, vmax=vmax)

        for i in range(n):
            for j in range(n):
                val = M[i, j]
                cor_texto = "white" if abs(val) > 0.55 * vmax else "black"
                ax.text(
                    j,
                    i,
                    f"{val:+.4f}" if abs(val) > 1e-12 else "0.0000",
                    ha="center",
                    va="center",
                    color=cor_texto,
                    fontsize=10,
                    fontweight="bold",
                )

        ax.set_xticks(range(n))
        ax.set_yticks(range(n))
        ax.set_xticklabels([f"$b_{j+1}$" for j in range(n)])
        ax.set_yticklabels([f"$d_{i+1}$" for i in range(n)])
        ax.set_xlabel("Força aplicada ($b_j$)")
        ax.set_ylabel("Deslocamento afetado ($d_i$)")
        ax.set_title(f"$A^{{-1}}$ — {metodo}")
        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04, label="Sensibilidade $\\partial d_i / \\partial b_j$")

    fig.suptitle("Mapa de Calor da Matriz Inversa $A^{-1}$ (Sensibilidade)", fontsize=13, fontweight="bold")
    fig.tight_layout()
    destino = os.path.join(pasta, "grafico_1_heatmap_inversa.png")
    fig.savefig(destino, dpi=DPI)
    plt.close(fig)
    print(f"[ok] Gerado: {destino}")


def grafico_2_convergencia(pasta):
    """Gráfico 2: Curva de convergência por coluna em escala log (Jacobi vs Seidel)."""
    linhas = ler_csv(os.path.join(pasta, "historico_convergencia.csv"))
    if not linhas:
        print("[pular] historico_convergencia.csv sem dados para o Gráfico 2.")
        return

    series = defaultdict(list)
    for row in linhas:
        metodo = row["metodo"]
        col = int(row["coluna"])
        k = int(row["iteracao"])
        err_rel = float(row["erro_rel"])
        err_abs = float(row["erro_abs"])
        erro = err_rel if err_rel > 0 else err_abs
        if erro > 0:
            series[(metodo, col)].append((k, erro))

    if not series:
        print("[pular] Nenhum erro positivo encontrado em historico_convergencia.csv.")
        return

    fig, ax = plt.subplots(figsize=(8.8, 5.2))
    estilos_col = ["-", "--", ":", "-."]

    for (metodo, col), pontos in sorted(series.items()):
        pontos.sort(key=lambda p: p[0])
        ks = [p[0] for p in pontos]
        errs = [p[1] for p in pontos]

        is_seidel = "seidel" in metodo.lower()
        cor = COR_SEIDEL if is_seidel else COR_JACOBI
        estilo = estilos_col[(col - 1) % len(estilos_col)] if col >= 1 else estilos_col[col % len(estilos_col)]
        rotulo_col = col if col >= 1 else col + 1

        ax.plot(
            ks,
            errs,
            color=cor,
            linestyle=estilo,
            linewidth=2.2 if is_seidel else 1.7,
            alpha=0.95 if is_seidel else 0.85,
            label=f"{metodo} — Coluna {rotulo_col} ({ks[-1]} it.)",
        )

    eps = obter_eps_padrao(pasta)
    if eps is not None:
        ax.axhline(
            eps,
            color="#444444",
            linestyle="--",
            linewidth=1.2,
            label=f"Precisão $\\varepsilon = {eps:.0e}$",
        )

    ax.set_yscale("log")
    ax.set_xlabel("Iteração ($k$)")
    ax.set_ylabel("Erro (escala logarítmica)")
    ax.set_title("Convergência por Coluna de $A^{-1}$: Gauss-Jacobi vs Gauss-Seidel", fontweight="bold")
    ax.grid(True, which="both", linestyle=":", alpha=0.5)
    ax.legend(fontsize=8.5, ncol=2)

    fig.tight_layout()
    destino = os.path.join(pasta, "grafico_2_convergencia.png")
    fig.savefig(destino, dpi=DPI)
    plt.close(fig)
    print(f"[ok] Gerado: {destino}")


def grafico_3_deslocamentos(pasta):
    """Gráfico 3: Barras de |d_i| vs limite crítico (0,4 cm) por cenário."""
    linhas = ler_csv(os.path.join(pasta, "deslocamentos_cenarios.csv"))
    if not linhas:
        print("[pular] deslocamentos_cenarios.csv sem dados para o Gráfico 3.")
        return

    # Evita duplicar barras se ambos os métodos estiverem no CSV: prioriza Gauss-Seidel (ou primeiro encontrado)
    por_cenario = defaultdict(dict)
    limite = LIMITE_PADRAO
    for row in linhas:
        cenario = row["cenario"]
        metodo = row["metodo"]
        idx = int(row["indice"])
        abs_d = float(row["abs_deslocamento"])
        limite = float(row.get("limite", LIMITE_PADRAO) or LIMITE_PADRAO)
        chave_atual = por_cenario[cenario].get(idx)
        if chave_atual is None or "seidel" in metodo.lower():
            por_cenario[cenario][idx] = abs_d

    cenarios = list(por_cenario.keys())
    indices = sorted({idx for d in por_cenario.values() for idx in d.keys()})
    n_cen = len(cenarios)
    n_idx = len(indices)

    x = np.arange(n_cen)
    largura = 0.72 / max(n_idx, 1)

    fig, ax = plt.subplots(figsize=(max(7.5, 2.4 * n_cen), 5.0))
    max_y = limite * 1.25

    for pos, idx in enumerate(indices):
        valores = [por_cenario[c].get(idx, 0.0) for c in cenarios]
        max_y = max(max_y, max(valores) * 1.2)
        deslocamento_x = x + (pos - (n_idx - 1) / 2.0) * largura
        cores = [COR_PERIGO if v > limite else COR_SEGURO for v in valores]

        barras = ax.bar(
            deslocamento_x,
            valores,
            width=largura * 0.9,
            color=cores,
            edgecolor="#222222",
            linewidth=0.7,
            label=f"$|d_{idx}|$" if pos == 0 else None,
        )

        for barra, v in zip(barras, valores):
            ax.text(
                barra.get_x() + barra.get_width() / 2.0,
                v + max_y * 0.015,
                f"$d_{idx}$\n{v:.3f}",
                ha="center",
                va="bottom",
                fontsize=8.5,
                fontweight="bold" if v > limite else "normal",
                color=COR_PERIGO if v > limite else "#222222",
            )

    ax.axhline(limite, color=COR_PERIGO, linestyle="--", linewidth=2.0, label=f"Limite seguro ({limite:.1f} cm)")
    ax.axhspan(limite, max_y, color=COR_PERIGO, alpha=0.08, label="Zona de dano grave")

    ax.set_ylim(0, max_y)
    ax.set_xticks(x)
    ax.set_xticklabels(cenarios)
    ax.set_ylabel("Deslocamento absoluto $|d_i|$ (cm)")
    ax.set_title("Deslocamentos $|d_i|$ por Cenário vs Limite Crítico ($0{,}4$ cm)", fontweight="bold")
    ax.grid(True, axis="y", linestyle=":", alpha=0.5)

    # Legenda limpa de cores
    from matplotlib.patches import Patch
    handles = [
        Patch(facecolor=COR_SEGURO, edgecolor="#222222", label=f"Seguro ($|d_i| \\leq {limite:.1f}$ cm)"),
        Patch(facecolor=COR_PERIGO, edgecolor="#222222", label=f"Dano grave ($|d_i| > {limite:.1f}$ cm)"),
    ]
    ax.legend(handles=handles, loc="upper left", fontsize=9)

    fig.tight_layout()
    destino = os.path.join(pasta, "grafico_3_deslocamentos.png")
    fig.savefig(destino, dpi=DPI)
    plt.close(fig)
    print(f"[ok] Gerado: {destino}")


def grafico_4_sensibilidade(pasta):
    """Gráfico 4: Sensibilidade de max|d_i| (e iterações) variando b e a diagonal de A."""
    linhas_b = ler_csv(os.path.join(pasta, "sensibilidade_b.csv"))
    linhas_d = ler_csv(os.path.join(pasta, "sensibilidade_diag.csv"))

    if not linhas_b and not linhas_d:
        print("[pular] sensibilidade_b.csv e sensibilidade_diag.csv sem dados para o Gráfico 4.")
        return

    n_paineis = (1 if linhas_b else 0) + (1 if linhas_d else 0)
    fig, axes = plt.subplots(1, n_paineis, figsize=(6.5 * n_paineis, 4.8), squeeze=False)
    painel = 0

    if linhas_b:
        ax = axes[0, painel]
        painel += 1

        por_metodo = defaultdict(list)
        indice_b = linhas_b[0].get("indice_b", "2")
        for row in linhas_b:
            if parse_bool(row.get("convergiu", "1")):
                por_metodo[row["metodo"]].append(
                    (float(row["valor_b"]), float(row["max_deslocamento"]))
                )

        max_y = LIMITE_PADRAO * 1.25
        for metodo, pontos in por_metodo.items():
            pontos.sort(key=lambda p: p[0])
            xs = [p[0] for p in pontos]
            ys = [p[1] for p in pontos]
            max_y = max(max_y, max(ys) * 1.15)
            is_seidel = "seidel" in metodo.lower()
            ax.plot(
                xs,
                ys,
                color=COR_SEIDEL if is_seidel else COR_JACOBI,
                linestyle="-" if is_seidel else "--",
                linewidth=2.2,
                marker="o",
                markersize=4,
                label=metodo,
            )

        ax.axhline(LIMITE_PADRAO, color=COR_PERIGO, linestyle="--", linewidth=1.8, label="Limite (0,4 cm)")
        ax.axhspan(LIMITE_PADRAO, max_y, color=COR_PERIGO, alpha=0.08)
        ax.set_ylim(0, max_y)
        ax.set_xlabel(f"Valor da força $b_{{{indice_b}}}$")
        ax.set_ylabel("$\\max |d_i|$ (cm)")
        ax.set_title(f"Sensibilidade ao Carregamento ($b_{{{indice_b}}}$)", fontweight="bold")
        ax.grid(True, linestyle=":", alpha=0.5)
        ax.legend(fontsize=8.5)

    if linhas_d:
        ax = axes[0, painel]
        por_metodo = defaultdict(list)
        indice_diag = linhas_d[0].get("indice_diag", "2")
        for row in linhas_d:
            if parse_bool(row.get("convergiu", "1")):
                por_metodo[row["metodo"]].append(
                    (
                        float(row["valor_diag"]),
                        float(row["max_deslocamento"]),
                        int(row["iter_total"]),
                    )
                )

        ax_it = ax.twinx()
        max_y = LIMITE_PADRAO * 1.25
        deslocamento_plotado = False

        for metodo, pontos in por_metodo.items():
            pontos.sort(key=lambda p: p[0])
            xs = [p[0] for p in pontos]
            ds = [p[1] for p in pontos]
            its = [p[2] for p in pontos]
            max_y = max(max_y, max(ds) * 1.15)

            if not deslocamento_plotado:
                ax.plot(xs, ds, color=COR_SEGURO, linewidth=2.4, marker="o", markersize=4, label="$\\max |d_i|$ (cm)")
                deslocamento_plotado = True

            is_seidel = "seidel" in metodo.lower()
            ax_it.plot(
                xs,
                its,
                color=COR_SEIDEL if is_seidel else COR_JACOBI,
                linestyle=":" if is_seidel else "--",
                linewidth=1.8,
                marker="s",
                markersize=3.5,
                label=f"Iterações ({metodo})",
            )

        ax.axhline(LIMITE_PADRAO, color=COR_PERIGO, linestyle="--", linewidth=1.6, label="Limite (0,4 cm)")
        ax.axhspan(LIMITE_PADRAO, max_y, color=COR_PERIGO, alpha=0.08)
        ax.set_ylim(0, max_y)
        ax.set_xlabel(f"Rigidez diagonal $a_{{{indice_diag},{indice_diag}}}$")
        ax.set_ylabel("$\\max |d_i|$ (cm)", color=COR_SEGURO)
        ax_it.set_ylabel("Iterações totais", color="#444444")
        ax.set_title(f"Efeito do Reforço Estrutural ($a_{{{indice_diag},{indice_diag}}}$)", fontweight="bold")
        ax.grid(True, linestyle=":", alpha=0.5)

        h1, l1 = ax.get_legend_handles_labels()
        h2, l2 = ax_it.get_legend_handles_labels()
        ax.legend(h1 + h2, l1 + l2, loc="upper right", fontsize=8)

    fig.suptitle("Análise de Sensibilidade do Sistema Físico", fontsize=13, fontweight="bold")
    fig.tight_layout()
    destino = os.path.join(pasta, "grafico_4_sensibilidade.png")
    fig.savefig(destino, dpi=DPI)
    plt.close(fig)
    print(f"[ok] Gerado: {destino}")


def main():
    os.makedirs(PASTA, exist_ok=True)
    grafico_1_heatmap_inversa(PASTA)
    grafico_2_convergencia(PASTA)
    grafico_3_deslocamentos(PASTA)
    grafico_4_sensibilidade(PASTA)


if __name__ == "__main__":
    main()
