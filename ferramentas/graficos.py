#!/usr/bin/env python3
"""Gera os 4 gráficos do Tema 2 a partir dos CSVs em saida/."""

import csv
import os
import sys
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np


PASTA = sys.argv[1] if len(sys.argv) > 1 else "saida"
DPI = 180
LIMITE_PADRAO = 0.4

COR_JACOBI = "#d95f02"
COR_SEIDEL = "#1b9e77"
COR_SEGURO = "#2b8cbe"
COR_PERIGO = "#d7301f"


def ler_csv(caminho):
    if not os.path.isfile(caminho):
        print(f"Arquivo não encontrado: {caminho}")
        return []
    with open(caminho, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def parse_bool(valor):
    return str(valor).strip().lower() in {"1", "true", "sim", "yes"}


def is_seidel(metodo):
    return "seidel" in metodo.lower()


def salvar_figura(fig, pasta, nome):
    fig.tight_layout()
    destino = os.path.join(pasta, nome)
    fig.savefig(destino, dpi=DPI)
    plt.close(fig)
    print(f"Gerado: {destino}")


def salvar_aviso(pasta, nome, titulo, mensagem):
    fig, ax = plt.subplots(figsize=(8.0, 4.4))
    ax.axis("off")
    ax.set_title(titulo, fontsize=12.5, fontweight="bold", pad=12)
    ax.text(
        0.5, 0.5, mensagem,
        ha="center", va="center",
        transform=ax.transAxes,
        fontsize=10.5,
        color="#333333",
        bbox=dict(boxstyle="round,pad=0.8", facecolor="#fff5f5", edgecolor=COR_PERIGO, linewidth=1.4),
    )
    salvar_figura(fig, pasta, nome)


def ler_resumo(pasta):
    resumo = {}
    for row in ler_csv(os.path.join(pasta, "resumo_padrao.csv")):
        metodo = row.get("metodo", "").strip()
        if not metodo:
            continue
        try:
            resumo[metodo] = {
                "convergiu": parse_bool(row.get("convergiu", "0")),
                "iter_total": int(float(row.get("iter_total", 0) or 0)),
                "max_deslocamento": float(row.get("max_deslocamento", 0.0) or 0.0),
                "residuo_sistema": float(row.get("residuo_sistema", 0.0) or 0.0),
                "eps": float(row.get("eps", 0.0) or 0.0),
            }
        except ValueError:
            pass
    return resumo


def formatar_celula(val):
    if abs(val) <= 1e-12:
        return "0.0000", False
    if abs(val) >= 1e4 or abs(val) < 1e-3:
        return f"{val:+.2e}", True
    return f"{val:+.4f}", False


def obter_eps_padrao(pasta):
    for info in ler_resumo(pasta).values():
        if info["eps"] > 0:
            return info["eps"]
    return None


def grafico_1_heatmap_inversa(pasta):
    linhas = ler_csv(os.path.join(pasta, "inversa_padrao.csv"))
    resumo = ler_resumo(pasta)
    if not linhas:
        salvar_aviso(
            pasta,
            "grafico_1_heatmap_inversa.png",
            "Mapa de Calor da Matriz Inversa $A^{-1}$",
            "Matriz inversa indisponível para o sistema atual\n"
            "(nenhum método executou iterações válidas — ex.: diagonal nula).",
        )
        return

    por_metodo = defaultdict(list)
    for row in linhas:
        por_metodo[row["metodo"]].append(
            (int(row["linha"]), int(row["coluna"]), float(row["valor"]))
        )

    metodos = list(por_metodo.keys())
    fig, axes = plt.subplots(1, len(metodos), figsize=(5.8 * len(metodos), 4.9), squeeze=False)
    algum_falhou = False

    for idx, metodo in enumerate(metodos):
        ax = axes[0, idx]
        itens = por_metodo[metodo]
        offset = 1 if min(min(r, c) for r, c, _ in itens) >= 1 else 0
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
                texto, cientifico = formatar_celula(val)
                tam_fonte = 8.0 if (cientifico or n >= 5) else 10.0
                ax.text(j, i, texto, ha="center", va="center", color=cor_texto, fontsize=tam_fonte, fontweight="bold")

        convergiu = resumo.get(metodo, {}).get("convergiu", True)
        if not convergiu:
            algum_falhou = True

        ax.set_xticks(range(n))
        ax.set_yticks(range(n))
        ax.set_xticklabels([f"$b_{j+1}$" for j in range(n)])
        ax.set_yticklabels([f"$d_{i+1}$" for i in range(n)])
        ax.set_xlabel("Força aplicada ($b_j$)")
        ax.set_ylabel("Deslocamento afetado ($d_i$)")
        if convergiu:
            ax.set_title(f"$A^{{-1}}$ — {metodo}")
        else:
            ax.set_title(f"$A^{{-1}}$ — {metodo}\n(NÃO CONVERGIU — última iteração)", color=COR_PERIGO, fontweight="bold")
        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04, label="Sensibilidade $\\partial d_i / \\partial b_j$")

    titulo_geral = "Mapa de Calor da Matriz Inversa $A^{-1}$ (Sensibilidade)"
    if algum_falhou:
        titulo_geral += " — ATENÇÃO: Sistema Não Convergiu"
    fig.suptitle(titulo_geral, fontsize=13, fontweight="bold")
    salvar_figura(fig, pasta, "grafico_1_heatmap_inversa.png")


def grafico_2_convergencia(pasta):
    linhas = ler_csv(os.path.join(pasta, "historico_convergencia.csv"))
    resumo = ler_resumo(pasta)
    if not linhas:
        salvar_aviso(
            pasta,
            "grafico_2_convergencia.png",
            "Convergência por Coluna de $A^{-1}$: Gauss-Jacobi vs Gauss-Seidel",
            "Histórico de iterações indisponível para o sistema atual\n"
            "(ex.: elemento nulo na diagonal principal impediu as iterações).",
        )
        return

    series = defaultdict(list)
    for row in linhas:
        err_rel = float(row["erro_rel"])
        err_abs = float(row["erro_abs"])
        erro = err_rel if err_rel > 0 else err_abs
        if erro > 0:
            series[(row["metodo"], int(row["coluna"]))].append((int(row["iteracao"]), erro))

    if not series:
        salvar_aviso(
            pasta,
            "grafico_2_convergencia.png",
            "Convergência por Coluna de $A^{-1}$: Gauss-Jacobi vs Gauss-Seidel",
            "Nenhum erro positivo finito registrado no histórico de iterações.",
        )
        return

    fig, ax = plt.subplots(figsize=(8.8, 5.2))
    estilos_col = ["-", "--", ":", "-."]
    handles_jacobi, labels_jacobi = [], []
    handles_seidel, labels_seidel = [], []
    todos_falharam = bool(resumo) and all(not info["convergiu"] for info in resumo.values())

    for (metodo, col), pontos in sorted(series.items()):
        pontos.sort(key=lambda p: p[0])
        ks = [p[0] for p in pontos]
        errs = [p[1] for p in pontos]

        seidel = is_seidel(metodo)
        cor = COR_SEIDEL if seidel else COR_JACOBI
        estilo = estilos_col[(col - 1) % len(estilos_col)] if col >= 1 else estilos_col[col % len(estilos_col)]
        rotulo_col = col if col >= 1 else col + 1
        status = "" if resumo.get(metodo, {}).get("convergiu", True) else " [falhou]"
        label = f"{metodo} — Coluna {rotulo_col} ({ks[-1]} it.{status})"

        (linha,) = ax.plot(
            ks, errs,
            color=cor,
            linestyle=estilo,
            linewidth=2.2 if seidel else 1.7,
            alpha=0.95 if seidel else 0.85,
            label=label,
        )
        if seidel:
            handles_seidel.append(linha)
            labels_seidel.append(label)
        else:
            handles_jacobi.append(linha)
            labels_jacobi.append(label)

    eps = obter_eps_padrao(pasta)
    if eps is not None:
        linha_eps = ax.axhline(eps, color="#444444", linestyle="--", linewidth=1.2)
        handles_jacobi.append(linha_eps)
        labels_jacobi.append(f"Precisão $\\varepsilon = {eps:.0e}$")

    ax.set_yscale("log")
    ax.set_xlabel("Iteração ($k$)")
    ax.set_ylabel("Erro (escala logarítmica)")
    titulo = "Convergência por Coluna de $A^{-1}$: Gauss-Jacobi vs Gauss-Seidel"
    if todos_falharam:
        titulo += " (NÃO CONVERGIU)"
    ax.set_title(titulo, fontweight="bold")
    ax.grid(True, which="both", linestyle=":", alpha=0.5)
    ax.legend(handles_jacobi + handles_seidel, labels_jacobi + labels_seidel, fontsize=8.5, ncol=2)

    salvar_figura(fig, pasta, "grafico_2_convergencia.png")


def grafico_3_deslocamentos(pasta):
    linhas = ler_csv(os.path.join(pasta, "deslocamentos_cenarios.csv"))
    if not linhas:
        resumo = ler_resumo(pasta)
        detalhes = [
            "Nenhum método convergiu para o sistema atual.",
            "Não é possível concluir os deslocamentos físicos |d_i|.",
        ]
        if resumo:
            detalhes.append("")
            for metodo, info in resumo.items():
                max_d = info["max_deslocamento"]
                max_d_str = f"{max_d:.3e} cm" if max_d > 0 else "N/A"
                detalhes.append(
                    f"• {metodo}: FALHOU ({info['iter_total']} it., último max|d_i| = {max_d_str})"
                )
        salvar_aviso(
            pasta,
            "grafico_3_deslocamentos.png",
            "Deslocamentos $|d_i|$ por Cenário vs Limite Crítico ($0{,}4$ cm)",
            "\n".join(detalhes),
        )
        return

    por_cenario = defaultdict(dict)
    limite = LIMITE_PADRAO
    for row in linhas:
        cenario = row["cenario"]
        idx = int(row["indice"])
        abs_d = float(row["abs_deslocamento"])
        limite = float(row.get("limite", LIMITE_PADRAO) or LIMITE_PADRAO)
        if idx not in por_cenario[cenario] or is_seidel(row["metodo"]):
            por_cenario[cenario][idx] = abs_d

    cenarios = list(por_cenario.keys())
    indices = sorted({idx for d in por_cenario.values() for idx in d})
    x = np.arange(len(cenarios))
    largura = 0.72 / max(len(indices), 1)

    fig, ax = plt.subplots(figsize=(max(7.5, 2.4 * len(cenarios)), 5.0))
    max_y = limite * 1.25

    for pos, idx in enumerate(indices):
        valores = [por_cenario[c].get(idx, 0.0) for c in cenarios]
        max_y = max(max_y, max(valores) * 1.2)
        deslocamento_x = x + (pos - (len(indices) - 1) / 2.0) * largura
        cores = [COR_PERIGO if v > limite else COR_SEGURO for v in valores]

        barras = ax.bar(
            deslocamento_x, valores,
            width=largura * 0.9,
            color=cores,
            edgecolor="#222222",
            linewidth=0.7,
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

    ax.axhline(limite, color=COR_PERIGO, linestyle="--", linewidth=2.0)
    ax.axhspan(limite, max_y, color=COR_PERIGO, alpha=0.08)
    ax.set_ylim(0, max_y)
    ax.set_xticks(x)
    ax.set_xticklabels(cenarios)
    ax.set_ylabel("Deslocamento absoluto $|d_i|$ (cm)")
    ax.set_title("Deslocamentos $|d_i|$ por Cenário vs Limite Crítico ($0{,}4$ cm)", fontweight="bold")
    ax.grid(True, axis="y", linestyle=":", alpha=0.5)

    handles = [
        Patch(facecolor=COR_SEGURO, edgecolor="#222222", label=f"Seguro ($|d_i| \\leq {limite:.1f}$ cm)"),
        Patch(facecolor=COR_PERIGO, edgecolor="#222222", label=f"Dano grave ($|d_i| > {limite:.1f}$ cm)"),
    ]
    ax.legend(handles=handles, loc="upper left", fontsize=9)

    salvar_figura(fig, pasta, "grafico_3_deslocamentos.png")


def _plotar_sensibilidade_b(ax, linhas_b):
    por_metodo = defaultdict(list)
    indice_b = linhas_b[0].get("indice_b", "2")
    todos_xs = []
    for row in linhas_b:
        val_b = float(row["valor_b"])
        todos_xs.append(val_b)
        if parse_bool(row.get("convergiu", "1")):
            por_metodo[row["metodo"]].append((val_b, float(row["max_deslocamento"])))

    max_y = LIMITE_PADRAO * 1.25
    for metodo, pontos in por_metodo.items():
        pontos.sort(key=lambda p: p[0])
        xs = [p[0] for p in pontos]
        ys = [p[1] for p in pontos]
        max_y = max(max_y, max(ys) * 1.15)

        seidel = is_seidel(metodo)
        ax.plot(
            xs, ys,
            color=COR_SEIDEL if seidel else COR_JACOBI,
            linestyle="-" if seidel else "--",
            linewidth=2.2,
            marker="o",
            markersize=4,
            label=metodo,
        )

    if not por_metodo and todos_xs:
        ax.set_xlim(min(todos_xs), max(todos_xs))
        ax.text(
            0.5, 0.5,
            f"Nenhum ponto convergiu\n(sistema divergente na faixa de $b_{{{indice_b}}}$ testada)",
            ha="center", va="center", transform=ax.transAxes,
            fontsize=9.5, color="#333333",
            bbox=dict(boxstyle="round,pad=0.5", facecolor="#fff5f5", edgecolor=COR_PERIGO, linewidth=1.1),
        )

    ax.axhline(LIMITE_PADRAO, color=COR_PERIGO, linestyle="--", linewidth=1.8, label="Limite (0,4 cm)")
    ax.axhspan(LIMITE_PADRAO, max_y, color=COR_PERIGO, alpha=0.08)
    ax.set_ylim(0, max_y)
    ax.set_xlabel(f"Valor da força $b_{{{indice_b}}}$")
    ax.set_ylabel("$\\max |d_i|$ (cm)")
    ax.set_title(f"Sensibilidade ao Carregamento ($b_{{{indice_b}}}$)", fontweight="bold")
    ax.grid(True, linestyle=":", alpha=0.5)
    ax.legend(fontsize=8.5)


def _plotar_sensibilidade_diag(ax, linhas_d):
    por_metodo = defaultdict(list)
    indice_diag = linhas_d[0].get("indice_diag", "2")
    todos_xs = []
    for row in linhas_d:
        val_d = float(row["valor_diag"])
        todos_xs.append(val_d)
        if parse_bool(row.get("convergiu", "1")):
            por_metodo[row["metodo"]].append(
                (val_d, float(row["max_deslocamento"]), int(row["iter_total"]))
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

        seidel = is_seidel(metodo)
        ax_it.plot(
            xs, its,
            color=COR_SEIDEL if seidel else COR_JACOBI,
            linestyle=":" if seidel else "--",
            linewidth=1.8,
            marker="s",
            markersize=3.5,
            label=f"Iterações ({metodo})",
        )

    if not por_metodo and todos_xs:
        ax.set_xlim(min(todos_xs), max(todos_xs))
        ax_it.set_yticks([])
        ax.text(
            0.5, 0.5,
            f"Nenhum ponto convergiu\n(mesmo variando $a_{{{indice_diag},{indice_diag}}}$ até $2\\times$)",
            ha="center", va="center", transform=ax.transAxes,
            fontsize=9.5, color="#333333",
            bbox=dict(boxstyle="round,pad=0.5", facecolor="#fff5f5", edgecolor=COR_PERIGO, linewidth=1.1),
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


def grafico_4_sensibilidade(pasta):
    linhas_b = ler_csv(os.path.join(pasta, "sensibilidade_b.csv"))
    linhas_d = ler_csv(os.path.join(pasta, "sensibilidade_diag.csv"))
    if not linhas_b and not linhas_d:
        salvar_aviso(
            pasta,
            "grafico_4_sensibilidade.png",
            "Análise de Sensibilidade do Sistema Físico",
            "Dados de sensibilidade indisponíveis para o sistema atual.",
        )
        return

    n_paineis = int(bool(linhas_b)) + int(bool(linhas_d))
    fig, axes = plt.subplots(1, n_paineis, figsize=(6.5 * n_paineis, 4.8), squeeze=False)

    painel = 0
    if linhas_b:
        _plotar_sensibilidade_b(axes[0, painel], linhas_b)
        painel += 1
    if linhas_d:
        _plotar_sensibilidade_diag(axes[0, painel], linhas_d)

    fig.suptitle("Análise de Sensibilidade do Sistema Físico", fontsize=13, fontweight="bold")
    salvar_figura(fig, pasta, "grafico_4_sensibilidade.png")


def main():
    os.makedirs(PASTA, exist_ok=True)
    grafico_1_heatmap_inversa(PASTA)
    grafico_2_convergencia(PASTA)
    grafico_3_deslocamentos(PASTA)
    grafico_4_sensibilidade(PASTA)


if __name__ == "__main__":
    main()
