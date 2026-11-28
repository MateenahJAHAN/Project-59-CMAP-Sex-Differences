"""Cells with and without a Y read inside one cell line: A549 against two control lines."""

import json

import p59style as S
import matplotlib.pyplot as plt          # noqa: E402
import numpy as np                       # noqa: E402
from matplotlib.lines import Line2D      # noqa: E402

import layout as V                     # noqa: E402

LINES = ["NCI-H460", "LoVo", "A549"]     # the two lines whose Y-zero cells are sampling zeros, then A549
FIG_H = 3.28
JITTER_SEED = 591127                     # horizontal jitter of the dots only


def load(inputs):
    d = inputs / "part_c/within_line"
    genes = V.read_tsv(d / "w1_y_genes.tsv")
    means = V.read_tsv(d / "w1_means.tsv")
    groupings = V.read_tsv(d / "w3_control_groupings.tsv")
    par = V.read_tsv(d / "added_par_genes.tsv")
    par_summary = json.loads((d / "added_par_summary.json").read_text())
    assert set(means.line) == set(LINES) and set(par.line) == set(LINES)
    ctrl = groupings[groupings.grouping.str.startswith("ctrl")]
    assert (ctrl.groupby("line").size() == 20).all()
    return dict(genes=genes, means=means.set_index("line"), ctrl=ctrl, y=groupings[groupings.grouping == "Y"].set_index("line"),
                par=par[par.region == "PAR1"], par_summary=par_summary)


def dots(ax, rng, x, values, colour, size=13, alpha=1.0, width=0.16, z=3, marker="o"):
    xs = x + rng.uniform(-width, width, len(values))
    ax.scatter(xs, values, s=size, color=colour, alpha=alpha, marker=marker, edgecolor="white", linewidth=0.4, zorder=z)


def build(inputs):
    src = load(inputs)
    info = dict(src=src, rows=[])
    rng = np.random.default_rng(JITTER_SEED)
    fig = plt.figure(figsize=(S.FULL, FIG_H))
    left, bottom, top, gap = 0.58, 0.78, 0.46, 0.62
    width = (S.FULL - left - 0.06 - 2 * gap) / 3
    height = FIG_H - bottom - top
    axes = [fig.add_axes([(left + k * (width + gap)) / S.FULL, bottom / FIG_H, width / S.FULL, height / FIG_H])
            for k in range(3)]
    xs = np.arange(len(LINES))

    # A: Y genes that were not used to form the groups
    ax = axes[0]
    ax.axhline(0, color=S.TEXT2, linewidth=0.6)
    for x, name in zip(xs, LINES):
        dots(ax, rng, x - 0.2, src["ctrl"][src["ctrl"].line == name].w1_mean.to_numpy(), S.LIGHT, size=11, width=0.09, z=2)
        g = src["genes"][src["genes"].line == name]
        dots(ax, rng, x + 0.14, g.effect.to_numpy(), S.BLUE, width=0.07)
        m = src["means"].loc[name]
        ax.plot([x + 0.34, x + 0.34], [m.ci_lo, m.ci_hi], color=S.TEXT, linewidth=1.1, zorder=4)
        ax.scatter([x + 0.34], [m["mean"]], s=26, color=S.TEXT, marker="D", edgecolor="white", linewidth=0.5, zorder=5)
        info["rows"].append(dict(panel="A", line=name, mean=float(m["mean"]), ci_lo=float(m.ci_lo), ci_hi=float(m.ci_hi),
                                 genes=int(len(g))))
    a549 = src["means"].loc["A549"]
    ax.annotate(V.fmt_minus(f"{a549['mean']:.2f}"), xy=(2.34, a549["mean"]), xytext=(-9, 0), textcoords="offset points",
                ha="right", va="center", fontsize=7, color=S.TEXT)
    ax.set_ylim(-3.1, 0.75)
    ax.set_ylabel("log2 ratio: cells without a Y UMI / cells with one")
    S.panel(ax, "A", "Other Y genes", "not used to form the groups")

    # B: pseudoautosomal genes, with the spread of all other tested genes
    ax = axes[1]
    ax.axhline(0, color=S.TEXT2, linewidth=0.6)
    for x, name in zip(xs, LINES):
        s = src["par_summary"][name]
        ax.plot([x - 0.2, x - 0.2], [s["other_effect_p01"], s["other_effect_p99"]], color=S.LIGHT, linewidth=3.2,
                solid_capstyle="butt", zorder=2)
        g = src["par"][src["par"].line == name]
        dots(ax, rng, x + 0.14, g.effect.to_numpy(), S.BLUE, width=0.09)
        ax.scatter([x + 0.36], [s["par1_mean_effect"]], s=26, color=S.TEXT, marker="D", edgecolor="white", linewidth=0.5,
                   zorder=5)
        info["rows"].append(dict(panel="B", line=name, par1_genes=int(len(g)), mean=float(s["par1_mean_effect"])))
    ax.annotate(V.fmt_minus(f"{src['par_summary']['A549']['par1_mean_effect']:.2f}"),
                xy=(2.36, src["par_summary"]["A549"]["par1_mean_effect"]), xytext=(-3, 7), textcoords="offset points",
                ha="left", va="bottom", fontsize=7, color=S.TEXT)
    ax.set_ylim(-1.25, 0.75)
    S.panel(ax, "B", "Pseudoautosomal genes", "PAR1: a copy on X and on Y")

    # C: genes called at q < 0.05, for the Y grouping and for 20 control groupings
    ax = axes[2]
    for x, name in zip(xs, LINES):
        c = src["ctrl"][src["ctrl"].line == name].w2_n_q05.to_numpy()
        dots(ax, rng, x - 0.16, c, S.LIGHT, size=11, width=0.1, z=2)
        y = int(src["y"].loc[name].w2_n_q05)
        ax.scatter([x + 0.2], [y], s=26, color=S.BLUE, marker="D", edgecolor="white", linewidth=0.5, zorder=5)
        ax.annotate(f"{y}", xy=(x + 0.2, y), xytext=(6, 0), textcoords="offset points", ha="left", va="center",
                    fontsize=7, color=S.TEXT)
        info["rows"].append(dict(panel="C", line=name, y_grouping=y, control_median=float(np.median(c)),
                                 control_max=int(c.max())))
    ax.set_yscale("symlog", linthresh=10, linscale=0.6)
    ax.set_ylim(-0.8, 3000)
    ax.set_yticks([0, 10, 100, 1000], ["0", "10", "100", "1,000"])
    ax.set_ylabel("Genes at q < 0.05")
    S.panel(ax, "C", "Genes called different", "autosomal and X-linked")

    for ax in axes:
        ax.set_xticks(xs, LINES)
        ax.set_xlim(-0.55, 2.95 if ax is not axes[0] else 2.62)
        S.hgrid(ax)
    key = [Line2D([], [], linestyle="", marker="o", markersize=4.2, color=S.BLUE, markeredgecolor="white", label="one gene"),
           Line2D([], [], linestyle="-", linewidth=1.1, marker="D", markersize=4.6, color=S.TEXT, markeredgecolor="white",
                  label="mean (A: with 95% interval)"),
           Line2D([], [], linestyle="", marker="o", markersize=4, color=S.LIGHT, markeredgecolor="white",
                  label="one of 20 control groupings"),
           Line2D([], [], linestyle="-", linewidth=3.2, color=S.LIGHT, label="1st to 99th percentile, other autosomal and X genes"),
           Line2D([], [], linestyle="", marker="D", markersize=4.6, color=S.BLUE, markeredgecolor="white",
                  label="grouping on the Y genes")]
    fig.legend(handles=key, loc="lower center", bbox_to_anchor=(0.5, 0.012), ncol=3, frameon=False, fontsize=7.2,
               handlelength=1.8, columnspacing=1.6, labelcolor=S.TEXT)
    V.size_frame(fig)
    return fig, info
