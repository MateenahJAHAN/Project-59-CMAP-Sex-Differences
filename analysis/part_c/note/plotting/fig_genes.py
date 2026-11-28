"""Genes that differ between cell lines with and without Y-gene or XIST expression."""

import json

import p59style as S
import matplotlib.pyplot as plt          # noqa: E402
import numpy as np                       # noqa: E402
from matplotlib.lines import Line2D      # noqa: E402

import layout as V                     # noqa: E402

FIG_H = 3.42
DARK = "#52514e"                         # autosomal genes at q < 0.05: neutral, marked by shape


def load(inputs):
    d = inputs / "part_c/genes"
    y = V.read_tsv(d / "genes_Y.tsv")
    x = V.read_tsv(d / "genes_XIST.tsv")
    summary = json.loads((d / "genes_summary.json").read_text())
    for frame, key in ((y, "Y"), (x, "XIST")):
        assert len(frame) == summary[key]["genes_tested"] and (frame.discovery_q < 0.05).sum() == summary[key]["q05"]
        frame["nlp"] = -np.log10(frame.discovery_p)
        frame["is_x"] = frame.chrom.astype(str) == "X"
        frame["par1"] = frame.par1.astype(bool)
        frame["hit"] = frame.discovery_q < 0.05
    return dict(y=y, x=x, summary=summary)


def volcano(ax, d, info, panel):
    rest = d[~d.hit]
    ax.scatter(rest.discovery_effect, rest.nlp, s=3, color=S.LIGHT, linewidth=0, rasterized=True, zorder=1)
    par = d[d.hit & d.par1]
    xo = d[d.hit & d.is_x & ~d.par1]
    au = d[d.hit & ~d.is_x]
    ax.scatter(au.discovery_effect, au.nlp, s=17, color=DARK, marker="D", edgecolor="white", linewidth=0.4, zorder=3)
    ax.scatter(xo.discovery_effect, xo.nlp, s=20, color=S.ORANGE, marker="s", edgecolor="white", linewidth=0.4, zorder=4)
    ax.scatter(par.discovery_effect, par.nlp, s=20, color=S.BLUE, edgecolor="white", linewidth=0.4, zorder=5)
    cut = d[d.hit].nlp.min()
    S.cutoff(ax, cut, "y", "q = 0.05", where=0.99)
    ax.axvline(0, color=S.TEXT2, linewidth=0.5, zorder=0)
    for row in d[d.hit].itertuples():
        info["rows"].append(dict(panel=panel, symbol=row.symbol, effect=float(row.discovery_effect),
                                 neg_log10_p=float(row.nlp), par1=bool(row.par1), x=bool(row.is_x)))
    ax.set_xlabel("Difference in log2 expression")
    return par, xo, au


def build(inputs):
    src = load(inputs)
    y, x, summary = src["y"], src["x"], src["summary"]
    info = dict(src=src, rows=[])
    fig = plt.figure(figsize=(S.FULL, FIG_H))
    left, bottom, top, gap = 0.52, 1.02, 0.46, 0.50
    width = (S.FULL - left - 0.06 - 2 * gap) / 3
    height = FIG_H - bottom - top
    axes = [fig.add_axes([(left + k * (width + gap)) / S.FULL, bottom / FIG_H, width / S.FULL, height / FIG_H])
            for k in range(3)]

    # A: Y contrast, discovery
    ax = axes[0]
    par, _, _ = volcano(ax, y, info, "A")
    ax.set_xlim(-1.25, 1.25)
    ax.set_ylim(0, 26)
    ax.set_ylabel("−log10 p")
    pick = par.sort_values("nlp", ascending=False).head(4)
    for row in pick.itertuples():
        ax.annotate(row.symbol, xy=(row.discovery_effect, row.nlp), xytext=(0.09, row.nlp), ha="left", va="center",
                    fontsize=6.5, color=S.TEXT,
                    arrowprops=dict(arrowstyle="-", color=S.TEXT2, linewidth=0.5, shrinkA=1, shrinkB=3))
    S.panel(ax, "A", "Without Y expression",
            f"{summary['Y']['genes_tested']:,} genes; male-labelled lines")

    # B: Y contrast, discovery against replication in other lines
    ax = axes[1]
    t = y[y.repA_tested.astype(bool)]
    rest = t[~t.hit]
    ax.scatter(rest.discovery_effect, rest.repA_effect, s=3, color=S.LIGHT, linewidth=0, rasterized=True, zorder=1)
    h = t[t.hit]
    ax.scatter(h.discovery_effect, h.repA_effect, s=20, color=S.BLUE, edgecolor="white", linewidth=0.4, zorder=5)
    ax.axhline(0, color=S.TEXT2, linewidth=0.5, zorder=0)
    ax.axvline(0, color=S.TEXT2, linewidth=0.5, zorder=0)
    ax.set_xlim(-1.25, 1.25)
    ax.set_ylim(-0.62, 0.62)
    ax.set_xlabel("Difference, discovery lines")
    ax.set_ylabel("Difference, other lines")
    for row in h.itertuples():
        info["rows"].append(dict(panel="B", symbol=row.symbol, discovery=float(row.discovery_effect),
                                 replication=float(row.repA_effect), replicated=bool(row.replicated)))
    S.panel(ax, "B", "The same genes in other lines",
            f"{summary['Y']['replicated']} of {summary['Y']['q05']} replicate")

    # C: XIST contrast, discovery
    ax = axes[2]
    par, xo, au = volcano(ax, x, info, "C")
    ax.set_xlim(-1.25, 1.25)
    ax.set_ylim(0, 15)
    for symbol, offset, ha in (("KDM5C", (34, 0), "left"), ("JPX", (29, 0), "left"), ("RPS4X", (-9, -16), "right")):
        row = xo[xo.symbol == symbol].iloc[0]
        ax.annotate(symbol, xy=(row.discovery_effect, row.nlp), xytext=offset, textcoords="offset points", ha=ha,
                    va="center", fontsize=6.5, color=S.TEXT,
                    arrowprops=dict(arrowstyle="-", color=S.TEXT2, linewidth=0.5, shrinkA=1, shrinkB=3))
    S.panel(ax, "C", "Without XIST expression",
            f"{summary['XIST']['genes_tested']:,} genes; female-labelled lines")

    for ax in axes:
        S.hgrid(ax)
    key = [Line2D([], [], linestyle="", marker="o", markersize=4.6, color=S.BLUE, markeredgecolor="white",
                  label="pseudoautosomal region 1, q < 0.05"),
           Line2D([], [], linestyle="", marker="s", markersize=4.4, color=S.ORANGE, markeredgecolor="white",
                  label="X-linked outside that region, q < 0.05"),
           Line2D([], [], linestyle="", marker="D", markersize=4.2, color=DARK, markeredgecolor="white",
                  label="autosomal, q < 0.05"),
           Line2D([], [], linestyle="", marker="o", markersize=2.6, color=S.LIGHT, label="other tested genes")]
    fig.legend(handles=key, loc="lower center", bbox_to_anchor=(0.5, 0.012), ncol=2, frameon=False, fontsize=7.2,
               columnspacing=1.8, handletextpad=0.5, labelcolor=S.TEXT)
    V.size_frame(fig)
    return fig, info
