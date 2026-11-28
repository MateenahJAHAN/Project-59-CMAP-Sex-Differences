"""Per-cell calls of Y loss in Tahoe-100M vehicle cells of known line."""

import json

import p59style as S
import matplotlib.pyplot as plt          # noqa: E402
import numpy as np                       # noqa: E402
from matplotlib.gridspec import GridSpec  # noqa: E402
from matplotlib.lines import Line2D      # noqa: E402

import layout as V                     # noqa: E402

BINS = ["<1,000", "1,000-1,999", "2,000-3,999", "4,000-7,999", ">=8,000"]
BIN_LABEL = ["<1", "1–2", "2–4", "4–8", "≥8"]
RAMP = ["#8fb8ea", "#6a9fe2", "#4687d9", "#2468bd", "#143f7a"]   # one hue, light to dark, for the ordered depth bins
CLASSES = ["Y-present", "A549", "outside", "Y-absent"]
COLOUR = {"Y-present": S.BLUE, "A549": S.GRAY, "outside": S.GRAY, "Y-absent": S.ORANGE}
MARKER = {"Y-present": "o", "A549": "D", "outside": "s", "Y-absent": "o"}
TARGETS = ["500", "1000", "2000", "4000", "full"]
CONTROL_LINES = ["NCI-H460", "LoVo", "A549"]
FIG_H = 7.0


def load(inputs):
    d = inputs / "part_c/percell"
    summary = json.loads((d / "e1_summary.json").read_text())
    lines = V.read_tsv(d / "e1_lines.tsv")
    plates = V.read_tsv(d / "e1_line_plate.tsv")
    roc = V.read_tsv(d / "e1_roc.tsv")
    kde = V.read_tsv(d / "e1_kde_training.tsv")
    thin = V.read_tsv(d / "e1_thinning.tsv", dtype={"target_depth": str})
    ctrl = V.read_tsv(d / "e1_six_autosomal_control.tsv")
    assert len(lines) == 50 and set(lines.reference_class) == set(CLASSES)
    assert (lines.reference_class == "Y-present").sum() == 15 and (lines.reference_class == "Y-absent").sum() == 28
    assert lines.loy_R2.between(0, 1).all() and set(roc.subset) == set(BINS) | {"all"}
    assert set(ctrl.line) == set(CONTROL_LINES)
    return dict(summary=summary, lines=lines, plates=plates, roc=roc, kde=kde, thin=thin, ctrl=ctrl)


def build(inputs):
    src = load(inputs)
    summary, lines, plates = src["summary"], src["lines"], src["plates"]
    roc, kde, thin, ctrl = src["roc"], src["kde"], src["thin"], src["ctrl"]
    thr = summary["R2"]["threshold"]
    info = dict(src=src, rows=[])
    fig = plt.figure(figsize=(S.FULL, FIG_H))
    gs = GridSpec(3, 24, figure=fig, height_ratios=[1.0, 1.08, 0.92], hspace=0.76, wspace=1.0,
                  left=0.075, right=0.985, top=0.951, bottom=0.074)

    # A: density of the per-cell score in the training cells, with the valley
    ax = fig.add_subplot(gs[0, 0:11])
    ax.plot(kde.score, kde.smoothed, color=S.TEXT, linewidth=1.1)
    ax.fill_between(kde.score, kde.smoothed, 1e-4, color=S.BAND, zorder=0)
    ax.set_yscale("log")
    ax.set_xlim(-0.15, 8)
    ax.set_ylim(2e-3, 5)
    S.cutoff(ax, thr, "x")
    ax.annotate(f"valley, {thr:.2f}", xy=(thr, 3.4e-3), xytext=(1.75, 9e-3), fontsize=7, color=S.TEXT2, ha="left",
                va="center", arrowprops=dict(arrowstyle="-", color=S.TEXT2, linewidth=0.5, shrinkA=1, shrinkB=2))
    ax.set_xlabel("Per-cell score (summed over 8 Y genes)")
    ax.set_ylabel("Density (log scale)")
    share0 = summary["M6_random_forest"]["share_LOY_label_in_fit"]
    ax.annotate(f"no Y UMI ({share0:.0%} of cells)", xy=(0.02, float(kde.smoothed.iloc[0])), xytext=(0.95, 2.6),
                fontsize=7, color=S.TEXT2, va="center",
                arrowprops=dict(arrowstyle="-", color=S.TEXT2, linewidth=0.5, shrinkB=2))
    ax.annotate("one or more Y UMIs", xy=(3.4, 0.55), fontsize=7, color=S.TEXT2, ha="center")
    S.panel(ax, "A", "Score and threshold",
            f"{summary['R2']['n_training_cells']:,} training cells from 15 Y-present lines")

    # B: ROC of the score for cells of Y-present against Y-absent lines, by depth
    ax = fig.add_subplot(gs[0, 13:20])
    ax.plot([0, 1], [0, 1], color=S.LIGHT, linewidth=0.7, linestyle=(0, (3, 2)))
    handles = []
    for b, lab, col in zip(BINS, BIN_LABEL, RAMP):
        r = roc[roc.subset == b].sort_values(["fpr", "tpr"])
        ax.plot(np.r_[0, r.fpr, 1], np.r_[0, r.tpr, 1], color=col, linewidth=1.3)
        auc = summary["M5_auc"][b]["auc_pooled_cells"]
        handles.append(Line2D([], [], color=col, linewidth=1.6, label=f"{lab}   {auc:.2f}"))
        info["rows"].append(dict(panel="B", subset=b, auc=auc))
    r = roc[roc.subset == "all"].sort_values(["fpr", "tpr"])
    ax.plot(np.r_[0, r.fpr, 1], np.r_[0, r.tpr, 1], color=S.TEXT, linewidth=1.0, linestyle=(0, (1, 1)))
    auc = summary["M5_auc"]["all"]["auc_pooled_cells"]
    handles.append(Line2D([], [], color=S.TEXT, linewidth=1.0, linestyle=(0, (1, 1)), label=f"all   {auc:.2f}"))
    info["rows"].append(dict(panel="B", subset="all", auc=auc))
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1.005)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("Share above the cut-off, cells of Y-absent lines")
    ax.set_ylabel("Share above the cut-off,\ncells of Y-present lines")
    ax.legend(handles=handles, title="UMIs per cell\n(thousands)   AUC", title_fontsize=7, loc="center left",
              bbox_to_anchor=(1.04, 0.45), fontsize=7, handlelength=1.6, alignment="left")
    S.panel(ax, "B", "Per-cell discrimination", "the same score, by sequencing depth")

    # C: share of cells called Y-negative, line by line
    ax = fig.add_subplot(gs[1, :])
    pos, names, bounds, x = {}, [], {}, 0.0
    for c in CLASSES:
        sub = lines[lines.reference_class == c].sort_values("loy_R2")
        start = x
        for row in sub.itertuples():
            pos[row.cell_name] = x
            names.append(row.cell_name)
            pv = plates[(plates.cell_name == row.cell_name) & (plates.n_cells >= 50)].loy_R2
            if len(pv):
                ax.plot([x, x], [pv.min(), pv.max()], color=COLOUR[c], linewidth=1.6, alpha=0.35,
                        solid_capstyle="round", zorder=2)
            ax.scatter([x], [row.loy_R2], s=20, color=COLOUR[c], marker=MARKER[c], edgecolor="white", linewidth=0.5,
                       zorder=3)
            info["rows"].append(dict(panel="C", line=row.cell_name, reference_class=c, share=float(row.loy_R2)))
            x += 1
        bounds[c] = (start, x - 1)
        x += 0.8
    S.hgrid(ax)
    ax.set_xticks([pos[n] for n in names])
    ax.set_xticklabels(names, rotation=90, fontsize=6)
    ax.set_xlim(-0.8, x - 0.8)
    ax.set_ylim(0, 1.0)
    ax.set_ylabel("Share of cells called Y-negative")
    m1 = summary["M1_apparent_LOY_ratio_in_Y_present_lines"]["R2"]
    m2 = summary["M2_share_called_WTY_in_Y_absent_lines"]["R2"]
    text = {"Y-present": f"Y-present lines (15)\nmedian {m1['median']:.2f}, range {m1['min']:.2f} to {m1['max']:.2f}",
            "A549": "A549", "outside": "outside both classes (6)",
            "Y-absent": (f"Y-absent lines (28)\nmedian {1 - m2['median']:.2f}, "
                         f"range {1 - m2['max']:.2f} to {1 - m2['min']:.2f}")}
    y_text = {"Y-present": 0.62, "A549": 0.64, "outside": 0.915, "Y-absent": 0.665}
    for c in CLASSES:
        lo, hi = bounds[c]
        if c == "outside":
            ax.annotate(text[c], xy=(hi + 0.4, y_text[c]), ha="right", va="bottom", fontsize=7, color=S.TEXT)
            continue
        ax.annotate(text[c], xy=((lo + hi) / 2, y_text[c]), ha="center", va="bottom", fontsize=7, color=S.TEXT)
        if c in ("Y-present", "Y-absent"):
            ax.plot([lo - 0.3, hi + 0.3], [y_text[c] - 0.015] * 2, color=S.TEXT2, linewidth=0.6)
    S.panel(ax, "C", "Share of vehicle cells called Y-negative in each cell line",
            "dot: all cells of the line; bar: range over plates. Y status of each line from RNA and DNA typing")

    # D: the same deep cells, thinned
    ax = fig.add_subplot(gs[2, 0:7])
    xs = np.arange(len(TARGETS))
    tp = thin[thin.reference_class == "Y-present"]
    for name, sub in tp.groupby("cell_name"):
        ax.plot(xs, sub.set_index("target_depth").loc[TARGETS, "loy_R2"], color=S.BLUE, linewidth=0.7, alpha=0.45)
    med = [summary["M4_thinning"][t]["R2"]["median"] for t in TARGETS]
    ax.plot(xs, med, color=S.TEXT, linewidth=1.5, marker="o", markersize=4)
    for xi, v in zip(xs, med):
        ax.annotate(f"{v:.2f}", xy=(xi, v), xytext=(4, 5) if xi < 4 else (6, -2), textcoords="offset points",
                    fontsize=7, color=S.TEXT)
        info["rows"].append(dict(panel="D", target=TARGETS[xi], median_share=float(v)))
    ax.set_xticks(xs)
    ax.set_xticklabels(["500", "1,000", "2,000", "4,000", "all\n(≥8,000)"])
    ax.set_xlim(-0.25, 4.75)
    ax.set_ylim(0, 1)
    S.hgrid(ax)
    ax.set_xlabel("UMIs kept per cell")
    ax.set_ylabel("Share called Y-negative")
    S.panel(ax, "D", "Same cells, fewer UMIs", f"{tp.cell_name.nunique()} Y-present lines; black: median")

    # E: Y genes against expression-matched autosomal gene sets
    sub_gs = gs[2, 10:24].subgridspec(1, 3, wspace=0.12)
    first = None
    for k, name in enumerate(CONTROL_LINES):
        ax = fig.add_subplot(sub_gs[0, k], sharey=first)
        first = first or ax
        c = ctrl[(ctrl.line == name) & (ctrl.depth_bin != "all")].set_index("depth_bin").reindex(BINS)
        c = c.dropna(subset=["n_cells"])
        xi = np.array([BINS.index(b) for b in c.index])
        ax.fill_between(xi, c.control_p05, c.control_p95, color=S.LIGHT, alpha=0.9, zorder=1)
        ax.plot(xi, c.control_zero_share_median, color=S.GRAY, linewidth=1.0, zorder=2)
        ax.plot(xi, c.y_zero_share, color=S.BLUE, linewidth=1.3, marker="o", markersize=3.5, zorder=3)
        for b, row in c.iterrows():
            info["rows"].append(dict(panel="E", line=name, depth_bin=b, y_zero_share=float(row.y_zero_share),
                                     control_median=float(row.control_zero_share_median)))
        ax.set_xticks(range(5))
        ax.set_xticklabels(BIN_LABEL)
        ax.set_xlim(-0.3, 4.3)
        ax.set_ylim(0, 0.75)
        S.hgrid(ax)
        ax.annotate(name, xy=(0.97, 0.95), xycoords="axes fraction", ha="right", va="top", fontsize=7.5,
                    fontweight="bold", color=S.TEXT)
        if k == 0:
            ax.set_ylabel("Share of cells with no UMI")
            S.panel(ax, "E", "Y genes against matched autosomal genes",
                    "blue: the 8 Y genes; grey: 200 expression-matched sets of 8 autosomal genes")
        else:
            plt.setp(ax.get_yticklabels(), visible=False)
        if k == 1:
            ax.set_xlabel("UMIs per cell (thousands)")
    V.size_frame(fig)
    return fig, info
