#!/usr/bin/env python3
"""Graphical abstract in four blocks: Data | Measurement | Findings | Resource.

Every string and number on the page comes from the --content JSON; the scatter comes from the --states table
(one row per Tahoe-100M cell line). Nothing shown is written in this file.

Findings are read from keys finding_1, finding_2, ... in numeric order. A finding is either an object
{"text": ..., "bold": ...} (the "bold" substring is set in bold) or a plain string (its first number phrase,
such as "27 of 49" or "31%", is set in bold). Empty findings are not drawn.

After drawing, a layout check looks for text that overlaps other text, data points or glyphs, text that leaves
its block or the page, and text under 6.5 pt. The PDF and PNG are written either way; the script exits with
status 1 if any check fails.

Run:  python -I graphical_abstract.py --content <json> --states <states.tsv> --style <dir with p59style.py> --out <stem>
"""
import argparse
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--content", type=Path, required=True, help="JSON file with every string and number shown")
ap.add_argument("--states", type=Path, required=True, help="line-level state table (TSV) for the scatter")
ap.add_argument("--style", type=Path, required=True, help="directory holding the paper's p59style.py")
ap.add_argument("--out", type=Path, required=True, help="output stem, without extension")
a = ap.parse_args()
sys.path.insert(0, str(a.style))
import p59style as st  # noqa: E402  (sets the Agg backend and the house rcParams)
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch  # noqa: E402
from matplotlib.text import Annotation, Text  # noqa: E402
from matplotlib.ticker import MaxNLocator  # noqa: E402
from matplotlib.transforms import Bbox  # noqa: E402

C = json.loads(a.content.read_text())

# ---------------------------------------------------------------- page geometry (inches) and type (points)
W, H = st.FULL, 3.30
MARGIN = 0.04                      # left, right and top edge of the page
BOTTOM = 0.05                      # lowest point any block may reach
GAP = 0.15                         # between blocks; holds the arrows and the hairlines
ORDER = ("data", "measurement", "findings", "resource")
SHARE = {"data": 1.40, "measurement": 1.56, "findings": 1.70, "resource": 1.25}   # relative block widths
PAD = 0.06                         # text inset from the block edge (matches the header title inset)
TITLE_H = 0.25                     # page title line, from the top margin to the header bars
HEAD_H = 0.21                      # header bar height
TOP_GAP = 0.09                     # header bar to first content line

PT = dict(title=9.5, head=8.5, sub=7.0, name=7.5, big=12.0, cap=7.0, body=7.0, find=8.0,
          tick=6.5, axlabel=7.0, quad=6.5, legend=6.5)
MIN_PT = 6.5
LEAD = 1.25                        # line pitch as a multiple of the type size
CAP = 0.72                         # cap height of Arial as a share of the type size

fig = plt.figure(figsize=(W, H))
IN = fig.dpi_scale_trans
MEASURE = plt.figure(dpi=1200)     # text is measured here: at screen dpi, hinting overstates widths by ~0.01 in
RENDER = MEASURE.canvas.get_renderer()

usable = W - 2 * MARGIN - GAP * (len(ORDER) - 1)
scale = usable / sum(SHARE.values())
X, x = {}, MARGIN
for key in ORDER:
    X[key] = (x, SHARE[key] * scale)
    x += SHARE[key] * scale + GAP
Y_HEAD = H - MARGIN - TITLE_H                  # top of the header bars
Y_CONTENT = Y_HEAD - HEAD_H - TOP_GAP          # top of the first content line in each block


# ---------------------------------------------------------------- text helpers
_width_cache = {}


def text_w(s, size, bold=False):
    """Width of a string in inches."""
    key = (s, size, bold)
    if key not in _width_cache:
        t = MEASURE.text(0, 0, s, fontsize=size, fontweight="bold" if bold else "normal")
        _width_cache[key] = t.get_window_extent(RENDER).width / MEASURE.dpi
        t.remove()
    return _width_cache[key]


def put(x, y, s, size, bold=False, color=st.TEXT, ha="left", va="baseline", block=None):
    t = fig.text(x, y, s, transform=IN, fontsize=size, fontweight="bold" if bold else "normal",
                 color=color, ha=ha, va=va)
    t.set_gid(block)
    return t


def bold_span(item):
    """(text, [bold substrings]) from a content item: a plain string or {"text", "bold"}."""
    if isinstance(item, str):
        m = re.search(r"\d[\d,]*(?:\.\d+)?%?(?: of \d[\d,]*)?", item)
        return item, [m.group(0)] if m else []
    bold = item.get("bold") or []
    return item.get("text", ""), [bold] if isinstance(bold, str) else list(bold)


def words_of(text, bolds):
    """Split text into words; each word is a list of (piece, is_bold), so a bold run may end inside a word."""
    flags = np.zeros(len(text), bool)
    for b in bolds:
        if not b:
            continue
        i = text.find(b)
        if i < 0:
            sys.exit(f"bold span {b!r} is not part of {text!r}")
        flags[i:i + len(b)] = True
    words = []
    # a space inside a bold span does not split words, so "27 of 49" always stays on one line
    keep = "".join("\0" if c == " " and flags[k] else c for k, c in enumerate(text))
    for m in re.finditer(r"[^ \t\n]+", keep):
        i, j = m.span()
        word, k = [], i
        while k < j:
            e = k
            while e < j and flags[e] == flags[k]:
                e += 1
            word.append((text[k:e], bool(flags[k])))
            k = e
        words.append(word)
    return words


def runs_of(line):
    """Merge a line's words into runs of equal weight: [string, is_bold, space_before]."""
    runs = []
    for wi, word in enumerate(line):
        for pi, (s, b) in enumerate(word):
            space = wi > 0 and pi == 0
            if runs and runs[-1][1] == b:
                runs[-1][0] += (" " if space else "") + s
            else:
                runs.append([s, b, space])
    return runs


def runs_w(runs, size):
    space = text_w("x x", size) - text_w("xx", size)
    return sum(text_w(s, size, b) + (space if sp else 0.0) for s, b, sp in runs)


def greedy(words, width, size):
    lines, cur = [], []
    for w in words:
        if cur and runs_w(runs_of(cur + [w]), size) > width:
            lines.append(cur)
            cur = [w]
        else:
            cur = cur + [w]
    if cur:
        lines.append(cur)
    return lines


def wrap(text, bolds, width, size):
    """Greedy wrapping; if the last line would hold a single word, narrow the measure just enough to bring a
    second word down, keeping the same number of lines (otherwise keep the greedy result)."""
    words = words_of(text, bolds)
    lines = greedy(words, width, size)
    trial = width
    while len(lines) > 1 and len(lines[-1]) == 1 and trial > 0.4 * width:
        trial -= 0.005
        cand = greedy(words, trial, size)
        if len(cand) != len(lines):
            break
        if len(cand[-1]) > 1:
            return cand
    return lines


def flow(text, bolds, x, y_top, width, size, color=st.TEXT, bold_color=st.TEXT, block=None, draw=True):
    """Draw wrapped text whose capitals start at y_top. Returns (first baseline, bottom of the last line, n lines).
    Within a line, each run after the first is anchored to the drawn right edge of the run before it, so the
    spacing is exact in every backend (hinted raster and PDF measure text slightly differently)."""
    lines = wrap(text, bolds, width - 0.005, size)
    pitch = size * LEAD / 72
    first = y_top - size * CAP / 72
    space_pt = (text_w("x x", size) - text_w("xx", size)) * 72
    if draw:
        for k, line in enumerate(lines):
            base = first - k * pitch
            prev = None
            for s, b, sp in runs_of(line):
                col = bold_color if b else color
                if prev is None:
                    prev = put(x, base, s, size, bold=b, color=col, block=block)
                else:
                    prev = fig.add_artist(Annotation(s, xy=(1, base), xycoords=(prev, IN), xytext=(space_pt if sp else 0, 0),
                                                     textcoords="offset points", fontsize=size, color=col, ha="left",
                                                     va="baseline", fontweight="bold" if b else "normal"))
                    prev.set_gid(block)
    last = first - (len(lines) - 1) * pitch
    return first, last - size * 0.24 / 72, len(lines)


def header(key, title):
    x0, w = X[key]
    fig.add_artist(FancyBboxPatch((x0, Y_HEAD - HEAD_H), w, HEAD_H, transform=IN,
                                  boxstyle="round,pad=0,rounding_size=0.035", facecolor=st.BAND, edgecolor="none"))
    put(x0 + PAD, Y_HEAD - HEAD_H / 2, title, PT["head"], bold=True, va="center_baseline", block=key)


def hairline(x0, x1, y, color=st.LIGHT):
    fig.add_artist(Line2D([x0, x1], [y, y], transform=IN, color=color, linewidth=0.5))


GLYPHS = []   # (name, bbox in inches) of drawn pictograms, for the layout check

# ---------------------------------------------------------------- page title, headers, arrows, separators
put(MARGIN, H - MARGIN - PT["title"] * CAP / 72, C["title"], PT["title"], bold=True, block="page")
for key in ORDER:
    header(key, C[key]["title"])
for left, right in zip(ORDER[:-1], ORDER[1:]):
    x_end = X[left][0] + X[left][1]
    x_next = X[right][0]
    fig.add_artist(FancyArrowPatch((x_end + 0.03, Y_HEAD - HEAD_H / 2), (x_next - 0.03, Y_HEAD - HEAD_H / 2),
                                   transform=IN, arrowstyle="-|>", mutation_scale=6, linewidth=0.7,
                                   color=st.TEXT2, shrinkA=0, shrinkB=0))
    xm = (x_end + x_next) / 2
    fig.add_artist(Line2D([xm, xm], [BOTTOM, Y_HEAD - HEAD_H - 0.06], transform=IN, color=st.LIGHT, linewidth=0.5))

# ---------------------------------------------------------------- block 1: Data
d = C["data"]
x0, w = X["data"]
xi, wi = x0 + PAD, w - 2 * PAD
y = Y_CONTENT
if d.get("subtitle"):
    y = flow(d["subtitle"], [], xi, y, wi, PT["sub"], color=st.TEXT2, block="data")[1] - 0.09
DATA_ROWS = []                     # baselines (name, number, caption) of each entry; the Resource block reuses them
for e in d["single_cell"]:
    y -= PT["name"] * CAP / 72
    row = [y]
    put(xi, y, e["name"], PT["name"], bold=True, block="data")
    y -= PT["big"] * 1.20 / 72
    row.append(y)
    put(xi, y, f"{e['cells']:,}", PT["big"], bold=True, block="data")
    y -= PT["cap"] * 1.30 / 72
    row.append(y)
    put(xi, y, f"{e['cells_label']}, {e['lines']:,} {e['lines_label']}", PT["cap"], color=st.TEXT2, block="data")
    y -= PT["cap"] * 0.24 / 72 + 0.075
    DATA_ROWS.append(row)
DATA_RULE = None
if d.get("other"):
    y -= 0.005
    DATA_RULE = y
    hairline(xi, x0 + w - PAD, y)
    y -= 0.07
    for item in d["other"]:
        text, bolds = bold_span(item)
        if text:
            y = flow(text, bolds, xi, y, wi, PT["body"], color=st.TEXT2, block="data")[1] - 0.06
DATA_BOTTOM = y + 0.06

# ---------------------------------------------------------------- block 2: Measurement (real data)
m = C["measurement"]
x0, w = X["measurement"]
xi, wi = x0 + PAD, w - 2 * PAD
y = Y_CONTENT
if m.get("subtitle"):
    y = flow(m["subtitle"], [], xi, y, wi, PT["sub"], color=st.TEXT2, block="measurement")[1]
states = pd.read_csv(a.states, sep="\t")
xc, yc, lc = m["x_column"], m["y_column"], m["label_column"]
missing = {xc, yc, lc} - set(states.columns)
if missing:
    sys.exit(f"columns missing from {a.states}: {sorted(missing)}")
unlisted = set(states[lc].astype(str)) - {g["value"] for g in m["groups"]}
if unlisted:
    sys.exit(f"labels in {lc} with no group in the content file: {sorted(unlisted)}")
if states[[xc, yc]].isna().any().any():
    sys.exit(f"missing values in {xc} or {yc} in {a.states}")

ax_l, ax_r = x0 + 0.38, x0 + w - 0.03
ax_b, ax_t = BOTTOM + 0.33, y - 0.10
ax = fig.add_axes([ax_l / W, ax_b / H, (ax_r - ax_l) / W, (ax_t - ax_b) / H])
x_cut, y_cut = float(m["x_cutoff"]), float(m["y_cutoff"])
for g in m["groups"]:
    sub = states[states[lc].astype(str) == g["value"]]
    ax.scatter(sub[xc], sub[yc], s=15, marker=g["marker"], color=getattr(st, g["colour"]), edgecolor="white",
               linewidth=0.45, zorder=3, label=g["label"], clip_on=False)
ax.axvline(x_cut, color=st.TEXT2, linewidth=0.6, linestyle=(0, (3, 2)), zorder=1)
ax.axhline(y_cut, color=st.TEXT2, linewidth=0.6, linestyle=(0, (3, 2)), zorder=1)


def limits(values, cut, head=0.0):
    lo, hi = min(values.min(), cut), max(values.max(), cut)
    pad = 0.07 * (hi - lo)
    return lo - pad, hi + pad + head * (hi - lo)


ax.set_xlim(*limits(states[xc], x_cut, head=0.04))
ax.set_ylim(*limits(states[yc], y_cut, head=0.10))
for axis, lim in ((ax.xaxis, ax.get_xlim()), (ax.yaxis, ax.get_ylim())):
    ticks = [t for t in MaxNLocator(nbins=4, integer=True).tick_values(*lim) if lim[0] <= t <= lim[1]]
    axis.set_ticks(ticks)
ax.tick_params(labelsize=PT["tick"], length=2.5, pad=1.5)
unit = f", {m['axis_unit']}" if m.get("axis_unit") else ""
ax.set_xlabel(m["x_label"] + unit, fontsize=PT["axlabel"], labelpad=2)
ax.set_ylabel(m["y_label"] + unit, fontsize=PT["axlabel"], labelpad=2)
q = m["quadrants"]
qkw = dict(textcoords="offset points", fontsize=PT["quad"], color=st.TEXT2, ha="right", va="top", zorder=4)
xr, yr = ax.get_xlim()[1], ax.get_ylim()[1]
ax.annotate(q["neither"], xy=(x_cut, y_cut), xytext=(-3, -3), **qkw)
ax.annotate(q["y_only"], xy=(xr, y_cut), xytext=(-2, -3), **qkw)
ax.annotate(q["xist_only"], xy=(x_cut, yr), xytext=(-3, -1), **qkw)
leg = ax.legend(loc="upper right", bbox_to_anchor=(1.02, 1.02), fontsize=PT["legend"], title=m.get("legend_title") or None,
                title_fontsize=PT["legend"], handletextpad=0.2, labelspacing=0.25, borderpad=0.2, borderaxespad=0,
                handlelength=1.0, markerscale=1.0, alignment="left")
for t in leg.get_texts() + [leg.get_title()]:
    t.set_color(st.TEXT)

# ---------------------------------------------------------------- block 3: Findings
f = C["findings"]
x0, w = X["findings"]
BULLET = 0.12                                   # indent of the text from the bullet
xi, wi = x0 + PAD + BULLET, w - PAD - BULLET    # text may run to the block edge; the hairline sits GAP/2 beyond
keys = sorted((k for k in f if re.fullmatch(r"finding_\d+", k)), key=lambda k: int(k.split("_")[1]))
items = [bold_span(f[k]) for k in keys]
items = [(t, b) for t, b in items if t.strip()]
heights = []
for text, bolds in items:
    first, bottom, n = flow(text, bolds, xi, 0.0, wi, PT["find"], draw=False)
    heights.append(-bottom)
# spread the findings so the last one ends level with the Data block's last line; with more findings the
# gaps shrink (to 0.07 in at least) and the block may use the full height down to the bottom margin
gap = 0.16
if len(items) > 1:
    gap = (Y_CONTENT - DATA_BOTTOM - sum(heights)) / (len(items) - 1)
    if gap < 0.07:
        gap = (Y_CONTENT - BOTTOM - 0.10 - sum(heights)) / (len(items) - 1)
    gap = float(np.clip(gap, 0.07, 0.32))
y = Y_CONTENT
for (text, bolds), h in zip(items, heights):
    first, bottom, n = flow(text, bolds, xi, y, wi, PT["find"], block="findings")
    r = 0.024
    fig.add_artist(Circle((x0 + PAD + r, first + PT["find"] * CAP / 72 / 2), r, transform=IN,
                          facecolor=st.BLUE, edgecolor="none"))
    y = bottom - gap
FINDINGS_BOTTOM = y + gap

# ---------------------------------------------------------------- block 4: Resource
r = C["resource"]
x0, w = X["resource"]
xi, wi = x0 + PAD, w - 2 * PAD
y = Y_CONTENT
tab = r.get("table")
if tab:
    # table pictogram: header row in the accent colour, ruled body
    gw, gh, hh = 0.27, 0.215, 0.05
    gx, gy = xi, y - gh
    fig.add_artist(FancyBboxPatch((gx, gy), gw, gh, transform=IN, boxstyle="round,pad=0,rounding_size=0.025",
                                  facecolor="white", edgecolor=st.TEXT2, linewidth=0.6))
    fig.add_artist(FancyBboxPatch((gx, gy + gh - hh), gw, hh, transform=IN, boxstyle="round,pad=0,rounding_size=0.025",
                                  facecolor=st.BLUE, edgecolor=st.TEXT2, linewidth=0.6))
    for k in (1, 2):
        hairline(gx + 0.03, gx + gw - 0.03, gy + (gh - hh) * k / 3)
    fig.add_artist(Line2D([gx + gw * 0.40] * 2, [gy + 0.025, gy + gh - hh - 0.025], transform=IN,
                          color=st.LIGHT, linewidth=0.5))
    GLYPHS.append(("table", (gx, gy, gx + gw, gy + gh)))
    # Put the name and each number on the baselines of the Data entries when that fits (one-line name, the
    # glyph clear of the name, no more numbers than Data entries); otherwise stack them under the glyph.
    one_line = len(wrap(tab["name"], [tab["name"]], wi - 0.005, PT["name"])) == 1
    grid = (one_line and len(tab["stats"]) <= len(DATA_ROWS)
            and DATA_ROWS[0][0] + PT["name"] * CAP / 72 <= gy - 0.05)
    if grid:
        put(xi, DATA_ROWS[0][0], tab["name"], PT["name"], bold=True, block="resource")
        for s, row in zip(tab["stats"], DATA_ROWS):
            put(xi, row[1], f"{s['value']:,}", PT["big"], bold=True, block="resource")
            put(xi, row[2], s["label"], PT["cap"], color=st.TEXT2, block="resource")
        y = DATA_ROWS[len(tab["stats"]) - 1][2] - PT["cap"] * 0.24 / 72 - 0.075
    else:
        y = flow(tab["name"], [tab["name"]], xi, gy - 0.09, wi, PT["name"], block="resource")[1] - 0.075
        for s in tab["stats"]:
            y -= PT["big"] * CAP / 72
            put(xi, y, f"{s['value']:,}", PT["big"], bold=True, block="resource")
            y -= PT["cap"] * 1.30 / 72
            put(xi, y, s["label"], PT["cap"], color=st.TEXT2, block="resource")
            y -= PT["cap"] * 0.24 / 72 + 0.075
if r.get("other"):
    y -= 0.005
    if DATA_RULE is not None:      # share the Data block's rule height when there is room, so the two rules line up
        y = min(y, DATA_RULE)
    hairline(xi, x0 + w - PAD, y)
    y -= 0.07
    for item in r["other"]:
        text, bolds = bold_span(item)
        if text:
            y = flow(text, bolds, xi, y, wi, PT["body"], color=st.TEXT2, block="resource")[1] - 0.06


# ---------------------------------------------------------------- layout check
def layout_check():
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    dpi = fig.dpi
    problems = []
    texts = [t for t in fig.findobj(Text) if t.get_visible() and t.get_text().strip()]
    boxes = []
    for t in texts:
        bb = t.get_window_extent(rend)
        name = repr(t.get_text()[:40])
        if t.get_fontsize() < MIN_PT - 1e-6:
            problems.append(f"{name} is {t.get_fontsize():.1f} pt")
        if bb.x0 < 0.5 or bb.y0 < 0.5 or bb.x1 > W * dpi - 0.5 or bb.y1 > H * dpi - 0.5:
            problems.append(f"{name} leaves the page")
        gid = t.get_gid()
        if gid in X:
            lo, hi = X[gid][0] * dpi, (X[gid][0] + X[gid][1]) * dpi
            if bb.x0 < lo - 0.5 or bb.x1 > hi + 0.5:
                problems.append(f"{name} leaves block {gid}")
            if bb.y0 < BOTTOM * dpi - 0.5:
                problems.append(f"{name} runs below the bottom margin")
        boxes.append((name, bb.shrunk(0.98, 0.9)))
    for i in range(len(boxes)):
        for j in range(i + 1, len(boxes)):
            if boxes[i][1].overlaps(boxes[j][1]):
                problems.append(f"{boxes[i][0]} overlaps {boxes[j][0]}")
    # the scatter: axes and labels stay inside the block; no point under a label or the legend
    tb = ax.get_tightbbox(rend)
    lo, hi = X["measurement"][0] * dpi, (X["measurement"][0] + X["measurement"][1]) * dpi
    if tb.x0 < lo - 0.5 or tb.x1 > hi + 0.5 or tb.y0 < BOTTOM * dpi - 0.5:
        problems.append("scatter axes leave the Measurement block")
    pts = ax.transData.transform(states[[xc, yc]].to_numpy(float))
    rad = 2.5 * dpi / 72
    inside = [("legend", leg.get_window_extent(rend))] + [(repr(t.get_text()), t.get_window_extent(rend)) for t in ax.texts]
    for name, bb in inside:
        hit = (pts[:, 0] > bb.x0 - rad) & (pts[:, 0] < bb.x1 + rad) & (pts[:, 1] > bb.y0 - rad) & (pts[:, 1] < bb.y1 + rad)
        if hit.any():
            problems.append(f"{int(hit.sum())} point(s) under {name}")
    ax_bb = ax.get_window_extent(rend)
    if not (ax_bb.contains(*pts.min(0)) and ax_bb.contains(*pts.max(0))):
        problems.append("a point lies outside the scatter axes")
    for gname, (g0, g1, g2, g3) in GLYPHS:
        gb = Bbox([[g0 * dpi, g1 * dpi], [g2 * dpi, g3 * dpi]])
        for name, bb in boxes:
            if gb.overlaps(bb):
                problems.append(f"glyph {gname} overlaps {name}")
    return problems


problems = layout_check()
plt.close(MEASURE)
with plt.rc_context({"savefig.bbox": "standard"}):   # keep the explicit full-width frame
    hashes = st.save(fig, str(a.out))
print(json.dumps(hashes, indent=1))
print(f"findings drawn: {len(items)} (gap {gap:.2f} in); data block bottom {DATA_BOTTOM:.2f} in, "
      f"findings bottom {FINDINGS_BOTTOM:.2f} in; resource on the data grid: {bool(tab) and grid}")
if problems:
    print("layout check FAILED:\n  " + "\n  ".join(problems))
    sys.exit(1)
print("layout check: ok")
