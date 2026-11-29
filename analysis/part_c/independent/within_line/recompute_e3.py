"""Independent second implementation of E3 (items: matched counts, W1, W2) from
plan/PLAN_E3_within_line_A549.md. Written without sight of the first
implementation's code or results.

Run:  python -I recompute_e3.py --dmso WORK/tahoe/dmso --gene-chrom gene_chrom.tsv --out DIR
Writes, into --out:
  independent_results_e3.json
  independent_tested_genes_seed20261127.tsv   (per-gene table, primary seed)
"""
import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq
import scipy
import scipy.sparse as sp
from scipy import stats

_ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
_ap.add_argument("--dmso", type=Path, required=True, help="vehicle-cell folder with six_lines/, cells_markers.parquet, genes.tsv")
_ap.add_argument("--gene-chrom", type=Path, required=True)
_ap.add_argument("--out", type=Path, required=True)
_args = _ap.parse_args()
OUT = _args.out
OUT.mkdir(parents=True, exist_ok=True)
PLATE_FILES = [_args.dmso / "six_lines" / f"plate{n}.parquet" for n in range(1, 15)]
MARKERS_PQ = _args.dmso / "cells_markers.parquet"
GENES_TSV = _args.dmso / "genes.tsv"
CHROM_TSV = _args.gene_chrom

LINES = {"A549": "CVCL_0023", "LoVo": "CVCL_0399", "NCI-H460": "CVCL_0459"}
ID2LINE = {v: k for k, v in LINES.items()}
MARKERS = ["RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY", "ZFY", "USP9Y", "NLGN4Y"]
# further per-cell gene columns of cells_markers.parquet, used only to check the parser
EXTRA_CHECK = ["XIST", "TSIX", "TXLNGY", "PRKY", "RPS4X", "DDX3X", "KDM5C", "KDM6A", "EIF1AX", "ZFX",
               "USP9X", "NLGN4X", "ACTB", "GAPDH"]

MIN_DEPTH = 2000          # "at least 2,000 UMIs" -> depth >= 2000
BIN_WIDTH = 0.25          # log2 units
MIN_MATCHED_PER_GROUP = 50
CPM_MIN = 5.0
BASE_SEED = 20261127      # matching seed = base + plate number; bootstrap seed
N_BOOT = 2000
REPLICATE_BASES = [BASE_SEED + 1000 * k for k in range(1, 6)]  # 20262127 ... 20266127
N_TOK = 62713             # token ids 0..62712; genes are 3..62712


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


# ----------------------------------------------------------------------------
# 1. Genes
# ----------------------------------------------------------------------------
genes = pd.read_csv(GENES_TSV, sep="\t")
chrom = pd.read_csv(CHROM_TSV, sep="\t")
assert genes.token_id.is_unique and chrom.token_id.is_unique
gtab = genes.merge(chrom[["token_id", "chrom", "chrom_class"]], on="token_id", how="left", validate="1:1")
assert len(gtab) == len(genes)
assert (gtab.token_id >= 3).all() and gtab.token_id.max() < N_TOK
gtab = gtab.set_index("token_id").sort_index()
sym2tok = dict(zip(genes.gene_symbol, genes.token_id))
marker_tok = np.array([sym2tok[m] for m in MARKERS], dtype=np.int64)
extra_tok = np.array([sym2tok[m] for m in EXTRA_CHECK], dtype=np.int64)
tok_class = np.full(N_TOK, "special", dtype=object)
tok_class[gtab.index.values] = gtab.chrom_class.fillna("unannotated").values
tok_sym = np.full(N_TOK, "", dtype=object)
tok_sym[gtab.index.values] = gtab.gene_symbol.values
tok_ens = np.full(N_TOK, "", dtype=object)
tok_ens[gtab.index.values] = gtab.ensembl_id.values
tok_chrom = np.full(N_TOK, "", dtype=object)
tok_chrom[gtab.index.values] = gtab.chrom.fillna("NA").astype(str).values
is_marker = np.zeros(N_TOK, bool)
is_marker[marker_tok] = True
assert all(tok_class[marker_tok] == "Y")

# ----------------------------------------------------------------------------
# 2. Parse the per-cell lists (own parser), one row group at a time
# ----------------------------------------------------------------------------
oddities = {
    "rows_read_three_lines": 0,
    "first_entry_not_cls": 0,
    "first_entry_value_not_minus2": 0,
    "special_tokens_after_first_entry": 0,
    "nonpositive_values_on_gene_tokens": 0,
    "zero_values_on_gene_tokens": 0,
    "negative_values_on_gene_tokens": 0,
    "cells_with_a_nonpositive_gene_value": 0,
    "non_integer_values_on_gene_tokens": 0,
    "duplicate_gene_tokens_within_cell": 0,
    "gene_tokens_out_of_range": 0,
    "genes_offsets_ne_expressions_offsets": 0,
}
meta_parts, tok_parts, cnt_parts, len_parts = [], [], [], []
keep_ids = pa.array(list(LINES.values()))
t0 = time.time()
for f in PLATE_FILES:
    pf = pq.ParquetFile(f)
    for rg in range(pf.num_row_groups):
        t = pf.read_row_group(rg, columns=["genes", "expressions", "cell_line_id", "plate",
                                            "BARCODE_SUB_LIB_ID", "sample"])
        t = t.filter(pc.is_in(t.column("cell_line_id"), value_set=keep_ids))
        n = t.num_rows
        if n == 0:
            continue
        oddities["rows_read_three_lines"] += n
        g = t.column("genes").combine_chunks()
        e = t.column("expressions").combine_chunks()
        assert g.null_count == 0 and e.null_count == 0
        assert g.values.null_count == 0 and e.values.null_count == 0
        glen = pc.list_value_length(g).to_numpy(zero_copy_only=False)
        elen = pc.list_value_length(e).to_numpy(zero_copy_only=False)
        oddities["genes_offsets_ne_expressions_offsets"] += int((glen != elen).sum())
        assert (glen == elen).all()
        gv = pc.list_flatten(g).to_numpy(zero_copy_only=False).astype(np.int64)
        ev = pc.list_flatten(e).to_numpy(zero_copy_only=False).astype(np.float64)
        row = np.repeat(np.arange(n), glen)
        start = np.concatenate([[0], np.cumsum(glen)[:-1]])
        first = np.zeros(len(gv), bool)
        first[start] = True
        oddities["first_entry_not_cls"] += int((gv[start] != 1).sum())
        oddities["first_entry_value_not_minus2"] += int((ev[start] != -2).sum())
        special = gv <= 2
        oddities["special_tokens_after_first_entry"] += int((special & ~first).sum())
        oddities["gene_tokens_out_of_range"] += int((gv >= N_TOK).sum())
        gene_entry = ~special
        oddities["nonpositive_values_on_gene_tokens"] += int((gene_entry & (ev <= 0)).sum())
        oddities["zero_values_on_gene_tokens"] += int((gene_entry & (ev == 0)).sum())
        oddities["negative_values_on_gene_tokens"] += int((gene_entry & (ev < 0)).sum())
        oddities["cells_with_a_nonpositive_gene_value"] += int(len(np.unique(row[gene_entry & (ev <= 0)])))
        keep = gene_entry & (ev > 0)
        tk, vv, rr = gv[keep], ev[keep], row[keep]
        oddities["non_integer_values_on_gene_tokens"] += int((vv != np.round(vv)).sum())
        key = rr * N_TOK + tk
        oddities["duplicate_gene_tokens_within_cell"] += int(len(key) - len(np.unique(key)))
        depth = np.bincount(rr, weights=vv, minlength=n)
        mk = {}
        for m, mt in zip(MARKERS + EXTRA_CHECK, np.concatenate([marker_tok, extra_tok])):
            sel = tk == mt
            mk[m] = np.bincount(rr[sel], weights=vv[sel], minlength=n)
        md = pd.DataFrame({
            "cell_line_id": t.column("cell_line_id").to_numpy(zero_copy_only=False),
            "plate": t.column("plate").to_numpy(zero_copy_only=False),
            "BARCODE_SUB_LIB_ID": t.column("BARCODE_SUB_LIB_ID").to_numpy(zero_copy_only=False),
            "sample": t.column("sample").to_numpy(zero_copy_only=False),
            "depth": depth,
            **{m: mk[m] for m in MARKERS + EXTRA_CHECK},
        })
        meta_parts.append(md)
        tok_parts.append(tk.astype(np.int32))
        cnt_parts.append(vv.astype(np.float32))
        len_parts.append(np.bincount(rr, minlength=n))
    log("parsed", f.name, f"{time.time() - t0:.0f}s")

cells = pd.concat(meta_parts, ignore_index=True)
tok_all = np.concatenate(tok_parts)
cnt_all = np.concatenate(cnt_parts)
lens_all = np.concatenate(len_parts)
del tok_parts, cnt_parts, len_parts, meta_parts
indptr = np.concatenate([[0], np.cumsum(lens_all)]).astype(np.int64)
X = sp.csr_matrix((cnt_all, tok_all, indptr), shape=(len(cells), N_TOK))
del tok_all, cnt_all
cells["line"] = cells.cell_line_id.map(ID2LINE)
cells["plate_num"] = cells.plate.str.replace("plate", "", regex=False).astype(int)
cells["y8"] = cells[MARKERS].sum(axis=1)
cells["depth"] = cells["depth"].round().astype(np.int64)
for m in MARKERS + EXTRA_CHECK + ["y8"]:
    cells[m] = cells[m].round().astype(np.int64)
log("cells parsed", len(cells), "nnz", X.nnz)

# ----------------------------------------------------------------------------
# 3. Check depth and the 8-gene Y sum against cells_markers.parquet
# ----------------------------------------------------------------------------
cm = pd.read_parquet(MARKERS_PQ, columns=["plate", "BARCODE_SUB_LIB_ID", "cell_line_id", "sample",
                                          "total_umi", "y8", "phase"] + MARKERS + EXTRA_CHECK)
cm = cm[cm.cell_line_id.isin(list(LINES.values()))].copy()
for c in ["plate", "BARCODE_SUB_LIB_ID", "cell_line_id", "sample"]:
    cm[c] = cm[c].astype(str)
    cells[c] = cells[c].astype(str)
assert not cm.duplicated(["plate", "BARCODE_SUB_LIB_ID"]).any()
assert not cells.duplicated(["plate", "BARCODE_SUB_LIB_ID"]).any()
j = cells.merge(cm, on=["plate", "BARCODE_SUB_LIB_ID"], how="outer", suffixes=("", "_cm"), indicator=True)
check = {
    "cells_parsed": int(len(cells)),
    "cells_in_cells_markers_three_lines": int(len(cm)),
    "cells_only_in_parquet": int((j._merge == "left_only").sum()),
    "cells_only_in_cells_markers": int((j._merge == "right_only").sum()),
}
jb = j[j._merge == "both"]
check["line_mismatch"] = int((jb.cell_line_id != jb.cell_line_id_cm).sum())
check["sample_mismatch"] = int((jb["sample"] != jb.sample_cm).sum())
check["depth_ne_total_umi"] = int((jb.depth != jb.total_umi).sum())
check["y8_ne_cells_markers_y8"] = int((jb.y8 != jb.y8_cm).sum())
check["any_marker_ne_cells_markers"] = int(sum((jb[m] != jb[m + "_cm"]).sum() for m in MARKERS))
check["extra_gene_columns_checked"] = EXTRA_CHECK
check["extra_gene_cell_values_ne_cells_markers"] = int(sum((jb[m] != jb[m + "_cm"]).sum() for m in EXTRA_CHECK))
check["all_equal"] = bool(
    check["cells_only_in_parquet"] == 0 and check["cells_only_in_cells_markers"] == 0
    and check["line_mismatch"] == 0 and check["sample_mismatch"] == 0
    and check["depth_ne_total_umi"] == 0 and check["y8_ne_cells_markers_y8"] == 0
    and check["any_marker_ne_cells_markers"] == 0
    and check["extra_gene_cell_values_ne_cells_markers"] == 0)
check["cells_per_line"] = {k: int((cells.line == k).sum()) for k in LINES}
log("check", check)
assert check["all_equal"], check
cells = cells.merge(cm[["plate", "BARCODE_SUB_LIB_ID", "phase"]], on=["plate", "BARCODE_SUB_LIB_ID"],
                    how="left", validate="1:1")
assert len(cells) == X.shape[0]

# Pseudobulk sanity: row sums of X equal depth
rs = np.asarray(X.sum(axis=1)).ravel()
assert np.array_equal(np.round(rs).astype(np.int64), cells.depth.values)

cells["cell_idx"] = np.arange(len(cells))
cells["yzero"] = cells.y8 == 0
cells["log2depth"] = np.log2(cells.depth.astype(float))


# ----------------------------------------------------------------------------
# 4. Matching
# ----------------------------------------------------------------------------
def depth_bin(log2d, anchor):
    # bin k covers [anchor + k*0.25, anchor + (k+1)*0.25)
    return np.floor((log2d - anchor) / BIN_WIDTH).astype(np.int64)


def match(seed_base, anchor=0.0):
    """Return dict line -> DataFrame of matched cells (cell_idx, plate_num, yzero) and roster."""
    out, out_dropped, roster = {}, {}, {}
    elig = cells[cells.depth >= MIN_DEPTH].copy()
    elig["bin"] = depth_bin(elig.log2depth.values, anchor)
    for line in LINES:
        L = elig[elig.line == line]
        chosen, dropped, per_plate = [], [], []
        bstat = {"bins_yzero_downsampled": 0, "bins_ypos_downsampled": 0, "bins_equal": 0,
                 "bins_one_group_empty": 0, "populated_bins": set(), "matched_bins": set()}
        for pn in sorted(L.plate_num.unique()):
            P = L[L.plate_num == pn].sort_values("BARCODE_SUB_LIB_ID", kind="mergesort")
            rng = np.random.default_rng(seed_base + int(pn))
            sel = []
            for b in sorted(P["bin"].unique()):
                B = P[P["bin"] == b]
                bstat["populated_bins"].add(int(b))
                z = B.cell_idx.values[B.yzero.values]
                y = B.cell_idx.values[~B.yzero.values]
                k = min(len(z), len(y))
                if k == 0:
                    bstat["bins_one_group_empty"] += 1
                    continue
                bstat["matched_bins"].add(int(b))
                if len(z) > k:
                    bstat["bins_yzero_downsampled"] += 1
                    z = z[np.sort(rng.choice(len(z), size=k, replace=False))]
                elif len(y) > k:
                    bstat["bins_ypos_downsampled"] += 1
                    y = y[np.sort(rng.choice(len(y), size=k, replace=False))]
                else:
                    bstat["bins_equal"] += 1
                sel.append(np.concatenate([z, y]))
            sel = np.concatenate(sel) if sel else np.array([], dtype=np.int64)
            nz = int(cells.yzero.values[sel].sum())
            ny = int(len(sel) - nz)
            assert nz == ny
            kept = nz >= MIN_MATCHED_PER_GROUP
            per_plate.append({"plate": int(pn),
                              "eligible_yzero": int(P.yzero.sum()),
                              "eligible_ypos": int((~P.yzero).sum()),
                              "matched_per_group": nz, "kept": bool(kept)})
            if kept:
                chosen.append(sel)
            else:
                dropped.append(sel)
        idx = np.concatenate(chosen) if chosen else np.array([], dtype=np.int64)
        M = cells.iloc[idx][["cell_idx", "plate_num", "yzero", "depth", "phase"]].copy()
        out[line] = M
        didx = np.concatenate(dropped) if dropped else np.array([], dtype=np.int64)
        out_dropped[line] = cells.iloc[didx][["cell_idx", "plate_num", "yzero", "depth"]].copy()
        kept_pl = [r for r in per_plate if r["kept"]]
        edges = lambda s: [[anchor + BIN_WIDTH * b, anchor + BIN_WIDTH * (b + 1)] for b in sorted(s)]
        bin_report = {k: v for k, v in bstat.items() if k not in ("populated_bins", "matched_bins")}
        bin_report["populated_bin_edges_log2"] = edges(bstat["populated_bins"])
        bin_report["matched_bin_edges_log2"] = edges(bstat["matched_bins"])
        roster[line] = {
            "cells_total": int((cells.line == line).sum()),
            "cells_depth_ge_2000": int(len(L)),
            "cells_depth_ge_2000_yzero": int(L.yzero.sum()),
            "cells_depth_ge_2000_ypos": int((~L.yzero).sum()),
            "plates_with_cells": int(len(per_plate)),
            "plates_kept": int(len(kept_pl)),
            "plates_kept_list": [r["plate"] for r in kept_pl],
            "matched_yzero_kept_plates": int(sum(r["matched_per_group"] for r in kept_pl)),
            "matched_ypos_kept_plates": int(sum(r["matched_per_group"] for r in kept_pl)),
            "matched_per_group_all_plates_before_50_rule": int(sum(r["matched_per_group"] for r in per_plate)),
            "bins_all_plates": bin_report,
            "per_plate": per_plate,
        }
    return out, out_dropped, roster


# ----------------------------------------------------------------------------
# 5. Pseudobulk, test, W1, W2
# ----------------------------------------------------------------------------
def bh(p):
    p = np.asarray(p, float)
    q = np.full(p.shape, np.nan)
    ok = ~np.isnan(p)
    pv = p[ok]
    m = len(pv)
    if m == 0:
        return q
    o = np.argsort(pv, kind="mergesort")
    r = pv[o] * m / np.arange(1, m + 1)
    r = np.minimum.accumulate(r[::-1])[::-1]
    r = np.minimum(r, 1.0)
    qq = np.empty(m)
    qq[o] = r
    q[ok] = qq
    return q


def family(passf, dd, eff, cpm_line, P):
    """Test family, W1 and W2 for a given CPM-filter mask."""
    cls = tok_class
    tested = passf & ~is_marker
    tt = stats.ttest_1samp(dd[:, tested], 0.0, axis=0)
    p = np.full(N_TOK, np.nan)
    p[tested] = tt.pvalue
    q = np.full(N_TOK, np.nan)
    q[tested] = bh(p[tested])
    # cross-check own BH against scipy's implementation
    assert np.allclose(q[tested], stats.false_discovery_control(p[tested], method="bh"), rtol=1e-10, atol=1e-14)
    ax = tested & np.isin(cls, ["autosome", "X"])
    sig = ax & (q < 0.05)
    # alternative family: BH over autosomal + X tested genes only
    q_ax = np.full(N_TOK, np.nan)
    q_ax[ax] = bh(p[ax])
    sig_ax = ax & (q_ax < 0.05)
    w2 = {
        "q_lt_0.05_autosomal_and_X": int(sig.sum()),
        "q_lt_0.05_autosomal": int((sig & (cls == "autosome")).sum()),
        "q_lt_0.05_X": int((sig & (cls == "X")).sum()),
        "q_lt_0.05_and_abs_effect_gt_1": int((sig & (np.abs(eff) > 1)).sum()),
        "q_lt_0.05_and_abs_effect_gt_0.5": int((sig & (np.abs(eff) > 0.5)).sum()),
        "q_lt_0.05_and_effect_gt_0.5": int((sig & (eff > 0.5)).sum()),
        "q_lt_0.05_and_effect_lt_-0.5": int((sig & (eff < -0.5)).sum()),
        "q_lt_0.05_all_tested_any_chrom": int((tested & (q < 0.05)).sum()),
        "alt_BH_over_autosomal_X_only": {
            "q_lt_0.05": int(sig_ax.sum()),
            "q_lt_0.05_and_abs_effect_gt_1": int((sig_ax & (np.abs(eff) > 1)).sum()),
            "q_lt_0.05_and_abs_effect_gt_0.5": int((sig_ax & (np.abs(eff) > 0.5)).sum()),
        },
        "tested_with_nan_p": int(np.isnan(p[tested]).sum()),
    }
    yg = np.where(passf & (cls == "Y") & ~is_marker)[0]
    w1_genes = []
    for tkn in yg:
        w1_genes.append({"symbol": tok_sym[tkn], "ensembl_id": tok_ens[tkn], "token_id": int(tkn),
                         "pseudobulk_cpm_line": float(cpm_line[tkn]),
                         "effect": float(eff[tkn]), "p": float(p[tkn]), "q": float(q[tkn])})
    if len(yg):
        per_plate_mean = dd[:, yg].mean(axis=1)                   # (P,)
        mean_eff = float(per_plate_mean.mean())
        assert np.isclose(mean_eff, eff[yg].mean())
        brng = np.random.default_rng(BASE_SEED)
        bidx = brng.integers(0, P, size=(N_BOOT, P))
        boot = per_plate_mean[bidx].mean(axis=1)
        lo, hi = np.percentile(boot, [2.5, 97.5])
        ci = [float(lo), float(hi)]
    else:
        per_plate_mean, mean_eff, ci = np.array([]), None, None
    cls_counts = pd.Series(cls[tested]).value_counts().to_dict()
    out = {
        "genes_tested": int(tested.sum()),
        "genes_tested_by_chrom_class": {k: int(v) for k, v in cls_counts.items()},
        "markers_passing_cpm_filter": int((passf & is_marker).sum()),
        "W1": {"n_genes": int(len(yg)), "genes": w1_genes, "mean_effect": mean_eff,
               "ci95_bootstrap_plates": ci,
               "per_plate_mean_of_d": [float(x) for x in per_plate_mean]},
        "W2": w2,
    }
    return out, tested, p, q


def analyse(matched, dropped, keep_table=False):
    res = {}
    tables = {}
    gene_tok = np.zeros(N_TOK, bool)
    gene_tok[3:] = True
    for line, M in matched.items():
        plates = sorted(M.plate_num.unique())
        P = len(plates)
        pidx = {p: i for i, p in enumerate(plates)}
        # group row = 2*plate_index + (0 if yzero else 1)
        grow = np.array([2 * pidx[p] for p in M.plate_num.values]) + (~M.yzero.values).astype(int)
        G = sp.csr_matrix((np.ones(len(M)), (grow, M.cell_idx.values)), shape=(2 * P, X.shape[0]))
        PB = np.asarray((G @ X).todense(), dtype=np.float64)       # (2P, N_TOK)
        D = np.bincount(grow, weights=M.depth.values.astype(float), minlength=2 * P)
        assert np.allclose(PB.sum(axis=1), D)
        C0, C1 = PB[0::2], PB[1::2]
        D0, D1 = D[0::2], D[1::2]
        cpm0 = C0 / D0[:, None] * 1e6
        cpm1 = C1 / D1[:, None] * 1e6
        cpm_line = (C0.sum(0) + C1.sum(0)) / (D0.sum() + D1.sum()) * 1e6
        dd = np.log2((cpm0 + 1.0) / (cpm1 + 1.0))                 # (P, N_TOK)
        eff = dd.mean(axis=0)
        passf = gene_tok & (cpm_line >= CPM_MIN)
        fam, tested, p, q = family(passf, dd, eff, cpm_line, P)
        markers_rep = []
        for m, mt in zip(MARKERS, marker_tok):
            markers_rep.append({"symbol": m, "pseudobulk_cpm_line": float(cpm_line[mt]),
                                "passes_cpm_filter": bool(cpm_line[mt] >= CPM_MIN),
                                "effect": float(eff[mt]),
                                "cpm_yzero_sum_over_plates": float(cpm0[:, mt].sum())})
        res[line] = {
            "plates_used": [int(x) for x in plates],
            "n_plates": P,
            "matched_cells_per_group": int(M.yzero.sum()),
            **fam,
            "markers_reported_apart": markers_rep,
            "marker_share_of_ypos_depth_mean_over_plates": float((C1[:, marker_tok].sum(1) / D1).mean()),
        }
        # Alternative reading of the CPM filter: include the matched cells of plates dropped by the 50-cell rule
        Dm = dropped[line]
        if len(Dm):
            Gd = sp.csr_matrix((np.ones(len(Dm)), (np.zeros(len(Dm), int), Dm.cell_idx.values)),
                               shape=(1, X.shape[0]))
            cd = np.asarray((Gd @ X).todense(), dtype=np.float64).ravel()
            cpm_alt = (C0.sum(0) + C1.sum(0) + cd) / (D0.sum() + D1.sum() + Dm.depth.sum()) * 1e6
            fam_alt, _, _, _ = family(gene_tok & (cpm_alt >= CPM_MIN), dd, eff, cpm_alt, P)
            res[line]["alt_cpm_filter_incl_dropped_plates"] = {
                "genes_tested": fam_alt["genes_tested"],
                "W1_n_genes": fam_alt["W1"]["n_genes"],
                "W1_mean_effect": fam_alt["W1"]["mean_effect"],
                "W1_ci95": fam_alt["W1"]["ci95_bootstrap_plates"],
                "W2_q_lt_0.05_autosomal_and_X": fam_alt["W2"]["q_lt_0.05_autosomal_and_X"],
                "W2_abs_gt_1": fam_alt["W2"]["q_lt_0.05_and_abs_effect_gt_1"],
                "W2_abs_gt_0.5": fam_alt["W2"]["q_lt_0.05_and_abs_effect_gt_0.5"],
            }
        if keep_table:
            tt_idx = np.where(tested)[0]
            tables[line] = pd.DataFrame({
                "line": line, "token_id": tt_idx, "symbol": tok_sym[tt_idx], "ensembl_id": tok_ens[tt_idx],
                "chrom": tok_chrom[tt_idx], "chrom_class": tok_class[tt_idx], "cpm_line": cpm_line[tt_idx],
                "effect": eff[tt_idx], "p": p[tt_idx], "q": q[tt_idx], "plates": P})
    return res, tables


def run(seed_base, anchor=0.0, keep_table=False):
    matched, dropped, roster = match(seed_base, anchor)
    res, tables = analyse(matched, dropped, keep_table)
    return {"seed_base": seed_base, "bin_anchor_log2": anchor, "roster": roster, "results": res}, tables


results = {
    "plan": "plan/PLAN_E3_within_line_A549.md",
    "implementation": "independent_check_e3/recompute_e3.py",
    "versions": {"python": sys.version.split()[0], "numpy": np.__version__, "scipy": scipy.__version__,
                 "pandas": pd.__version__, "pyarrow": pa.__version__},
    "choices": {
        "min_depth": "depth >= 2000",
        "depth_bins": "bin = floor((log2(depth) - 0) / 0.25); edges at every multiple of 0.25 in log2(depth); "
                      "with depth >= 2000 the lowest bin used is [10.75, 11.0), of which only [log2 2000=10.966, 11.0) "
                      "is populated",
        "matching": "per line and plate: fresh numpy.random.default_rng(seed_base + plate_number) (PCG64); "
                    "cells sorted by BARCODE_SUB_LIB_ID; bins visited in ascending order; in each bin the larger "
                    "group is reduced to the smaller group's size by rng.choice(n_larger, size=n_smaller, "
                    "replace=False); no RNG call when the groups are equal or the smaller is empty. "
                    "Both DMSO wells of a plate are pooled.",
        "plate_rule": "plate kept if matched cells per group (equal by construction) >= 50",
        "cpm_filter": "CPM over the summed pseudobulk of all matched cells of the line in kept plates "
                      "(both groups) >= 5; gene tokens 3..62712; the 8 markers removed from the test family. "
                      "Re-applied for every matching seed. Alternative (reported as "
                      "alt_cpm_filter_incl_dropped_plates where a line drops plates): also count matched cells "
                      "of plates dropped by the 50-cell rule in the filter pseudobulk; the test still uses kept plates.",
        "sensitivity": "sensitivity_bins_anchored_at_log2_2000 repeats the primary seed with bin edges at "
                       "log2(2000) + k*0.25 instead of k*0.25.",
        "effect": "d = log2((CPM_yzero + 1)/(CPM_ypos + 1)) per kept plate; effect = mean over plates",
        "test": "scipy.stats.ttest_1samp(d, 0), two-sided, df = plates - 1",
        "BH": "Benjamini-Hochberg over all tested genes of the line (every chromosome class), q capped at 1; "
              "W2 counts then restricted to autosomal and X genes. An alternative with BH over autosomal + X "
              "tested genes only is also reported.",
        "W1_genes": "chrom_class == 'Y' in gene_chrom.tsv, not one of the 8 markers, passing the CPM filter",
        "W1_bootstrap": "per-plate mean of d over the W1 genes; 2000 resamples of plates with replacement "
                        "(rng = numpy.random.default_rng(20261127), fresh per line, integers(0, P, (2000, P))); "
                        "95% percentile interval (numpy.percentile, linear). Bootstrap seed held at 20261127 for "
                        "every matching seed.",
        "abs_effect_thresholds": "strict: |effect| > 1 and |effect| > 0.5",
        "replicate_seed_bases": REPLICATE_BASES,
    },
}
results["input_check"] = check
results["input_oddities"] = oddities

log("primary run")
primary, tables = run(BASE_SEED, keep_table=True)
results["primary"] = primary
pd.concat(tables.values(), ignore_index=True).to_csv(OUT / "independent_tested_genes_seed20261127.tsv",
                                                    sep="\t", index=False, float_format="%.6g")
results["replicates"] = []
for sb in REPLICATE_BASES:
    log("replicate", sb)
    r, _ = run(sb)
    results["replicates"].append(r)
log("sensitivity: bins anchored at log2(2000)")
sens, _ = run(BASE_SEED, anchor=float(np.log2(MIN_DEPTH)))
results["sensitivity_bins_anchored_at_log2_2000"] = sens

# compact summary across seeds
summary = {}
for line in LINES:
    rows = []
    for r in [results["primary"]] + results["replicates"]:
        rr = r["results"][line]
        rows.append({
            "seed_base": r["seed_base"],
            "plates_kept": rr["n_plates"],
            "matched_cells_per_group": rr["matched_cells_per_group"],
            "genes_tested": rr["genes_tested"],
            "W1_n_genes": rr["W1"]["n_genes"],
            "W1_genes": [g["symbol"] for g in rr["W1"]["genes"]],
            "W1_mean_effect": rr["W1"]["mean_effect"],
            "W1_ci95": rr["W1"]["ci95_bootstrap_plates"],
            "W2_q_lt_0.05_autosomal_and_X": rr["W2"]["q_lt_0.05_autosomal_and_X"],
            "W2_abs_gt_1": rr["W2"]["q_lt_0.05_and_abs_effect_gt_1"],
            "W2_abs_gt_0.5": rr["W2"]["q_lt_0.05_and_abs_effect_gt_0.5"],
        })
    summary[line] = rows
results["summary_by_seed"] = summary
spread = {}
for line, rows in summary.items():
    sp_ = {}
    for k in ["genes_tested", "W1_mean_effect", "W2_q_lt_0.05_autosomal_and_X", "W2_abs_gt_1", "W2_abs_gt_0.5"]:
        v = np.array([r[k] for r in rows], float)
        sp_[k] = {"min": float(v.min()), "max": float(v.max()), "mean": float(v.mean()),
                  "sd": float(v.std(ddof=1))}
    sp_["W1_ci95_lower_min_max"] = [float(min(r["W1_ci95"][0] for r in rows)),
                                    float(max(r["W1_ci95"][0] for r in rows))]
    sp_["W1_ci95_upper_min_max"] = [float(min(r["W1_ci95"][1] for r in rows)),
                                    float(max(r["W1_ci95"][1] for r in rows))]
    spread[line] = sp_
results["spread_over_6_seeds_primary_plus_5"] = spread

with open(OUT / "independent_results_e3.json", "w") as fh:
    json.dump(results, fh, indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o))
log("done", f"{time.time() - t0:.0f}s")
