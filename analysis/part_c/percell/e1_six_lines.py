#!/usr/bin/env python3
"""E1, six lines with all genes: the ninth Y gene (TMSB4Y) and the matched autosomal control (M9).

Plan: plans/PLAN_E1_percell_Y_calls.md. Uses the vehicle cells of A549, LoVo and NCI-H460 (Y-present lines among the six
lines whose full rows were kept). Reads local files only.
"""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
from scipy import sparse

SEED = 20261127
Y8 = ["RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY", "ZFY", "USP9Y", "NLGN4Y"]
LINES = {"CVCL_0023": "A549", "CVCL_0399": "LoVo", "CVCL_0459": "NCI-H460"}
EDGES = [0, 1000, 2000, 4000, 8000, np.inf]
BIN_NAMES = ["<1,000", "1,000-1,999", "2,000-3,999", "4,000-7,999", ">=8,000"]
N_SETS = 200


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--dmso", type=Path, required=True, help="directory with six_lines/, pseudobulk_counts.parquet, genes.tsv")
    ap.add_argument("--gene-chrom", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)
    res = {"seed": SEED, "lines": list(LINES.values()), "notes": []}

    chrom = pd.read_csv(a.gene_chrom, sep="\t")
    tok = dict(zip(chrom.gene_symbol, chrom.token_id))
    assert chrom.token_id.is_unique
    autosomal = set(chrom[chrom.chrom_class == "autosome"].token_id)
    y_tokens = [int(chrom[chrom.gene_symbol == g].token_id.iloc[0]) for g in Y8]
    tmsb4y = int(chrom[chrom.gene_symbol == "TMSB4Y"].token_id.iloc[0])

    # ---- pseudobulk CPM per line (all vehicle cells of the line), and matched candidates for each Y gene
    pb = pq.read_table(a.dmso / "pseudobulk_counts.parquet", columns=["cell_line_id", "token_id", "count"],
                       filters=[("cell_line_id", "in", list(LINES))]).to_pandas()
    pb = pb.groupby(["cell_line_id", "token_id"], observed=True)["count"].sum().reset_index()
    cand, cpm_tab = {}, []
    for cid, name in LINES.items():
        p = pb[pb.cell_line_id == cid].set_index("token_id")["count"]
        cpm = p / p.sum() * 1e6
        auto = cpm[cpm.index.isin(list(autosomal))]
        cand[cid] = []
        for g, t in zip(Y8, y_tokens):
            c = float(cpm.get(t, 0.0))
            pool = auto[(auto >= 0.9 * c) & (auto <= 1.1 * c)].index.to_numpy() if c > 0 else np.array([], int)
            cand[cid].append(pool)
            cpm_tab.append({"line": name, "y_gene": g, "y_cpm": c, "n_matched_autosomal_genes": int(len(pool)),
                            "matched_cpm_median": float(auto.loc[pool].median()) if len(pool) else np.nan})
        cpm_tab.append({"line": name, "y_gene": "TMSB4Y (ninth gene)", "y_cpm": float(cpm.get(tmsb4y, 0.0)),
                        "n_matched_autosomal_genes": 0, "matched_cpm_median": np.nan})
    pd.DataFrame(cpm_tab).to_csv(a.out / "e1_six_matching.tsv", sep="\t", index=False, float_format="%.6g")
    needed = sorted(set(y_tokens) | {tmsb4y} | {int(t) for cid in LINES for pool in cand[cid] for t in pool})
    col_of = np.full(int(chrom.token_id.max()) + 1, -1, np.int64)
    col_of[needed] = np.arange(len(needed))

    # ---- read every vehicle cell of the three lines; keep the needed genes and the depth
    parts = {cid: [] for cid in LINES}
    depth = {cid: [] for cid in LINES}
    ident = {cid: [] for cid in LINES}
    for f in sorted((a.dmso / "six_lines").glob("plate*.parquet")):
        pf = pq.ParquetFile(f)
        for rg in range(pf.metadata.num_row_groups):
            t = pf.read_row_group(rg, columns=["genes", "expressions", "cell_line_id", "plate", "BARCODE_SUB_LIB_ID"])
            g = pa.chunked_array(t.column("genes")).combine_chunks()
            e = pa.chunked_array(t.column("expressions")).combine_chunks()
            off = g.offsets.to_numpy()
            assert (off == e.offsets.to_numpy()).all()
            tk = g.values.to_numpy(zero_copy_only=False)[off[0]:off[-1]]
            vl = e.values.to_numpy(zero_copy_only=False)[off[0]:off[-1]]
            off = off - off[0]
            n = t.num_rows
            row = np.repeat(np.arange(n), np.diff(off))
            gene = tk >= 3                      # tokens 0 to 2 are special (the first entry of each cell is CLS)
            tot = np.bincount(row[gene], weights=vl[gene], minlength=n)
            cols = col_of[tk]
            keep = gene & (cols >= 0) & (vl > 0)
            m = sparse.csr_matrix((vl[keep], (row[keep], cols[keep])), shape=(n, len(needed)))
            line = t.column("cell_line_id").to_numpy(zero_copy_only=False)
            bc = t.column("BARCODE_SUB_LIB_ID").to_numpy(zero_copy_only=False)
            pl = t.column("plate").to_numpy(zero_copy_only=False)
            for cid in LINES:
                s = np.flatnonzero(line == cid)
                if len(s):
                    parts[cid].append(m[s])
                    depth[cid].append(tot[s])
                    ident[cid].append(pd.DataFrame({"plate": pl[s], "BARCODE_SUB_LIB_ID": bc[s]}))

    cm = pd.read_parquet(a.dmso / "cells_markers.parquet",
                         columns=["plate", "BARCODE_SUB_LIB_ID", "cell_line_id", "total_umi", "y8"])
    rows, tm_rows = [], []
    for cid, name in LINES.items():
        M = sparse.vstack(parts[cid]).tocsc()
        d = np.concatenate(depth[cid])
        ids = pd.concat(ident[cid], ignore_index=True)
        ycols = col_of[y_tokens]
        y8 = np.asarray(M[:, ycols].sum(axis=1)).ravel()
        # check against the per-cell marker table
        ref = cm[cm.cell_line_id == cid].merge(ids.assign(depth=d, y8_here=y8), on=["plate", "BARCODE_SUB_LIB_ID"],
                                                validate="one_to_one")
        assert len(ref) == len(ids) == (cm.cell_line_id == cid).sum(), (name, len(ref), len(ids))
        assert (ref.total_umi == ref.depth).all() and (ref.y8 == ref.y8_here).all(), name
        tm = np.asarray(M[:, col_of[tmsb4y]].todense()).ravel()
        zero8 = y8 == 0
        tm_rows.append({"line": name, "n_cells": int(len(d)), "cells_without_UMI_of_8_genes": int(zero8.sum()),
                        "of_those_with_TMSB4Y_UMI": int((zero8 & (tm > 0)).sum()),
                        "share": float((zero8 & (tm > 0)).sum() / zero8.sum()),
                        "zero_share_8_genes": float(zero8.mean()), "zero_share_9_genes": float((zero8 & (tm == 0)).mean()),
                        "TMSB4Y_share_of_9_gene_UMIs": float(tm.sum() / (tm.sum() + y8.sum()))})
        # 200 control sets, one matched autosomal gene per Y gene (genes with no candidates contribute nothing,
        # as a Y gene with zero count contributes nothing to the Y sum)
        binidx = np.digitize(d, EDGES[1:-1])
        subsets = [("all", np.ones(len(d), bool))] + [(b, binidx == i) for i, b in enumerate(BIN_NAMES)]
        Mz = (M > 0).astype(np.int8).tocsc()
        ctrl = np.zeros((N_SETS, len(subsets)))
        ctrl_sum = np.zeros(N_SETS)
        for k in range(N_SETS):
            chosen = []
            for pool in cand[cid]:
                free = np.setdiff1d(pool, chosen)
                if len(free):
                    chosen.append(int(rng.choice(free)))
            any_umi = np.asarray(Mz[:, col_of[chosen]].sum(axis=1)).ravel() > 0
            ctrl_sum[k] = float(M[:, col_of[chosen]].sum() / d.sum() * 1e6)
            for j, (_, sel) in enumerate(subsets):
                ctrl[k, j] = (~any_umi[sel]).mean() if sel.sum() else np.nan
        y_cpm_cells = float(y8.sum() / d.sum() * 1e6)
        for j, (label, sel) in enumerate(subsets):
            if sel.sum() < 100:
                continue
            yz = float(zero8[sel].mean())
            c = ctrl[:, j]
            rows.append({"line": name, "depth_bin": label, "n_cells": int(sel.sum()), "y_zero_share": yz,
                         "control_zero_share_median": float(np.median(c)), "control_p05": float(np.percentile(c, 5)),
                         "control_p95": float(np.percentile(c, 95)), "control_min": float(c.min()), "control_max": float(c.max()),
                         "ratio_y_to_control_median": yz / float(np.median(c)) if np.median(c) > 0 else np.nan,
                         "share_of_control_sets_at_or_above_y": float((c >= yz).mean()),
                         "y_sum_cpm": y_cpm_cells, "control_sum_cpm_median": float(np.median(ctrl_sum))})
        pd.DataFrame(ctrl, columns=[s[0] for s in subsets]).assign(line=name, control_sum_cpm=ctrl_sum).to_csv(
            a.out / f"e1_six_control_sets_{name.replace('-', '')}.tsv", sep="\t", index=False, float_format="%.6g")
    m9 = pd.DataFrame(rows)
    m9.to_csv(a.out / "e1_six_autosomal_control.tsv", sep="\t", index=False, float_format="%.6g")
    tmt = pd.DataFrame(tm_rows)
    tmt.to_csv(a.out / "e1_six_tmsb4y.tsv", sep="\t", index=False, float_format="%.6g")
    res["tmsb4y"] = tm_rows
    res["tmsb4y_rule"] = {"threshold_share": 0.01, "re_extract_for_all_lines": bool((tmt.share > 0.01).any())}
    res["m9_overall"] = m9[m9.depth_bin == "all"].to_dict("records")
    res["checks"] = "depth and the 8-gene Y sum of every cell equal the per-cell marker table"
    (a.out / "e1_six_summary.json").write_text(json.dumps(res, indent=1) + "\n")
    pd.set_option("display.width", 250)
    print(tmt.to_string(index=False))
    print(pd.DataFrame(cpm_tab).to_string(index=False))
    print(m9.drop(columns=["control_min", "control_max"]).to_string(index=False))


if __name__ == "__main__":
    main()
