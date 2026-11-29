#!/usr/bin/env python3
"""E3 check: recompute effect, p and line CPM for a few genes per line straight from the raw plate rows and the
written cell roster (roster_cells.tsv.gz in the results folder), without the main script's code, and compare with the
genes_tested_<line>.tsv tables. Genes: the 3 smallest-p genes of each line, 3 random tested genes of each line
(random_state 0), PRKY and TXLNGY; every one of them that is tested in a line is compared.

Usage: python -I e3_recheck_from_roster.py --six-lines DIR --results DIR
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy import stats

LINES = {"CVCL_0023": "A549", "CVCL_0399": "LoVo", "CVCL_0459": "NCI-H460"}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--six-lines", type=Path, required=True)
    ap.add_argument("--results", type=Path, required=True)
    a = ap.parse_args()
    rc = pd.read_csv(a.results / "roster_cells.tsv.gz", sep="\t", keep_default_na=False)
    rc = rc[rc.group_main != ""]
    key = dict(zip(rc.plate + "|" + rc.BARCODE_SUB_LIB_ID, rc.group_main))
    gt = {l: pd.read_csv(a.results / f"genes_tested_{l}.tsv", sep="\t") for l in LINES.values()}
    toks = set()
    for g in gt.values():
        toks |= set(g.token_id.head(3)) | set(g.token_id.sample(3, random_state=0)) | {2110, 6374}
    toks = sorted(int(t) for t in toks)
    acc = {}
    for p in range(1, 15):
        pf = pq.ParquetFile(a.six_lines / f"plate{p}.parquet")
        for rg in range(pf.metadata.num_row_groups):
            t = pf.read_row_group(rg, columns=["genes", "expressions", "cell_line_id", "plate", "BARCODE_SUB_LIB_ID"]).to_pydict()
            for g, e, cl, pl, bc in zip(t["genes"], t["expressions"], t["cell_line_id"], t["plate"], t["BARCODE_SUB_LIB_ID"]):
                grp = key.get(pl + "|" + bc)
                if grp is None or cl not in LINES:
                    continue
                g = np.array(g)
                e = np.array(e)
                m = g >= 3
                v = acc.setdefault((LINES[cl], p, grp), np.zeros(1 + len(toks)))
                v[0] += e[m].sum()
                d = dict(zip(g[m].tolist(), e[m].tolist()))
                v[1:] += [d.get(tk, 0.0) for tk in toks]
    out = []
    for l in LINES.values():
        plates = sorted({k[1] for k in acc if k[0] == l})
        Z = np.array([acc[(l, p, "Y-zero")] for p in plates])
        P = np.array([acc[(l, p, "Y-positive")] for p in plates])
        cz = Z[:, 1:] / Z[:, :1] * 1e6
        cp = P[:, 1:] / P[:, :1] * 1e6
        d = np.log2((cz + 1) / (cp + 1))
        eff = d.mean(0)
        pv = stats.ttest_1samp(d, 0, axis=0).pvalue
        cpm = (Z[:, 1:].sum(0) + P[:, 1:].sum(0)) / (Z[:, 0].sum() + P[:, 0].sum()) * 1e6
        g = gt[l].set_index("token_id")
        for j, tk in enumerate(toks):
            if tk in g.index:
                out.append({"line": l, "gene_symbol": g.loc[tk, "gene_symbol"], "plates": len(plates), "effect_recomputed": eff[j],
                            "effect_table": g.loc[tk, "effect"], "p_recomputed": pv[j], "p_table": g.loc[tk, "p"],
                            "cpm_recomputed": cpm[j], "cpm_table": g.loc[tk, "line_cpm_matched"]})
    o = pd.DataFrame(out)
    o.to_csv(a.results / "check_recompute_from_roster.tsv", sep="\t", index=False, float_format="%.8g")
    rel = lambda x, y: float((np.abs(x - y) / np.abs(y).clip(1e-6)).max())
    print(f"{len(o)} gene x line values; max relative difference: effect {rel(o.effect_recomputed, o.effect_table):.2e}, "
          f"p {rel(o.p_recomputed, o.p_table):.2e}, cpm {rel(o.cpm_recomputed, o.cpm_table):.2e} (tables carry 6 significant figures)")


if __name__ == "__main__":
    main()
