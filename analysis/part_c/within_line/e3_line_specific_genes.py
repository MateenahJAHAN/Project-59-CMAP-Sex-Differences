#!/usr/bin/env python3
"""E3, added after the planned run (descriptive): are the cells without a Y UMI cells of another line?

In a pooled culture a cell can be assigned to the wrong line. If a share m of a line's cells without a Y UMI were
cells of other lines, genes that the line expresses far more than the other 49 lines would be lower in those cells,
by about log2(1 - m). Line-specific genes are taken from the vehicle pseudobulk of all 50 lines: CPM of at least 20
in the line and at least 10 times the mean CPM of the other lines. Their differences are read from the per-line gene
tables of e3_within_line.py. Nothing new is computed from single cells.
"""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

LINES = ["A549", "LoVo", "NCI-H460"]
MIN_CPM, MIN_RATIO = 20, 10


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--results", type=Path, required=True, help="Folder with genes_tested_<line>.tsv")
    ap.add_argument("--pseudobulk", type=Path, required=True, help="Vehicle pseudobulk counts of all lines (parquet)")
    ap.add_argument("--groups", type=Path, required=True, help="Pseudobulk groups, which name each line id")
    a = ap.parse_args()
    groups = pd.read_csv(a.groups, sep="\t", usecols=["cell_line_id", "cell_name"]).drop_duplicates()
    line_id = dict(zip(groups.cell_name, groups.cell_line_id.astype(str)))
    pb = pd.read_parquet(a.pseudobulk, columns=["cell_line_id", "token_id", "count"])
    pb["cell_line_id"] = pb.cell_line_id.astype(str)
    counts = pb.groupby(["cell_line_id", "token_id"], observed=True)["count"].sum().unstack(fill_value=0)
    cpm = counts.div(counts.sum(axis=1), axis=0) * 1e6
    out, summary = [], {"min_cpm": MIN_CPM, "min_ratio_to_other_lines": MIN_RATIO, "lines_in_pseudobulk": int(len(cpm))}
    for name in LINES:
        own = cpm.loc[line_id[name]]
        others = cpm.drop(index=line_id[name]).mean(axis=0)
        specific = own.index[(own >= MIN_CPM) & (own >= MIN_RATIO * others)]
        g = pd.read_csv(a.results / f"genes_tested_{name}.tsv", sep="\t")
        g = g[g.chrom_class.isin(["autosome", "X"]) & g.token_id.isin(specific)].copy()
        g["line"] = name
        g["line_cpm_all_cells"] = own.reindex(g.token_id).to_numpy()
        g["other_lines_mean_cpm"] = others.reindex(g.token_id).to_numpy()
        out.append(g[["line", "gene_symbol", "ensembl_id", "token_id", "line_cpm_all_cells", "other_lines_mean_cpm",
                      "effect", "p", "q", "plates"]])
        summary[name] = {"line_specific_genes_tested": int(len(g)), "mean_effect": float(g.effect.mean()),
                         "median_effect": float(g.effect.median()), "effect_p10": float(g.effect.quantile(0.1)),
                         "negative": int((g.effect < 0).sum()), "q05_lower": int(((g.q < 0.05) & (g.effect < 0)).sum()),
                         "q05_higher": int(((g.q < 0.05) & (g.effect > 0)).sum())}
    # What the mean would be if a share of the cells without a Y UMI were cells that do not express these genes.
    summary["expected_effect_if_share_foreign"] = {str(m): float(np.log2(1 - m)) for m in (0.1, 0.25, 0.5, 0.8)}
    table = pd.concat(out).sort_values(["line", "line_cpm_all_cells"], ascending=[True, False])
    table.to_csv(a.results / "added_line_specific_genes.tsv", sep="\t", index=False, float_format="%.6g")
    (a.results / "added_line_specific_summary.json").write_text(json.dumps(summary, indent=1) + "\n")
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
