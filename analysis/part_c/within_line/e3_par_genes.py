#!/usr/bin/env python3
"""E3, added after the planned run (descriptive): effects of pseudoautosomal genes in the within-line comparison.

PAR genes sit on both X and Y and are annotated to X in Ensembl. A cell population that has lost the Y chromosome
loses one copy of each. Reads the per-line gene tables of e3_within_line.py; computes nothing new from cells.
GRCh38 PAR1: X:10,001-2,781,479; PAR2: X:155,701,383-156,030,895.
"""
import argparse
import gzip
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

PAR1, PAR2 = (10001, 2781479), (155701383, 156030895)
LINES = ["A549", "LoVo", "NCI-H460"]


def gene_positions(gtf):
    rows = []
    with gzip.open(gtf, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.split("\t", 9)
            if p[2] != "gene":
                continue
            rows.append((re.search(r'gene_id "([^"]+)"', p[8]).group(1), p[0], int(p[3]), int(p[4])))
    return pd.DataFrame(rows, columns=["ensembl_id", "gtf_chrom", "start", "end"])


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--results", type=Path, required=True)
    ap.add_argument("--gtf", type=Path, required=True)
    a = ap.parse_args()
    pos = gene_positions(a.gtf)
    out, summary = [], {}
    for name in LINES:
        g = pd.read_csv(a.results / f"genes_tested_{name}.tsv", sep="\t").merge(pos, on="ensembl_id", how="left")
        x = g.chrom_class == "X"
        g["region"] = np.where(x & (g.end <= PAR1[1]), "PAR1", np.where(x & (g.start >= PAR2[0]), "PAR2", ""))
        par = g[g.region != ""].assign(line=name)
        rest = g[(g.chrom_class.isin(["autosome", "X"])) & (g.region == "")]
        out.append(par[["line", "gene_symbol", "ensembl_id", "region", "start", "line_cpm_matched", "effect", "p", "q", "plates"]])
        p1 = par[par.region == "PAR1"]
        summary[name] = {"par1_genes_tested": int(len(p1)), "par1_q05": int((p1.q < 0.05).sum()),
                         "par1_negative": int((p1.effect < 0).sum()), "par1_mean_effect": float(p1.effect.mean()),
                         "par1_median_effect": float(p1.effect.median()),
                         "par2_genes_tested": int((par.region == "PAR2").sum()),
                         "par_genes_tested": int(len(par)), "par_q05": int((par.q < 0.05).sum()),
                         "other_genes_tested": int(len(rest)), "other_mean_effect": float(rest.effect.mean()),
                         "other_effect_p05": float(rest.effect.quantile(0.05)), "other_effect_p95": float(rest.effect.quantile(0.95)),
                         "other_effect_p01": float(rest.effect.quantile(0.01)), "other_effect_p99": float(rest.effect.quantile(0.99))}
    pd.concat(out).sort_values(["line", "region", "start"]).to_csv(a.results / "added_par_genes.tsv", sep="\t", index=False, float_format="%.6g")
    (a.results / "added_par_summary.json").write_text(json.dumps(summary, indent=1) + "\n")
    print(json.dumps(summary, indent=1))
    print(pd.concat(out)[lambda d: d.line == "A549"].sort_values("start").to_string(index=False))


if __name__ == "__main__":
    main()
