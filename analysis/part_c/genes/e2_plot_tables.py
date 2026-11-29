#!/usr/bin/env python3
"""E2: compact per-gene tables for the figure, with the pseudoautosomal flag (added after the planned run; no new test).

Adds the GRCh38 gene start and a PAR1 flag (X:10,001-2,781,479) to the per-gene discovery and replication results
of e2_analysis.py, and keeps the genes of the test family.
"""
import argparse
import gzip
import json
import re
from pathlib import Path

import pandas as pd

PAR1_END = 2781479


def gene_positions(gtf):
    rows = []
    with gzip.open(gtf, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.split("\t", 9)
            if p[2] == "gene":
                rows.append((re.search(r'gene_id "([^"]+)"', p[8]).group(1), p[0], int(p[3]), int(p[4])))
    return pd.DataFrame(rows, columns=["ensembl_id", "gtf_chrom", "start", "end"])


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--results", type=Path, required=True)
    ap.add_argument("--gtf", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    pos = gene_positions(a.gtf)
    summary = {}
    for contrast in ("Y", "XIST"):
        d = pd.read_csv(a.results / f"e2_plot_data/discovery_vs_replication_{contrast}.tsv", sep="\t")
        d = d[d.in_family == True].copy()  # noqa: E712
        d["ensembl_id"] = d.gene.str.split(".").str[0]
        d = d.merge(pos, on="ensembl_id", how="left")
        d["par1"] = (d.chrom.astype(str) == "X") & (d.end <= PAR1_END)
        keep = ["ensembl_id", "symbol", "chrom", "arm", "start", "par1", "discovery_effect", "discovery_p", "discovery_q",
                "repA_tested", "repA_effect", "repA_p", "replicated"]
        if contrast == "Y":
            keep += ["tahoe_tested", "tahoe_effect", "tahoe_p"]
        d[keep].to_csv(a.out / f"genes_{contrast}.tsv", sep="\t", index=False, float_format="%.6g")
        hit = d[d.discovery_q < 0.05]
        x = d.chrom.astype(str) == "X"
        summary[contrast] = {
            "genes_tested": int(len(d)), "par1_genes_tested": int(d.par1.sum()), "x_genes_tested": int(x.sum()),
            "q05": int(len(hit)), "q05_par1": int(hit.par1.sum()), "q05_x_outside_par1": int((x & ~d.par1 & (d.discovery_q < 0.05)).sum()),
            "q05_autosomal": int((~x & (d.discovery_q < 0.05)).sum()), "q05_lower": int((hit.discovery_effect < 0).sum()),
            "replicated": int(d.replicated.sum()), "replicated_par1": int((d.replicated & d.par1).sum()),
            "replicated_x_outside_par1": int((d.replicated & x & ~d.par1).sum()), "replicated_autosomal": int((d.replicated & ~x).sum()),
            "par1_tested_negative": int((d.par1 & (d.discovery_effect < 0)).sum()),
            "par1_mean_effect": float(d[d.par1].discovery_effect.mean()),
            "q05_genes_par1": sorted(hit[hit.par1].symbol), "q05_genes_x_outside_par1": sorted(hit[(hit.chrom.astype(str) == "X") & ~hit.par1].symbol),
            "q05_genes_autosomal": sorted(hit[hit.chrom.astype(str) != "X"].symbol), "replicated_genes": sorted(d[d.replicated].symbol),
            "smallest_q_autosomal": float(d[~x].discovery_q.min()),
            "n_abs_effect_gt1_q05": int(((hit.discovery_effect.abs() > 1)).sum())}
    (a.out / "genes_summary.json").write_text(json.dumps(summary, indent=1) + "\n")
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
