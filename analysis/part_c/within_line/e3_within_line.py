#!/usr/bin/env python3
"""E3: within one cell line, do cells without a Y read differ from cells with one?

Plan: plans/PLAN_E3_within_line_A549.md (sha256 frozen in plans/PLAN_E3.sha256 before the first run).
Tahoe-100M vehicle (DMSO_TF) cells of A549 (CVCL_0023), LoVo (CVCL_0399) and NCI-H460 (CVCL_0459), 14 plates.
Reads local files only; plate files are processed one row group at a time. No drug-response data. No figures.

Outcomes W1 to W7 as in the plan; also W1 and W2 for 5 further matching seeds (plan, Checks).
Every reading of a point the plan leaves open is listed in CHOICES below and written to e3_summary.json.

Usage:
  python -I e3_within_line.py --six-lines DIR --cells-markers FILE --genes FILE --gene-chrom FILE \
      --gtf FILE --cytoband FILE --plan FILE --plan-sha FILE --manifest FILE --out DIR
"""
import argparse
import gzip
import hashlib
import json
import re
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import scipy
import statsmodels
from scipy import sparse, stats
from statsmodels.stats.multitest import multipletests

SEED = 20261127
Y8 = ["RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY", "ZFY", "USP9Y", "NLGN4Y"]
LINES = {"CVCL_0023": "A549", "CVCL_0399": "LoVo", "CVCL_0459": "NCI-H460"}
LINE_IDS = list(LINES)
CONTROL_LINES = ["LoVo", "NCI-H460"]
MIN_DEPTH = 2000
W7_DEPTH = 4000
BIN_WIDTH = 0.25
MIN_MATCHED = 50
W7_MIN_MATCHED = 30
W7_MIN_PLATES = 5
CPM_MIN = 5.0
N_BOOT = 2000
N_SETS = 20
CPM_TOL = 0.10
Q_MAX = 0.05
ARM_MIN_GENES = 30
EXTRA_SEED_BASES = [SEED + 1000 * s for s in range(1, 6)]
N_TOK = 62713  # token ids 0..62712; 0..2 are special
PLATES = list(range(1, 15))

CHOICES = [
    "Depth bins: floor(log2(depth) / 0.25), i.e. bin edges at multiples of 0.25 on log2(depth) (anchored at 0, not at log2(2000)).",
    "Matching RNG: numpy default_rng(seed_base + plate number), one fresh generator per line and plate; bins visited in ascending order; "
    "in each bin only the larger group is drawn from, rng.choice(cells, size=smaller, replace=False), cells in cells_markers.parquet order. "
    "Equal-sized bins and bins with an empty group make no draw. The number of matched cells per plate does not depend on the seed.",
    "Plate kept if matched cells per group >= 50 (W7: >= 30); cells of a dropped plate are unused. 'Line pseudobulk over all its matched cells' "
    "= sum over kept plates and both groups; CPM = summed counts / summed depth * 1e6, depth = total UMIs over gene tokens.",
    "Test family per line and grouping: genes (tokens >= 3) with line pseudobulk CPM >= 5 over the matched cells, minus the grouping's 8 marker genes "
    "(Y grouping: the 8 Y markers; control grouping: its 8 chosen autosomal genes, the Y markers then stay in the family as ordinary genes). "
    "All chromosome classes (autosome, X, Y, MT, other, unannotated) are in the BH family; W2 counts only autosome and X.",
    "t test: scipy.stats.ttest_1samp(d, 0) over kept plates; a gene whose d has zero variance (p undefined) would be given p = 1 (count recorded).",
    "BH: statsmodels multipletests(method='fdr_bh') over the test family of the line and grouping.",
    "Bootstrap over plates: default_rng(20261127).integers(0, n_plates, size=(2000, n_plates)) drawn once per line and grouping and used for W1 and "
    "every W4 arm; the statistic is the mean over the resampled plates of the per-plate gene mean (equal to the mean over genes of the per-gene mean); "
    "interval = 2.5th and 97.5th percentiles (numpy linear interpolation).",
    "W1 genes: chrom_class == 'Y' in gene_chrom.tsv, minus the 8 markers, that are in the test family of that grouping.",
    "W2: counts at q < 0.05 among autosomal and X genes; '|effect| > 1' and '> 0.5' are counted among those q < 0.05 genes (primary) "
    "and, as a secondary column, among all tested autosomal and X genes.",
    "W3 control sets: 'pseudobulk CPM in that line' read as the CPM over all vehicle cells of the line (every depth), as in E1. "
    "Candidates: autosomal genes with 0.9*c <= CPM <= 1.1*c (c = the Y marker's CPM); set k (k = 1..20) uses default_rng(20261127 + k), one Y marker "
    "at a time in the order RPS4Y1, DDX3Y, KDM5D, UTY, EIF1AY, ZFY, USP9Y, NLGN4Y, one uniform draw from candidates not yet chosen in that set "
    "(candidates sorted by token id). A marker with no candidate contributes no gene. Control groupings use matching seed 20261127 + plate.",
    "W4 arms: gene midpoint (GTF start+end)/2 against the centromere = end of the last 'p' band in UCSC hg38 cytoBand (p if midpoint <= it). "
    "Chromosomes 1-22, X, Y only. An arm is reported in a line if it has >= 30 tested genes in the Y-based grouping; each control grouping uses "
    "its own tested genes on that arm. Flag: Y-based mean < min or > max of the 20 control means, and its interval excludes zero.",
    "W5: phase from cells_markers.parquet over matched cells of kept plates, Y-based grouping.",
    "W6: overlap of the W2 lists (q < 0.05, autosomal and X) and Spearman correlation of effects over genes in both lines' test families. "
    "A LoVo vs NCI-H460 row and the three-line intersection are added.",
    "W7: depth >= 4000; a plate is kept if it has >= 30 matched cells per group; W7 is run for a line only if >= 5 plates are kept; "
    "matching seed 20261127 + plate; filter, test and bootstrap as in the main analysis.",
    "Further seeds (Checks): matching seed bases 20261127 + 1000*s, s = 1..5 (plate number added); only the matching changes; bootstrap seed stays 20261127.",
    "Reading rule, W2 part: a W2 gene is counted as 'also in the controls' if it is at q < 0.05 in either other line's W2 list or in any of the 60 "
    "control groupings (20 per line); the count against the line's own 20 control groupings is given too.",
]


class Log:
    def __init__(self, path):
        self.f = open(path, "w")
        self.t0 = time.time()

    def __call__(self, *a):
        s = " ".join(str(x) for x in a)
        line = f"[{time.time() - self.t0:8.1f}s] {s}"
        print(line, flush=True)
        self.f.write(line + "\n")
        self.f.flush()


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def plate_num(name):
    return int(re.fullmatch(r"plate(\d+)", name).group(1))


# ----------------------------------------------------------------------------------------------- gene annotation
def load_gene_info(gene_chrom, genes_tsv, gtf, cytoband, log):
    gc = pd.read_csv(gene_chrom, sep="\t", dtype={"chrom": str})
    gt = pd.read_csv(genes_tsv, sep="\t")
    assert gc.token_id.is_unique and gt.token_id.is_unique
    m = gt.merge(gc, on="token_id", suffixes=("_g", "_c"), validate="one_to_one")
    assert len(m) == len(gt) == len(gc)
    assert (m.gene_symbol_g == m.gene_symbol_c).all() and (m.ensembl_id_g == m.ensembl_id_c).all()
    assert gc.token_id.min() == 3 and gc.token_id.max() == N_TOK - 1
    # GTF gene records
    rows = []
    with gzip.open(gtf, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.split("\t", 9)
            if p[2] != "gene":
                continue
            rows.append((re.search(r'gene_id "([^"]+)"', p[8]).group(1), p[0], int(p[3]), int(p[4])))
    g = pd.DataFrame(rows, columns=["ensembl_id", "seq", "start", "end"])
    assert g.ensembl_id.is_unique
    # centromere: end of the last p band
    cb = pd.read_csv(cytoband, sep="\t", header=None, names=["chrom", "start", "end", "band", "stain"])
    cb["chrom"] = cb.chrom.str.replace("^chr", "", regex=True)
    main = [str(i) for i in range(1, 23)] + ["X", "Y"]
    cen = {}
    for c in main:
        s = cb[cb.chrom == c]
        pend = int(s[s.band.str.startswith("p")].end.max())
        qstart = int(s[s.band.str.startswith("q")].start.min())
        assert pend == qstart, (c, pend, qstart)
        acen = s[s.stain == "acen"]
        assert int(acen.start.min()) < pend < int(acen.end.max()), c
        cen[c] = pend
    gi = gc.merge(g, on="ensembl_id", how="left")
    n_mis = int((gi.seq.notna() & (gi.seq.astype(str) != gi.chrom.astype(str))).sum())
    mid = (gi.start + gi.end) / 2
    arm = []
    for c, mp in zip(gi.chrom.astype(str), mid):
        if c in cen and np.isfinite(mp):
            arm.append(c + ("p" if mp <= cen[c] else "q"))
        else:
            arm.append("")
    gi["arm"] = arm
    info = {
        "symbol": np.array([""] * N_TOK, dtype=object), "ensembl": np.array([""] * N_TOK, dtype=object),
        "chrom": np.array([""] * N_TOK, dtype=object), "cls": np.array(["special"] * N_TOK, dtype=object),
        "arm": np.array([""] * N_TOK, dtype=object),
    }
    t = gi.token_id.to_numpy()
    info["symbol"][t] = gi.gene_symbol.to_numpy()
    info["ensembl"][t] = gi.ensembl_id.to_numpy()
    info["chrom"][t] = gi.chrom.fillna("").astype(str).to_numpy()
    info["cls"][t] = gi.chrom_class.to_numpy()
    info["arm"][t] = gi.arm.to_numpy()
    sym2tok = dict(zip(gi.gene_symbol, gi.token_id))
    info["y8_tokens"] = np.array([int(sym2tok[s]) for s in Y8])
    meta = {"genes": int(len(gc)), "gtf_gene_records": int(len(g)), "genes_without_gtf_record": int(gi.seq.isna().sum()),
            "gtf_chrom_mismatches": n_mis, "genes_with_arm": int((gi.arm != "").sum()), "centromere_bp": cen,
            "y_genes_in_gene_chrom": int((gc.chrom_class == "Y").sum())}
    log("genes", meta["genes"], "with arm", meta["genes_with_arm"], "without GTF record", meta["genes_without_gtf_record"],
        "chrom mismatches GTF vs gene_chrom", n_mis)
    return info, meta


# ----------------------------------------------------------------------------------------------- reading plates
def scan(six_dir, callback, log, tag):
    """Calls callback(cid, pnum, M, depth, keys, sample, drug) for each line block of each row group (plate by plate).
    M: csr (cells x N_TOK) of gene-token counts (tokens 0..2 dropped)."""
    files = sorted(six_dir.glob("plate*.parquet"), key=lambda p: plate_num(p.stem))
    assert [plate_num(f.stem) for f in files] == PLATES, [f.name for f in files]
    qc = {"rows_three_lines": 0, "special_entries": 0, "cells_first_entry_cls": 0, "duplicate_token_entries": 0,
          "zero_value_entries": 0, "non_integer_values": 0, "negative_gene_values": 0}
    for f in files:
        pnum = plate_num(f.stem)
        pf = pq.ParquetFile(f)
        for rg in range(pf.metadata.num_row_groups):
            t = pf.read_row_group(rg, columns=["genes", "expressions", "cell_line_id", "plate", "BARCODE_SUB_LIB_ID", "sample", "drug"])
            line = t.column("cell_line_id").to_numpy(zero_copy_only=False)
            rows = np.flatnonzero(np.isin(line, LINE_IDS))
            if len(rows) == 0:
                continue
            t = t.take(pa.array(rows))
            line = line[rows]
            g = pa.chunked_array(t.column("genes")).combine_chunks()
            e = pa.chunked_array(t.column("expressions")).combine_chunks()
            off = g.offsets.to_numpy()
            assert (off == e.offsets.to_numpy()).all()
            tk = g.values.to_numpy(zero_copy_only=False)[off[0]:off[-1]]
            vl = e.values.to_numpy(zero_copy_only=False)[off[0]:off[-1]].astype(np.float64)
            off = off - off[0]
            n = t.num_rows
            assert (np.diff(off) > 0).all()
            row = np.repeat(np.arange(n), np.diff(off))
            first = off[:-1]
            qc["rows_three_lines"] += n
            qc["special_entries"] += int((tk < 3).sum())
            qc["cells_first_entry_cls"] += int(((tk[first] == 1) & (vl[first] == -2)).sum())
            gene = tk >= 3
            qc["zero_value_entries"] += int((vl[gene] == 0).sum())
            qc["non_integer_values"] += int((vl[gene] != np.round(vl[gene])).sum())
            qc["negative_gene_values"] += int((vl[gene] < 0).sum())
            M = sparse.csr_matrix((vl[gene], (row[gene], tk[gene])), shape=(n, N_TOK))
            qc["duplicate_token_entries"] += int(gene.sum() - M.nnz)
            depth = np.asarray(M.sum(axis=1)).ravel()
            pl = t.column("plate").to_numpy(zero_copy_only=False)
            assert (pl == f"plate{pnum}").all(), f
            bc = t.column("BARCODE_SUB_LIB_ID").to_numpy(zero_copy_only=False)
            keys = pd.Series(pl).str.cat(pd.Series(bc), sep="|").to_numpy()
            smp = t.column("sample").to_numpy(zero_copy_only=False)
            drug = t.column("drug").to_numpy(zero_copy_only=False)
            for cid in LINE_IDS:
                s = np.flatnonzero(line == cid)
                if len(s):
                    callback(cid, pnum, M[s], depth[s], keys[s], smp[s], drug[s])
        log(f"{tag}: {f.name} done")
    return qc


# ----------------------------------------------------------------------------------------------- matching
def match_cells(pnum, depth, is_zero, min_depth, seed_base, min_matched):
    """Returns label (0 unused, 1 zero group, 2 positive group) and per-plate rows."""
    n = len(depth)
    label = np.zeros(n, np.int8)
    b = np.full(n, -10 ** 6, np.int64)
    elig = depth >= min_depth
    b[elig] = np.floor(np.log2(depth[elig]) / BIN_WIDTH).astype(np.int64)
    rows = []
    for p in PLATES:
        rng = np.random.default_rng(seed_base + p)
        idx = np.flatnonzero(elig & (pnum == p))
        bz, zz = b[idx], is_zero[idx]
        for bb in np.unique(bz):
            z = idx[(bz == bb) & zz]
            q = idx[(bz == bb) & ~zz]
            k = min(len(z), len(q))
            if k == 0:
                continue
            if len(z) > k:
                z = np.sort(rng.choice(z, size=k, replace=False))
            elif len(q) > k:
                q = np.sort(rng.choice(q, size=k, replace=False))
            label[z] = 1
            label[q] = 2
        m1 = int((label[idx] == 1).sum())
        m2 = int((label[idx] == 2).sum())
        assert m1 == m2
        kept = m1 >= min_matched
        if not kept:
            label[idx] = 0
        rows.append({"plate": p, "eligible_cells": int(len(idx)), "eligible_zero": int(zz.sum()), "eligible_positive": int((~zz).sum()),
                     "matched_per_group": m1, "kept": bool(kept)})
    return label, rows


# ----------------------------------------------------------------------------------------------- test
def analyse(A, D, gidx, kept_plates, marker_tokens, info):
    """A: (14, ncol, N_TOK) summed counts, D: (14, ncol) summed depth. Group columns 2*gidx (zero) and 2*gidx+1 (positive)."""
    pi = np.array(kept_plates) - 1
    Z = A[pi, 2 * gidx, :]
    P = A[pi, 2 * gidx + 1, :]
    dz = D[pi, 2 * gidx]
    dp = D[pi, 2 * gidx + 1]
    cpm_line = (Z.sum(0) + P.sum(0)) / (dz.sum() + dp.sum()) * 1e6
    tested = cpm_line >= CPM_MIN
    tested[:3] = False
    tested[marker_tokens] = False
    toks = np.flatnonzero(tested)
    cz = Z[:, toks] / dz[:, None] * 1e6
    cp = P[:, toks] / dp[:, None] * 1e6
    d = np.log2((cz + 1) / (cp + 1))
    eff = d.mean(0)
    _, p = stats.ttest_1samp(d, 0.0, axis=0)
    n_nan = int(np.isnan(p).sum())
    p = np.where(np.isnan(p), 1.0, p)
    q = multipletests(p, method="fdr_bh")[1]
    # markers (reported apart, no BH)
    mt = np.asarray(marker_tokens)
    mcz = Z[:, mt] / dz[:, None] * 1e6
    mcp = P[:, mt] / dp[:, None] * 1e6
    md = np.log2((mcz + 1) / (mcp + 1))
    with np.errstate(all="ignore"):
        _, mp = stats.ttest_1samp(md, 0.0, axis=0)
    boot_idx = np.random.default_rng(SEED).integers(0, len(pi), size=(N_BOOT, len(pi)))
    return {"toks": toks, "d": d, "eff": eff, "p": p, "q": q, "cpm_line": cpm_line[toks], "n_plates": int(len(pi)),
            "n_nan_p": n_nan, "boot_idx": boot_idx, "cpm_line_all": cpm_line,
            "markers": {"toks": mt, "eff": md.mean(0), "p": mp, "cpm_line": cpm_line[mt],
                        "cpm_zero_pooled": Z[:, mt].sum(0) / dz.sum() * 1e6, "cpm_pos_pooled": P[:, mt].sum(0) / dp.sum() * 1e6},
            "matched_per_group": None}


def boot_mean(r, mask):
    """Mean over the masked genes, with the percentile interval from the bootstrap over plates."""
    if mask.sum() == 0:
        return {"n_genes": 0, "mean": np.nan, "ci_lo": np.nan, "ci_hi": np.nan}
    per_plate = r["d"][:, mask].mean(1)
    boot = per_plate[r["boot_idx"]].mean(1)
    lo, hi = np.percentile(boot, [2.5, 97.5])
    return {"n_genes": int(mask.sum()), "mean": float(per_plate.mean()), "ci_lo": float(lo), "ci_hi": float(hi)}


def w1_mask(r, info, y8_tokens):
    return (info["cls"][r["toks"]] == "Y") & ~np.isin(r["toks"], y8_tokens)


def w2_counts(r, info):
    ax = np.isin(info["cls"][r["toks"]], ["autosome", "X"])
    sig = ax & (r["q"] < Q_MAX)
    a = np.abs(r["eff"])
    return {"n_tested": int(len(r["toks"])), "n_tested_autosomal_X": int(ax.sum()), "n_q05": int(sig.sum()),
            "n_q05_abs_gt1": int((sig & (a > 1)).sum()), "n_q05_abs_gt05": int((sig & (a > 0.5)).sum()),
            "n_q05_up": int((sig & (r["eff"] > 0)).sum()), "n_q05_down": int((sig & (r["eff"] < 0)).sum()),
            "n_tested_abs_gt1": int((ax & (a > 1)).sum()), "n_tested_abs_gt05": int((ax & (a > 0.5)).sum()),
            "n_nan_p_set_to_1": r["n_nan_p"]}


def w2_set(r, info):
    ax = np.isin(info["cls"][r["toks"]], ["autosome", "X"])
    return set(r["toks"][ax & (r["q"] < Q_MAX)].tolist())


def jf(x):
    """json-friendly"""
    if isinstance(x, dict):
        return {str(k): jf(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [jf(v) for v in x]
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.floating, float)):
        return None if not np.isfinite(x) else float(x)
    if isinstance(x, np.bool_):
        return bool(x)
    if isinstance(x, np.ndarray):
        return jf(x.tolist())
    return x


# ----------------------------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--six-lines", type=Path, required=True, help="directory with plate1.parquet .. plate14.parquet")
    ap.add_argument("--cells-markers", type=Path, required=True)
    ap.add_argument("--genes", type=Path, required=True, help="dmso/genes.tsv")
    ap.add_argument("--gene-chrom", type=Path, required=True)
    ap.add_argument("--gtf", type=Path, required=True, help="Ensembl GRCh38.110 GTF (gz)")
    ap.add_argument("--cytoband", type=Path, required=True, help="UCSC hg38 cytoBand.txt.gz")
    ap.add_argument("--plan", type=Path, required=True)
    ap.add_argument("--plan-sha", type=Path, required=True, help="plan/PLAN_E3.sha256")
    ap.add_argument("--manifest", type=Path, default=None, help="dmso/MANIFEST.sha256 (optional, to verify input hashes)")
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    log = Log(a.out / "run_log.txt")
    log("E3 within-line analysis; python", sys.version.split()[0], "numpy", np.__version__, "pandas", pd.__version__, "scipy",
        scipy.__version__, "statsmodels", statsmodels.__version__, "pyarrow", pa.__version__)
    log("argv:", " ".join(sys.argv))
    S = {"plan": {}, "seeds": {}, "inputs": {}, "choices": CHOICES, "checks": {}, "lines": {}}

    # ---- plan hash
    plan_sha = sha256(a.plan)
    frozen = a.plan_sha.read_text().split()[0]
    S["plan"] = {"file": a.plan.name, "sha256": plan_sha, "frozen_sha256": frozen, "matches_frozen": plan_sha == frozen,
                 "frozen_record": a.plan_sha.read_text().strip()}
    log("plan sha256", plan_sha, "matches frozen record:", plan_sha == frozen)
    assert plan_sha == frozen, "plan changed after freezing"
    S["seeds"] = {"base": SEED, "matching": "base + plate number", "control_sets": "base + set index (1..20)",
                  "bootstrap": SEED, "further_matching_seed_bases": EXTRA_SEED_BASES}

    # ---- input hashes
    files = {f"six_lines/plate{p}.parquet": a.six_lines / f"plate{p}.parquet" for p in PLATES}
    files.update({"cells_markers.parquet": a.cells_markers, "genes.tsv": a.genes, "gene_chrom.tsv": a.gene_chrom,
                  "gtf": a.gtf, "cytoBand.txt.gz": a.cytoband})
    manifest = {}
    if a.manifest is not None:
        for line in a.manifest.read_text().splitlines():
            h, name = line.split(None, 1)
            manifest[name.strip()] = h
    for k, f in files.items():
        h = sha256(f)
        ent = {"path": f.name, "bytes": f.stat().st_size, "sha256": h}
        if k in manifest:
            ent["manifest_sha256"] = manifest[k]
            ent["matches_manifest"] = h == manifest[k]
            assert h == manifest[k], k
        S["inputs"][k] = ent
    log("input hashes done;", sum("matches_manifest" in v for v in S["inputs"].values()), "checked against the dmso manifest")

    info, gmeta = load_gene_info(a.gene_chrom, a.genes, a.gtf, a.cytoband, log)
    S["gene_annotation"] = gmeta
    y8t = info["y8_tokens"]

    # ---- canonical cell tables (cells_markers order)
    cm = pd.read_parquet(a.cells_markers, columns=["plate", "sample", "drug", "cell_line_id", "BARCODE_SUB_LIB_ID", "total_umi",
                                                   "y8", "phase"] + Y8)
    cells = {}
    for cid in LINE_IDS:
        c = cm[cm.cell_line_id == cid].reset_index(drop=True).copy()
        c["phase"] = c.phase.astype(str)
        c["pnum"] = c.plate.map(plate_num).astype(np.int64)
        c["key"] = c.plate.str.cat(c.BARCODE_SUB_LIB_ID, sep="|")
        assert c.key.is_unique
        cells[cid] = c
        log(LINES[cid], "cells in cells_markers:", len(c))
    del cm
    kidx = {cid: pd.Index(cells[cid].key) for cid in LINE_IDS}

    # ---- pass A: depth, Y sum, per-gene line totals (all vehicle cells)
    n = {cid: len(cells[cid]) for cid in LINE_IDS}
    depthA = {cid: np.full(n[cid], np.nan) for cid in LINE_IDS}
    yA = {cid: np.full((n[cid], 8), np.nan) for cid in LINE_IDS}
    seen = {cid: np.zeros(n[cid], np.int64) for cid in LINE_IDS}
    tot = {cid: np.zeros(N_TOK) for cid in LINE_IDS}
    smp_ok = {cid: 0 for cid in LINE_IDS}
    drugs = set()

    def cbA(cid, pnum, M, depth, keys, smp, drug):
        ix = kidx[cid].get_indexer(keys)
        assert (ix >= 0).all()
        depthA[cid][ix] = depth
        yA[cid][ix] = M[:, y8t].toarray()
        seen[cid][ix] += 1
        tot[cid][:] += np.asarray(M.sum(axis=0)).ravel()
        smp_ok[cid] += int((cells[cid]["sample"].to_numpy()[ix] == smp).sum())
        drugs.update(set(drug.tolist()))

    qcA = scan(a.six_lines, cbA, log, "pass A")
    S["checks"]["parse"] = qcA
    log("parse QC", qcA)
    assert qcA["special_entries"] == qcA["rows_three_lines"] == qcA["cells_first_entry_cls"]
    assert drugs == {"DMSO_TF"}, drugs
    chk = {}
    for cid in LINE_IDS:
        c = cells[cid]
        assert (seen[cid] == 1).all(), (LINES[cid], int((seen[cid] != 1).sum()))
        assert smp_ok[cid] == n[cid]
        dep_eq = int((depthA[cid] == c.total_umi.to_numpy()).sum())
        y8_eq = int((yA[cid].sum(1) == c.y8.to_numpy()).sum())
        each_eq = int((yA[cid] == c[Y8].to_numpy()).all(axis=1).sum())
        chk[LINES[cid]] = {"cells": n[cid], "cells_read_once": int((seen[cid] == 1).sum()), "depth_equal": dep_eq, "y8_sum_equal": y8_eq,
                           "all_8_genes_equal": each_eq, "sample_equal": smp_ok[cid], "line_total_umi": float(tot[cid].sum()),
                           "line_total_equals_depth_sum": bool(tot[cid].sum() == depthA[cid].sum())}
        assert dep_eq == y8_eq == each_eq == n[cid], chk[LINES[cid]]
        assert tot[cid].sum() == depthA[cid].sum()
    S["checks"]["against_cells_markers"] = chk
    S["checks"]["drug_values_in_six_lines_rows"] = sorted(drugs)
    log("checks against cells_markers passed:", chk)

    # ---- W3 control sets (all-cell line CPM)
    auto_tok = np.flatnonzero(info["cls"] == "autosome")
    sets = {cid: [] for cid in LINE_IDS}
    set_rows = []
    pool_rows = []
    for cid in LINE_IDS:
        cpm_all = tot[cid] / tot[cid].sum() * 1e6
        pools = []
        for gname, t in zip(Y8, y8t):
            c = float(cpm_all[t])
            pool = auto_tok[(cpm_all[auto_tok] >= (1 - CPM_TOL) * c) & (cpm_all[auto_tok] <= (1 + CPM_TOL) * c)] if c > 0 else np.array([], int)
            pools.append(np.sort(pool))
            pool_rows.append({"line": LINES[cid], "y_gene": gname, "y_cpm_all_cells": c, "n_candidates": int(len(pool))})
        for k in range(1, N_SETS + 1):
            rng = np.random.default_rng(SEED + k)
            chosen = []
            for gname, t, pool in zip(Y8, y8t, pools):
                free = np.setdiff1d(pool, chosen)
                if len(free):
                    ch = int(rng.choice(free))
                    chosen.append(ch)
                    set_rows.append({"line": LINES[cid], "set": k, "for_y_gene": gname, "y_cpm_all_cells": float(cpm_all[t]),
                                     "token_id": ch, "gene_symbol": info["symbol"][ch], "ensembl_id": info["ensembl"][ch],
                                     "chrom": info["chrom"][ch], "cpm_all_cells": float(cpm_all[ch])})
                else:
                    set_rows.append({"line": LINES[cid], "set": k, "for_y_gene": gname, "y_cpm_all_cells": float(cpm_all[t]),
                                     "token_id": -1, "gene_symbol": "", "ensembl_id": "", "chrom": "", "cpm_all_cells": np.nan})
            sets[cid].append(np.array(chosen, dtype=np.int64))
    pd.DataFrame(set_rows).to_csv(a.out / "w3_control_sets.tsv", sep="\t", index=False, float_format="%.6g")
    pd.DataFrame(pool_rows).to_csv(a.out / "w3_candidate_pools.tsv", sep="\t", index=False, float_format="%.6g")
    log("control sets chosen; sizes:", {LINES[c]: [len(s) for s in sets[c]] for c in LINE_IDS})

    # ---- pass B: per-cell counts of the chosen control genes
    union = {cid: np.unique(np.concatenate(sets[cid])) for cid in LINE_IDS}
    ucol = {cid: {int(t): j for j, t in enumerate(union[cid])} for cid in LINE_IDS}
    ctrlB = {cid: np.zeros((n[cid], len(union[cid])), np.float64) for cid in LINE_IDS}

    def cbB(cid, pnum, M, depth, keys, smp, drug):
        ix = kidx[cid].get_indexer(keys)
        ctrlB[cid][ix] = M[:, union[cid]].toarray()

    scan(a.six_lines, cbB, log, "pass B")

    # ---- groupings and matching
    groupings = [("Y", "Y", SEED, MIN_DEPTH, MIN_MATCHED, None)]
    groupings += [(f"Y_seed{s + 1}", "Y", b, MIN_DEPTH, MIN_MATCHED, None) for s, b in enumerate(EXTRA_SEED_BASES)]
    groupings += [("Y_w7", "Y", SEED, W7_DEPTH, W7_MIN_MATCHED, None)]
    groupings += [(f"ctrl{k:02d}", "ctrl", SEED, MIN_DEPTH, MIN_MATCHED, k) for k in range(1, N_SETS + 1)]
    gnames = [g[0] for g in groupings]
    G = len(groupings)
    labels = {cid: np.zeros((n[cid], G), np.int8) for cid in LINE_IDS}
    plate_rows = []
    kept = {cid: {} for cid in LINE_IDS}
    markers = {cid: {} for cid in LINE_IDS}
    for cid in LINE_IDS:
        c = cells[cid]
        depth = c.total_umi.to_numpy().astype(np.float64)
        pn = c.pnum.to_numpy()
        for gi_, (name, kind, base, mind, minm, k) in enumerate(groupings):
            if kind == "Y":
                is_zero = c.y8.to_numpy() == 0
                markers[cid][name] = y8t
            else:
                cols = [ucol[cid][int(t)] for t in sets[cid][k - 1]]
                is_zero = ctrlB[cid][:, cols].sum(1) == 0
                markers[cid][name] = sets[cid][k - 1]
            lab, rows = match_cells(pn, depth, is_zero, mind, base, minm)
            labels[cid][:, gi_] = lab
            kept[cid][name] = [r["plate"] for r in rows if r["kept"]]
            for r in rows:
                plate_rows.append({"line": LINES[cid], "grouping": name, "min_depth": mind, "min_matched_per_group": minm,
                                   "seed_base": base, **r})
    roster_plates = pd.DataFrame(plate_rows)
    roster_plates.to_csv(a.out / "roster_plates.tsv", sep="\t", index=False)
    log("matching done")
    for cid in LINE_IDS:
        rp = roster_plates[(roster_plates.line == LINES[cid]) & (roster_plates.grouping == "Y")]
        log(LINES[cid], "Y grouping: plates kept", int(rp.kept.sum()), "matched per group (kept plates)",
            int(rp[rp.kept].matched_per_group.sum()))

    # cell roster (Y-based main grouping and W7)
    rc = []
    for cid in LINE_IDS:
        c = cells[cid]
        lm = labels[cid][:, gnames.index("Y")]
        l7 = labels[cid][:, gnames.index("Y_w7")]
        sel = (lm > 0) | (l7 > 0)
        dd = c.total_umi.to_numpy().astype(float)
        rc.append(pd.DataFrame({"line": LINES[cid], "cell_line_id": cid, "plate": c.plate.to_numpy()[sel], "sample": c["sample"].to_numpy()[sel],
                                "BARCODE_SUB_LIB_ID": c.BARCODE_SUB_LIB_ID.to_numpy()[sel], "total_umi": c.total_umi.to_numpy()[sel],
                                "y8": c.y8.to_numpy()[sel], "phase": c.phase.to_numpy()[sel],
                                "log2_depth_bin": np.floor(np.log2(dd[sel]) / BIN_WIDTH).astype(int),
                                "group_main": np.array(["", "Y-zero", "Y-positive"])[lm[sel]],
                                "group_w7": np.array(["", "Y-zero", "Y-positive"])[l7[sel]]}))
    pd.concat(rc, ignore_index=True).to_csv(a.out / "roster_cells.tsv.gz", sep="\t", index=False, compression="gzip")

    # ---- pass C: pseudobulk per line, plate, grouping and group
    ncol = 2 * G
    acc = {cid: np.zeros((len(PLATES), ncol, N_TOK)) for cid in LINE_IDS}
    dep = {cid: np.zeros((len(PLATES), ncol)) for cid in LINE_IDS}

    def cbC(cid, pnum, M, depth, keys, smp, drug):
        ix = kidx[cid].get_indexer(keys)
        lab = labels[cid][ix]
        r, gcol = np.nonzero(lab)
        if len(r) == 0:
            return
        col = 2 * gcol + (lab[r, gcol].astype(np.int64) - 1)
        L = sparse.csr_matrix((np.ones(len(r)), (r, col)), shape=(len(ix), ncol))
        acc[cid][pnum - 1] += (L.T @ M).toarray()
        dep[cid][pnum - 1] += L.T @ depth

    scan(a.six_lines, cbC, log, "pass C")
    # pseudobulk checks
    for cid in LINE_IDS:
        tu = cells[cid].total_umi.to_numpy().astype(float)
        pn = cells[cid].pnum.to_numpy()
        for gi_ in range(G):
            lab = labels[cid][:, gi_]
            for grp in (1, 2):
                ref = np.bincount(pn[lab == grp] - 1, weights=tu[lab == grp], minlength=len(PLATES))
                assert np.array_equal(ref, dep[cid][:, 2 * gi_ + grp - 1]), (cid, gi_, grp)
        assert np.allclose(acc[cid].sum(axis=2), dep[cid], rtol=0, atol=0)
    S["checks"]["pseudobulk"] = "summed depth of every line x plate x grouping x group equals the sum of total_umi over its cells; summed counts equal summed depth"
    log("pseudobulk checks passed")

    # ---- analyses
    R = {cid: {} for cid in LINE_IDS}
    for cid in LINE_IDS:
        for gi_, g in enumerate(groupings):
            name, minm = g[0], g[4]
            kp = kept[cid][name]
            if name == "Y_w7" and len(kp) < W7_MIN_PLATES:
                R[cid][name] = None
                continue
            assert len(kp) >= 2, f"{LINES[cid]} {name}: fewer than 2 plates kept, the t test over plates is undefined"
            r = analyse(acc[cid], dep[cid], gi_, kp, markers[cid][name], info)
            r["kept_plates"] = kp
            r["matched_per_group"] = int(roster_plates[(roster_plates.line == LINES[cid]) & (roster_plates.grouping == name)
                                                       & roster_plates.kept].matched_per_group.sum())
            r["w1"] = boot_mean(r, w1_mask(r, info, y8t))
            r["w2"] = w2_counts(r, info)
            r["w2set"] = w2_set(r, info)
            R[cid][name] = r
        log(LINES[cid], "analyses done; Y W1", R[cid]["Y"]["w1"], "Y W2", R[cid]["Y"]["w2"])

    # ---- per-line gene tables, markers, W1 gene table
    w1_rows, mk_rows = [], []
    w2sets_all = {cid: R[cid]["Y"]["w2set"] for cid in LINE_IDS}
    for cid in LINE_IDS:
        r = R[cid]["Y"]
        t = r["toks"]
        df = pd.DataFrame({"gene_symbol": info["symbol"][t], "ensembl_id": info["ensembl"][t], "token_id": t, "chrom": info["chrom"][t],
                           "chrom_class": info["cls"][t], "arm": info["arm"][t], "line_cpm_matched": r["cpm_line"], "effect": r["eff"],
                           "p": r["p"], "q": r["q"], "plates": r["n_plates"]})
        df.sort_values(["p", "token_id"]).to_csv(a.out / f"genes_tested_{LINES[cid]}.tsv", sep="\t", index=False, float_format="%.6g")
        m = w1_mask(r, info, y8t)
        for j in np.flatnonzero(m):
            w1_rows.append({"line": LINES[cid], "gene_symbol": info["symbol"][t[j]], "ensembl_id": info["ensembl"][t[j]], "token_id": int(t[j]),
                            "arm": info["arm"][t[j]], "line_cpm_matched": float(r["cpm_line"][j]), "effect": float(r["eff"][j]),
                            "p": float(r["p"][j]), "q": float(r["q"][j]), "plates": r["n_plates"]})
        mk = r["markers"]
        for j, tt in enumerate(mk["toks"]):
            mk_rows.append({"line": LINES[cid], "gene_symbol": info["symbol"][tt], "line_cpm_matched": float(mk["cpm_line"][j]),
                            "cpm_yzero_pooled": float(mk["cpm_zero_pooled"][j]), "cpm_ypositive_pooled": float(mk["cpm_pos_pooled"][j]),
                            "effect": float(mk["eff"][j]), "p_ttest": float(mk["p"][j]), "plates": r["n_plates"]})
    pd.DataFrame(w1_rows).to_csv(a.out / "w1_y_genes.tsv", sep="\t", index=False, float_format="%.6g")
    pd.DataFrame(mk_rows).to_csv(a.out / "markers_y8.tsv", sep="\t", index=False, float_format="%.6g")

    # ---- W1 means and W3 (control groupings)
    w1m, w3 = [], []
    for cid in LINE_IDS:
        y = R[cid]["Y"]
        cm_ = np.array([R[cid][f"ctrl{k:02d}"]["w1"]["mean"] for k in range(1, N_SETS + 1)])
        cw2 = np.array([R[cid][f"ctrl{k:02d}"]["w2"]["n_q05"] for k in range(1, N_SETS + 1)])
        fin = cm_[np.isfinite(cm_)]
        w1m.append({"line": LINES[cid], "plates": y["n_plates"], "matched_per_group": y["matched_per_group"], **y["w1"],
                    "control_min": float(fin.min()) if len(fin) else np.nan, "control_median": float(np.median(fin)) if len(fin) else np.nan,
                    "control_max": float(fin.max()) if len(fin) else np.nan, "n_controls_finite": int(len(fin)),
                    "n_controls_below_Y": int((fin < y["w1"]["mean"]).sum()), "n_controls_above_Y": int((fin > y["w1"]["mean"]).sum())})
        for name in ["Y"] + [f"ctrl{k:02d}" for k in range(1, N_SETS + 1)]:
            r = R[cid][name]
            w3.append({"line": LINES[cid], "grouping": name, "plates": r["n_plates"], "matched_per_group": r["matched_per_group"],
                       "w1_n_genes": r["w1"]["n_genes"], "w1_mean": r["w1"]["mean"], "w1_ci_lo": r["w1"]["ci_lo"], "w1_ci_hi": r["w1"]["ci_hi"],
                       **{f"w2_{k}": v for k, v in r["w2"].items()}})
    w1m = pd.DataFrame(w1m)
    w1m.to_csv(a.out / "w1_means.tsv", sep="\t", index=False, float_format="%.6g")
    w3 = pd.DataFrame(w3)
    w3.to_csv(a.out / "w3_control_groupings.tsv", sep="\t", index=False, float_format="%.6g")

    # ---- W2 table and gene list with control flags
    w2 = []
    w2g = []
    for cid in LINE_IDS:
        r = R[cid]["Y"]
        ctrl_sets = [R[cid][f"ctrl{k:02d}"]["w2set"] for k in range(1, N_SETS + 1)]
        all_ctrl_sets = [R[c2][f"ctrl{k:02d}"]["w2set"] for c2 in LINE_IDS for k in range(1, N_SETS + 1)]
        others = [c2 for c2 in LINE_IDS if c2 != cid]
        sig = w2sets_all[cid]
        in_other = {c2: sig & w2sets_all[c2] for c2 in others}
        in_own_ctrl = {t for t in sig if any(t in s for s in ctrl_sets)}
        in_any_ctrl = {t for t in sig if any(t in s for s in all_ctrl_sets)}
        also = set().union(*in_other.values()) | in_any_ctrl
        cw2 = np.array([R[cid][f"ctrl{k:02d}"]["w2"]["n_q05"] for k in range(1, N_SETS + 1)])
        w2.append({"line": LINES[cid], "plates": r["n_plates"], "matched_per_group": r["matched_per_group"], **r["w2"],
                   "control_n_q05_min": int(cw2.min()), "control_n_q05_median": float(np.median(cw2)), "control_n_q05_max": int(cw2.max()),
                   **{f"n_q05_also_in_{LINES[c2]}_W2": len(in_other[c2]) for c2 in others},
                   "n_q05_also_in_own_control_groupings": len(in_own_ctrl), "n_q05_also_in_any_of_60_control_groupings": len(in_any_ctrl),
                   "n_q05_also_in_control_lines_or_groupings": len(also), "n_q05_in_none_of_them": len(sig - also)})
        pos = {int(t): j for j, t in enumerate(r["toks"])}
        for t in sorted(sig, key=lambda x: r["q"][pos[x]]):
            j = pos[t]
            row = {"line": LINES[cid], "gene_symbol": info["symbol"][t], "ensembl_id": info["ensembl"][t], "token_id": int(t),
                   "chrom": info["chrom"][t], "arm": info["arm"][t], "effect": float(r["eff"][j]), "p": float(r["p"][j]), "q": float(r["q"][j])}
            for c2 in others:
                r2 = R[c2]["Y"]
                pos2 = np.flatnonzero(r2["toks"] == t)
                row[f"in_{LINES[c2]}_W2"] = bool(t in w2sets_all[c2])
                row[f"effect_in_{LINES[c2]}"] = float(r2["eff"][pos2[0]]) if len(pos2) else np.nan
            row["n_own_control_groupings_q05"] = int(sum(t in s for s in ctrl_sets))
            row["n_all_60_control_groupings_q05"] = int(sum(t in s for s in all_ctrl_sets))
            w2g.append(row)
    w2 = pd.DataFrame(w2)
    w2.to_csv(a.out / "w2_counts.tsv", sep="\t", index=False, float_format="%.6g")
    pd.DataFrame(w2g).to_csv(a.out / "w2_genes.tsv", sep="\t", index=False, float_format="%.6g")

    # ---- W4 arms
    w4, w4f = [], []
    for cid in LINE_IDS:
        y = R[cid]["Y"]
        arms_y = pd.Series(info["arm"][y["toks"]])
        cnt = arms_y[arms_y != ""].value_counts()
        arms = sorted(cnt[cnt >= ARM_MIN_GENES].index, key=lambda s: (int(s[:-1]) if s[:-1].isdigit() else 100 + "XY".index(s[:-1]), s[-1]))
        for arm in arms:
            vals = {}
            for name in ["Y"] + [f"ctrl{k:02d}" for k in range(1, N_SETS + 1)]:
                r = R[cid][name]
                bm = boot_mean(r, info["arm"][r["toks"]] == arm)
                vals[name] = bm
                w4.append({"line": LINES[cid], "arm": arm, "grouping": name, **bm})
            cmeans = np.array([vals[f"ctrl{k:02d}"]["mean"] for k in range(1, N_SETS + 1)])
            ym = vals["Y"]
            outside = bool(ym["mean"] < cmeans.min() or ym["mean"] > cmeans.max())
            excl0 = bool(ym["ci_lo"] > 0 or ym["ci_hi"] < 0)
            w4f.append({"line": LINES[cid], "arm": arm, "n_genes_Y": ym["n_genes"], "mean_Y": ym["mean"], "ci_lo_Y": ym["ci_lo"], "ci_hi_Y": ym["ci_hi"],
                        "control_min": float(cmeans.min()), "control_median": float(np.median(cmeans)), "control_max": float(cmeans.max()),
                        "outside_control_range": outside, "ci_excludes_zero": excl0, "flagged": outside and excl0,
                        "direction": ("lower" if ym["mean"] < 0 else "higher") if (outside and excl0) else ""})
    pd.DataFrame(w4).to_csv(a.out / "w4_arms.tsv", sep="\t", index=False, float_format="%.6g")
    w4f = pd.DataFrame(w4f)
    w4f.to_csv(a.out / "w4_arm_flags.tsv", sep="\t", index=False, float_format="%.6g")

    # ---- W5 phase
    w5 = []
    for cid in LINE_IDS:
        c = cells[cid]
        lab = labels[cid][:, gnames.index("Y")]
        for grp, gl in ((1, "Y-zero"), (2, "Y-positive")):
            ph = c.phase[lab == grp].value_counts()
            tot_ = int((lab == grp).sum())
            w5.append({"line": LINES[cid], "group": gl, "cells": tot_, **{f"n_{p}": int(ph.get(p, 0)) for p in ["G1", "S", "G2M"]},
                       **{f"share_{p}": float(ph.get(p, 0) / tot_) for p in ["G1", "S", "G2M"]}})
    w5 = pd.DataFrame(w5)
    w5.to_csv(a.out / "w5_phase.tsv", sep="\t", index=False, float_format="%.6g")

    # ---- W6 overlap between lines
    w6 = []
    pairs = [("CVCL_0023", "CVCL_0399"), ("CVCL_0023", "CVCL_0459"), ("CVCL_0399", "CVCL_0459")]
    for c1, c2 in pairs:
        r1, r2 = R[c1]["Y"], R[c2]["Y"]
        s1, s2 = w2sets_all[c1], w2sets_all[c2]
        ov = s1 & s2
        e1 = dict(zip(r1["toks"].tolist(), r1["eff"]))
        e2 = dict(zip(r2["toks"].tolist(), r2["eff"]))
        both = sorted(set(e1) & set(e2))
        rho, rp = stats.spearmanr([e1[t] for t in both], [e2[t] for t in both])
        same = sum(np.sign(e1[t]) == np.sign(e2[t]) for t in ov)
        w6.append({"pair": f"{LINES[c1]} vs {LINES[c2]}", "added_beyond_plan": c1 != "CVCL_0023", "n_W2_first": len(s1), "n_W2_second": len(s2),
                   "n_overlap": len(ov), "n_overlap_same_sign": int(same), "n_tested_both": len(both), "spearman_rho": float(rho), "spearman_p": float(rp)})
    three = w2sets_all["CVCL_0023"] & w2sets_all["CVCL_0399"] & w2sets_all["CVCL_0459"]
    w6.append({"pair": "all three lines", "added_beyond_plan": True, "n_W2_first": np.nan, "n_W2_second": np.nan, "n_overlap": len(three),
               "n_overlap_same_sign": int(sum(len({np.sign(dict(zip(R[c]["Y"]["toks"].tolist(), R[c]["Y"]["eff"]))[t]) for c in LINE_IDS}) == 1 for t in three)),
               "n_tested_both": np.nan, "spearman_rho": np.nan, "spearman_p": np.nan})
    w6 = pd.DataFrame(w6)
    w6.to_csv(a.out / "w6_overlap.tsv", sep="\t", index=False, float_format="%.6g")
    pd.DataFrame([{"gene_symbol": info["symbol"][t], "ensembl_id": info["ensembl"][t], "token_id": int(t),
                   **{f"effect_{LINES[c]}": float(R[c]["Y"]["eff"][np.flatnonzero(R[c]["Y"]["toks"] == t)[0]]) for c in LINE_IDS}}
                  for t in sorted(three)]).to_csv(a.out / "w6_genes_in_all_three.tsv", sep="\t", index=False, float_format="%.6g")

    # ---- W7 sensitivity
    w7, w7g = [], []
    for cid in LINE_IDS:
        rp = roster_plates[(roster_plates.line == LINES[cid]) & (roster_plates.grouping == "Y_w7")]
        r = R[cid]["Y_w7"]
        base = {"line": LINES[cid], "min_depth": W7_DEPTH, "min_matched_per_plate": W7_MIN_MATCHED, "plates_kept": int(rp.kept.sum()),
                "matched_per_group": int(rp[rp.kept].matched_per_group.sum()), "run": r is not None}
        if r is None:
            w7.append({**base, "reason_not_run": f"fewer than {W7_MIN_PLATES} plates keep {W7_MIN_MATCHED} matched cells per group"})
            continue
        w7.append({**base, "reason_not_run": "", **{f"w1_{k}": v for k, v in r["w1"].items()}, **{f"w2_{k}": v for k, v in r["w2"].items()}})
        t = r["toks"]
        for j in np.flatnonzero(w1_mask(r, info, y8t)):
            w7g.append({"line": LINES[cid], "gene_symbol": info["symbol"][t[j]], "ensembl_id": info["ensembl"][t[j]], "effect": float(r["eff"][j]),
                        "p": float(r["p"][j]), "q": float(r["q"][j]), "line_cpm_matched": float(r["cpm_line"][j]), "plates": r["n_plates"]})
    w7 = pd.DataFrame(w7)
    w7.to_csv(a.out / "w7_sensitivity.tsv", sep="\t", index=False, float_format="%.6g")
    pd.DataFrame(w7g).to_csv(a.out / "w7_y_genes.tsv", sep="\t", index=False, float_format="%.6g")

    # ---- further seeds
    sd = []
    for cid in LINE_IDS:
        for name, base in [("Y", SEED)] + [(f"Y_seed{s + 1}", b) for s, b in enumerate(EXTRA_SEED_BASES)]:
            r = R[cid][name]
            sd.append({"line": LINES[cid], "grouping": name, "seed_base": base, "plates": r["n_plates"], "matched_per_group": r["matched_per_group"],
                       **{f"w1_{k}": v for k, v in r["w1"].items()}, **{f"w2_{k}": v for k, v in r["w2"].items()}})
    sd = pd.DataFrame(sd)
    sd.to_csv(a.out / "seeds_w1_w2.tsv", sep="\t", index=False, float_format="%.6g")

    # ---- reading rule
    A = w1m.set_index("line")
    a549 = A.loc["A549"]
    c1 = bool(a549["mean"] < 0 and a549["ci_hi"] < 0)
    c2 = bool(all(a549["mean"] < A.loc[l, "mean"] for l in CONTROL_LINES))
    c3 = bool(a549["mean"] < a549["control_min"] or a549["mean"] > a549["control_max"])
    rule = {"statement": "A549's Y-zero cells include a population with lower Y expression across the chromosome",
            "a549_w1_mean": a549["mean"], "a549_w1_ci": [a549["ci_lo"], a549["ci_hi"]],
            "cond1_negative_and_interval_excludes_zero": c1,
            "control_line_w1_means": {l: A.loc[l, "mean"] for l in CONTROL_LINES}, "cond2_below_both_control_lines": c2,
            "a549_control_groupings_w1_range": [a549["control_min"], a549["control_max"]], "cond3_outside_range_of_20_control_groupings": c3,
            "met": c1 and c2 and c3}
    log("reading rule:", rule)

    # ---- summary JSON
    for cid in LINE_IDS:
        L_ = LINES[cid]
        c = cells[cid]
        y = R[cid]["Y"]
        rp = roster_plates[(roster_plates.line == L_) & (roster_plates.grouping == "Y")]
        ctrl_w1 = [R[cid][f"ctrl{k:02d}"]["w1"]["mean"] for k in range(1, N_SETS + 1)]
        ctrl_w2 = [R[cid][f"ctrl{k:02d}"]["w2"]["n_q05"] for k in range(1, N_SETS + 1)]
        sdl = sd[sd.line == L_]
        S["lines"][L_] = {
            "cell_line_id": cid, "vehicle_cells": int(len(c)), "cells_ge_2000": int((c.total_umi >= MIN_DEPTH).sum()),
            "y_zero_ge_2000": int(((c.total_umi >= MIN_DEPTH) & (c.y8 == 0)).sum()),
            "y_positive_ge_2000": int(((c.total_umi >= MIN_DEPTH) & (c.y8 > 0)).sum()),
            "plates_kept": y["kept_plates"], "n_plates_kept": y["n_plates"], "plates_dropped": [p for p in PLATES if p not in y["kept_plates"]],
            "matched_per_group": y["matched_per_group"], "matched_cells_total": 2 * y["matched_per_group"],
            "matched_per_group_all_plates_before_drop": int(rp.matched_per_group.sum()),
            "n_tested": int(len(y["toks"])), "n_nan_p_set_to_1": y["n_nan_p"],
            "W1": dict(y["w1"]),
            "W1_controls": {"means": ctrl_w1, "min": float(np.nanmin(ctrl_w1)), "median": float(np.nanmedian(ctrl_w1)), "max": float(np.nanmax(ctrl_w1)),
                            "n_below_Y": int(np.sum(np.array(ctrl_w1) < y["w1"]["mean"])), "n_above_Y": int(np.sum(np.array(ctrl_w1) > y["w1"]["mean"]))},
            "W2": y["w2"], "W2_controls": {"n_q05": ctrl_w2, "min": int(min(ctrl_w2)), "median": float(np.median(ctrl_w2)), "max": int(max(ctrl_w2))},
            "W2_overlap_with_controls": w2[w2.line == L_].drop(columns=["line"]).to_dict("records")[0],
            "W4_arms_reported": int((w4f.line == L_).sum()), "W4_flagged": w4f[(w4f.line == L_) & w4f.flagged][["arm", "mean_Y", "ci_lo_Y", "ci_hi_Y",
                                                                                                           "control_min", "control_max"]].to_dict("records"),
            "W5": w5[w5.line == L_].drop(columns=["line"]).to_dict("records"),
            "W7": w7[w7.line == L_].drop(columns=["line"]).to_dict("records")[0],
            "seeds": {"w1_mean": sdl.w1_mean.tolist(), "w1_ci_lo": sdl.w1_ci_lo.tolist(), "w1_ci_hi": sdl.w1_ci_hi.tolist(),
                      "w2_n_q05": sdl.w2_n_q05.tolist(), "w2_n_q05_abs_gt1": sdl.w2_n_q05_abs_gt1.tolist(),
                      "w2_n_q05_abs_gt05": sdl.w2_n_q05_abs_gt05.tolist(),
                      "w1_mean_range": [float(sdl.w1_mean.min()), float(sdl.w1_mean.max())],
                      "w2_n_q05_range": [int(sdl.w2_n_q05.min()), int(sdl.w2_n_q05.max())]},
            "markers_y8": [r_ for r_ in mk_rows if r_["line"] == L_],
            "W1_genes": [r_ for r_ in w1_rows if r_["line"] == L_],
        }
    S["W6"] = w6.to_dict("records")
    S["reading_rule"] = rule
    S["software"] = {"python": sys.version.split()[0], "numpy": np.__version__, "pandas": pd.__version__, "scipy": scipy.__version__,
                     "statsmodels": statsmodels.__version__, "pyarrow": pa.__version__}
    (a.out / "e3_summary.json").write_text(json.dumps(jf(S), indent=1) + "\n")
    pd.set_option("display.width", 250)
    pd.set_option("display.max_columns", 40)
    log("\n" + w1m.to_string(index=False))
    log("\n" + w2.to_string(index=False))
    log("\n" + w4f.to_string(index=False))
    log("\n" + w5.to_string(index=False))
    log("\n" + w6.to_string(index=False))
    log("\n" + w7.to_string(index=False))
    log("\n" + sd.to_string(index=False))
    log("done")


if __name__ == "__main__":
    main()
