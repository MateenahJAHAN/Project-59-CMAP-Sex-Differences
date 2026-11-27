"""Independent second implementation of E2 (Y contrast only), written from
plan/PLAN_E2_genes_by_Y_expression.md without sight of the first implementation.

Computes: line rosters (discovery, replication A), genes tested in discovery,
G1 (discovery q<0.05 count and replicated count), G3, G4, G5 and ten reference
autosomal genes. OLS is done with own numpy linear algebra (QR), cross-checked
against statsmodels for the reference genes.

Run:  python -I recompute_e2.py --labels C_cellline_sex_labels.tsv --ccle CCLE_RNAseq_genes_rpkm_20180929.gct.gz \
          --tahoe-states partA_local_states.tsv --gtf Homo_sapiens.GRCh38.110.gtf.gz \
          [--cmp rnaseq_latest.csv.gz] --out DIR
Replication A runs only when --cmp is given. Outputs go to --out.
"""
import gzip
import hashlib
import io
import json
import os
import re
import sys
import time
import argparse

import numpy as np
import pandas as pd
from scipy import stats

_ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
for _name in ("labels", "ccle", "tahoe-states", "gtf", "out"):
    _ap.add_argument("--" + _name, required=True)
_ap.add_argument("--cmp", default=None)
_args = _ap.parse_args()
OUT = _args.out
os.makedirs(OUT, exist_ok=True)
LABELS, CCLE, CMP, TAHOE, GTF = _args.labels, _args.ccle, _args.cmp, _args.tahoe_states, _args.gtf
PLAN = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))),
                    "plans", "PLAN_E2_genes_by_Y_expression.md")

MARKERS = ["RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY", "ZFY", "USP9Y", "NLGN4Y"]
GAMETOLOGS = ["RPS4X", "DDX3X", "KDM5C", "KDM6A", "EIF1AX", "ZFX", "USP9X", "NLGN4X"]
REFGENES = ["ACTB", "GAPDH", "TP53", "MYC", "CDKN1A", "EGFR", "KRAS", "VIM", "EPCAM", "MKI67"]
AUTO_X = set([str(i) for i in range(1, 23)] + ["X"])

t0 = time.time()


def log(*a):
    print(f"[{time.time() - t0:7.1f}s]", *a, flush=True)


def sha256(path, block=1 << 22):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            b = f.read(block)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def strip_version(x):
    return x.split(".")[0]


# ---------------------------------------------------------------- inputs
log("hashing inputs")
hashes = {}
for p in [PLAN, LABELS, CCLE, TAHOE, GTF]:
    hashes[os.path.basename(p)] = {"sha256": sha256(p), "bytes": os.path.getsize(p)}

L = pd.read_csv(LABELS, sep="\t")
tahoe = pd.read_csv(TAHOE, sep="\t")
tahoe_rrid = set(tahoe["cellosaurus_id"].astype(str))
tahoe_unmatched = sorted(tahoe_rrid - set(L["RRID"].astype(str)))
L["is_tahoe"] = L["RRID"].astype(str).isin(tahoe_rrid)

# ---------------------------------------------------------------- GTF: gene -> chromosome
log("reading GTF gene records")
gtf_rows = []
rx_id = re.compile(r'gene_id "([^"]+)"')
rx_name = re.compile(r'gene_name "([^"]+)"')
with gzip.open(GTF, "rt") as f:
    for line in f:
        if line.startswith("#"):
            continue
        parts = line.split("\t", 8)
        if parts[2] != "gene":
            continue
        gid = rx_id.search(parts[8]).group(1)
        m = rx_name.search(parts[8])
        gtf_rows.append((gid, m.group(1) if m else None, parts[0], int(parts[3]), int(parts[4])))
gtf = pd.DataFrame(gtf_rows, columns=["gene_id", "gene_name", "chrom", "start", "end"])
assert not gtf.gene_id.duplicated().any()
id2chr = dict(zip(gtf.gene_id, gtf.chrom))
# descriptive only (not in the plan): GRCh38 pseudoautosomal regions on chrX
gtf["in_PAR"] = (gtf.chrom == "X") & (((gtf.start <= 2781479) & (gtf.end >= 10001)) |
                                      ((gtf.start <= 156030895) & (gtf.end >= 155701383)))
id2par = dict(zip(gtf.gene_id, gtf.in_PAR))
# symbol -> chromosome only when the symbol maps to a single chromosome
sym_chr = gtf.dropna(subset=["gene_name"]).groupby("gene_name")["chrom"].agg(lambda s: sorted(set(s)))
sym2chr = {k: v[0] for k, v in sym_chr.items() if len(v) == 1}
sym_ambiguous = {k for k, v in sym_chr.items() if len(v) > 1}


def annotate_chrom(ids_nover, symbols):
    """Chromosome by Ensembl id without version, then by symbol (unique chromosome only)."""
    chrom, how = [], []
    for i, s in zip(ids_nover, symbols):
        if isinstance(i, str) and i in id2chr:
            chrom.append(id2chr[i]); how.append("id")
        elif isinstance(s, str) and s in sym2chr:
            chrom.append(sym2chr[s]); how.append("symbol")
        else:
            chrom.append(None)
            how.append("symbol_ambiguous" if isinstance(s, str) and s in sym_ambiguous else "none")
    return chrom, how


# ---------------------------------------------------------------- rosters
def tissue_filter(df, group_col):
    """Keep tissues with >=2 lines in each group."""
    tab = pd.crosstab(df["tissue"], df[group_col])
    for c in [0, 1]:
        if c not in tab.columns:
            tab[c] = 0
    tab = tab[[0, 1]]
    kept = sorted(tab.index[(tab[0] >= 2) & (tab[1] >= 2)])
    per_tissue = {t: {"Y_expressing": int(tab.loc[t, 0]), "Y_low": int(tab.loc[t, 1]), "kept": t in kept}
                  for t in sorted(tab.index)}
    return df[df["tissue"].isin(kept)].copy(), kept, per_tissue


def roster_summary(pre, post, kept, per_tissue, state_col):
    return {
        "n_before_tissue_rule": int(len(pre)),
        "n_before_by_state": {k: int(v) for k, v in pre[state_col].value_counts().items()},
        "n_after_tissue_rule": int(len(post)),
        "n_after_by_state": {k: int(v) for k, v in post[state_col].value_counts().items()},
        "n_tissues_before": int(pre["tissue"].nunique()),
        "tissues_kept": kept,
        "n_tissues_kept": len(kept),
        "tissues_dropped": sorted(set(pre["tissue"]) - set(kept)),
        "lines_dropped_by_tissue_rule": int(len(pre) - len(post)),
        "per_tissue": per_tissue,
    }


base_with_tahoe = L[(L["annotated_sex"] == "Male") & (~L["sex_specific_lineage"].astype(bool))]
n_tahoe_excl = {
    "discovery": int((base_with_tahoe["is_tahoe"] & base_with_tahoe["ccle_state"].isin(["XY", "Y-lost"])).sum()),
    "replicationA": int((base_with_tahoe["is_tahoe"] & base_with_tahoe["cmp_state"].isin(["XY", "Y-lost"])
                         & (base_with_tahoe["ccle_state"] == "not_measured")).sum())}
base = base_with_tahoe[~base_with_tahoe["is_tahoe"]]
disc_pre = base[base["ccle_state"].isin(["XY", "Y-lost"])].copy()
disc_pre["ylow"] = (disc_pre["ccle_state"] == "Y-lost").astype(int)
disc, disc_kept, disc_pt = tissue_filter(disc_pre, "ylow")
repA_pre = base[base["cmp_state"].isin(["XY", "Y-lost"]) & (base["ccle_state"] == "not_measured")].copy()
repA_pre["ylow"] = (repA_pre["cmp_state"] == "Y-lost").astype(int)
repA, repA_kept, repA_pt = tissue_filter(repA_pre, "ylow")
assert not set(disc.model_id) & set(repA.model_id)
log(f"discovery {len(disc_pre)} -> {len(disc)} lines; replication A {len(repA_pre)} -> {len(repA)} lines")

res = {
    "plan_sha256": hashes[os.path.basename(PLAN)]["sha256"],
    "implementation": "independent_check_e2/recompute_e2.py; OLS by own numpy QR (cross-checked with statsmodels OLS)",
    "tahoe_rrids_in_states_file": len(tahoe_rrid),
    "tahoe_rrids_not_in_label_table": tahoe_unmatched,
    "tahoe_lines_in_label_table": int(L["is_tahoe"].sum()),
    "tahoe_lines_removed_from_set_before_tissue_rule": n_tahoe_excl,
    "roster": {
        "discovery_CCLE": roster_summary(disc_pre, disc, disc_kept, disc_pt, "ccle_state"),
        "replicationA_CMP": roster_summary(repA_pre, repA, repA_kept, repA_pt, "cmp_state"),
    },
}
disc[["model_id", "model_name", "CCLE_ID", "RRID", "tissue", "ccle_state", "cmp_state", "ylow"]].to_csv(
    os.path.join(OUT, "roster_discovery.tsv"), sep="\t", index=False)
repA[["model_id", "model_name", "CCLE_ID", "RRID", "tissue", "ccle_state", "cmp_state", "ylow"]].to_csv(
    os.path.join(OUT, "roster_replicationA.tsv"), sep="\t", index=False)


# ---------------------------------------------------------------- OLS machinery
def design(df):
    tissues = sorted(df["tissue"].unique())
    cols = [np.ones(len(df)), df["ylow"].to_numpy(float)]
    for t in tissues[1:]:  # first tissue alphabetically is the reference
        cols.append((df["tissue"] == t).to_numpy(float))
    return np.column_stack(cols)


def ols_many(X, Y):
    """Y: n x G. Returns effect, se, t, p for column 1 of X (the Y-low indicator)."""
    n, k = X.shape
    Q, R = np.linalg.qr(X)
    assert np.linalg.matrix_rank(X) == k
    B = np.linalg.solve(R, Q.T @ Y)
    resid = Y - X @ B
    df_res = n - k
    s2 = (resid ** 2).sum(0) / df_res
    XtX_inv = np.linalg.inv(X.T @ X)
    se = np.sqrt(s2 * XtX_inv[1, 1])
    t = B[1] / se
    p = 2 * stats.t.sf(np.abs(t), df_res)
    return B[1], se, t, p, df_res


def bh(p):
    p = np.asarray(p, float)
    m = len(p)
    order = np.argsort(p)
    ranked = p[order] * m / np.arange(1, m + 1)
    q = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(m)
    out[order] = np.minimum(q, 1.0)
    return out


def run_dataset(expr_raw, genes, lines_df, value_name):
    """expr_raw: genes x lines (raw scale, columns ordered as lines_df). genes: DataFrame aligned to rows."""
    n = expr_raw.shape[1]
    npass = (expr_raw >= 1).sum(axis=1)
    passes = (npass * 5 >= n)  # at least 20% of lines, integer arithmetic
    Ylog = np.log2(expr_raw + 1.0).T  # n x G
    X = design(lines_df)
    eff, se, t, p, dfr = ols_many(X, Ylog)
    out = genes.copy()
    out["n_lines_ge1"] = npass
    out["passes_filter"] = passes
    out["effect"] = eff
    out["se"] = se
    out["t"] = t
    out["p"] = p
    out["mean_log_Yexpr"] = Ylog[lines_df["ylow"].to_numpy() == 0].mean(0)
    out["mean_log_Ylow"] = Ylog[lines_df["ylow"].to_numpy() == 1].mean(0)
    is_special = out["symbol"].isin(MARKERS + ["XIST"])
    out["family"] = out["passes_filter"] & out["chrom"].isin(AUTO_X) & ~is_special
    out["q"] = np.nan
    out.loc[out["family"], "q"] = bh(out.loc[out["family"], "p"].to_numpy())
    info = {"n_lines": int(n), "n_Y_expressing": int((lines_df.ylow == 0).sum()),
            "n_Y_low": int((lines_df.ylow == 1).sum()), "design_columns": int(X.shape[1]),
            "residual_df": int(dfr), "value": value_name}
    return out, X, Ylog, info


def gene_record(row):
    return {"symbol": row["symbol"], "ensembl_id": row["ensembl_id"], "chrom": row["chrom"],
            "passes_filter": bool(row["passes_filter"]), "n_lines_ge1": int(row["n_lines_ge1"]),
            "effect": float(row["effect"]), "se": float(row["se"]), "t": float(row["t"]),
            "p": float(row["p"]), "q": (None if pd.isna(row["q"]) else float(row["q"]))}


def pick_symbol(tab, sym):
    """Row for a symbol; if duplicated, take the one whose id maps to a GTF gene of that name, else highest mean."""
    sub = tab[tab["symbol"] == sym]
    if len(sub) == 0:
        return None, 0
    if len(sub) > 1:
        names = gtf.set_index("gene_id")["gene_name"]
        good = sub[sub["ensembl_id"].map(lambda i: names.get(i) == sym)]
        sub = good if len(good) else sub
        sub = sub.sort_values("n_lines_ge1", ascending=False)
    return sub.iloc[0], int((tab["symbol"] == sym).sum())


# ---------------------------------------------------------------- discovery: CCLE
log("reading CCLE GCT")
with gzip.open(CCLE, "rt") as f:
    ver = f.readline().strip()
    dims = f.readline().strip().split("\t")
ccle = pd.read_csv(CCLE, sep="\t", skiprows=2)
res["ccle_input"] = {"gct_version_line": ver, "declared_dims": dims, "n_genes": int(ccle.shape[0]),
                     "n_lines": int(ccle.shape[1] - 2)}
missing_cols = sorted(set(disc["CCLE_ID"]) - set(ccle.columns))
assert not missing_cols, missing_cols
genes_c = pd.DataFrame({"ensembl_id": ccle["Name"].map(strip_version).to_numpy(),
                        "ensembl_id_versioned": ccle["Name"].to_numpy(),
                        "symbol": ccle["Description"].to_numpy()})
chrom, how = annotate_chrom(genes_c["ensembl_id"], genes_c["symbol"])
genes_c["chrom"] = chrom
genes_c["chrom_match"] = how
res["ccle_input"]["chrom_match_counts"] = {k: int(v) for k, v in genes_c["chrom_match"].value_counts().items()}
expr_c = ccle[disc["CCLE_ID"].tolist()].to_numpy(float)
del ccle
log("fitting CCLE")
tab_c, Xc, Yc, info_c = run_dataset(expr_c, genes_c, disc, "log2(RPKM+1)")

fam = tab_c[tab_c["family"]]
res["discovery"] = info_c
res["discovery"].update({
    "n_genes_pass_filter_any_chrom": int(tab_c["passes_filter"].sum()),
    "n_pass_filter_by_chrom_class": {
        "autosomal": int((tab_c.passes_filter & tab_c.chrom.isin([str(i) for i in range(1, 23)])).sum()),
        "X": int((tab_c.passes_filter & (tab_c.chrom == "X")).sum()),
        "Y": int((tab_c.passes_filter & (tab_c.chrom == "Y")).sum()),
        "MT": int((tab_c.passes_filter & (tab_c.chrom == "MT")).sum()),
        "other_contig": int((tab_c.passes_filter & tab_c.chrom.notna() & ~tab_c.chrom.isin(AUTO_X | {"Y", "MT"})).sum()),
        "unassigned": int((tab_c.passes_filter & tab_c.chrom.isna()).sum()),
    },
    "markers_and_XIST_passing_filter_excluded_from_family": sorted(
        tab_c.loc[tab_c.passes_filter & tab_c.symbol.isin(MARKERS + ["XIST"]), "symbol"].tolist()),
    "n_tested_autosomal_X": int(len(fam)),
    "n_tested_autosomal": int(fam.chrom.isin([str(i) for i in range(1, 23)]).sum()),
    "n_tested_X": int((fam.chrom == "X").sum()),
    "G1_n_q_lt_0.05": int((fam.q < 0.05).sum()),
    "G1_n_q_lt_0.05_positive": int(((fam.q < 0.05) & (fam.effect > 0)).sum()),
    "G1_n_q_lt_0.05_negative": int(((fam.q < 0.05) & (fam.effect < 0)).sum()),
})

# G3
g3 = {}
for s in MARKERS + ["XIST"]:
    row, ndup = pick_symbol(tab_c, s)
    g3[s] = gene_record(row) if row is not None else None
    if row is not None and ndup > 1:
        g3[s]["n_rows_with_symbol"] = ndup
res["G3_markers_and_XIST_discovery"] = g3

# G4: chromosome-Y genes passing the filter, not markers
y = tab_c[tab_c.passes_filter & (tab_c.chrom == "Y") & ~tab_c.symbol.isin(MARKERS)].sort_values("p")
res["G4_nonmarker_Y_discovery"] = {
    "n": int(len(y)), "n_negative": int((y.effect < 0).sum()),
    "share_negative": (float((y.effect < 0).mean()) if len(y) else None),
    "genes": [gene_record(r) for _, r in y.iterrows()],
}

# G5
g5 = {}
for s in GAMETOLOGS:
    row, ndup = pick_symbol(tab_c, s)
    g5[s] = gene_record(row) if row is not None else None
effs = [g5[s]["effect"] for s in GAMETOLOGS if g5[s] is not None]
effs_pass = [g5[s]["effect"] for s in GAMETOLOGS if g5[s] is not None and g5[s]["passes_filter"]]
res["G5_X_gametologs_discovery"] = {"genes": g5, "mean_effect_all8": float(np.mean(effs)), "n_genes": len(effs),
                                    "mean_effect_passing_filter_only": float(np.mean(effs_pass)),
                                    "n_passing_filter": len(effs_pass),
                                    "not_passing_filter": [s for s in GAMETOLOGS if g5[s] and not g5[s]["passes_filter"]]}

# G1 discovery list (descriptive)
sig_list = fam[fam.q < 0.05].sort_values("p")
res["G1_discovery_q05_genes"] = [dict(gene_record(r), in_X_PAR_GRCh38=bool(id2par.get(r["ensembl_id"], False)))
                                 for _, r in sig_list.iterrows()]

# reference genes, with statsmodels cross-check
import statsmodels.api as sm
ref = {}
max_dev = 0.0
for s in REFGENES:
    row, ndup = pick_symbol(tab_c, s)
    rec = gene_record(row)
    gi = row.name
    fit = sm.OLS(Yc[:, gi], Xc).fit()
    rec["statsmodels"] = {"effect": float(fit.params[1]), "se": float(fit.bse[1]),
                          "t": float(fit.tvalues[1]), "p": float(fit.pvalues[1])}
    max_dev = max(max_dev, abs(fit.params[1] - rec["effect"]), abs(fit.bse[1] - rec["se"]),
                  abs(fit.tvalues[1] - rec["t"]))
    ref[s] = rec
res["reference_autosomal_genes_discovery"] = ref
res["statsmodels_max_abs_deviation_reference_genes"] = float(max_dev)
from statsmodels.stats.multitest import multipletests
q_sm = multipletests(fam.p.to_numpy(), method="fdr_bh")[1]
res["bh_max_abs_deviation_vs_statsmodels"] = float(np.max(np.abs(q_sm - fam.q.to_numpy())))

tab_c.to_csv(os.path.join(OUT, "discovery_CCLE_all_genes.tsv.gz"), sep="\t", index=False, compression="gzip")
log(f"discovery: tested {len(fam)}, q<0.05 {res['discovery']['G1_n_q_lt_0.05']}")

# ---------------------------------------------------------------- replication A: CMP
# Row rule from plan/PLAN_E2_addendum_1.md: per model, Sanger-sourced rows if any, else Broad-sourced;
# value rsem_tpm, mean over repeated rows of a gene (gene_id) within the chosen source; duplicate flag unused.
def run_dataset_with_missing(expr_raw, genes, lines_df, value_name):
    """As run_dataset, but genes with a missing value in some line are fitted on the lines that have one
    (filter: >=1 in at least 20% of those lines)."""
    miss = np.isnan(expr_raw)
    complete = ~miss.any(1)
    tabs = []
    out_c, X, Ylog, info = run_dataset(expr_raw[complete], genes[complete].reset_index(drop=True), lines_df, value_name)
    out_c["n_lines_with_value"] = expr_raw.shape[1]
    tabs.append(out_c)
    recs = []
    for gi in np.where(~complete)[0]:
        ok = ~miss[gi]
        sub = lines_df[ok]
        rec = genes.iloc[gi].to_dict()
        v = expr_raw[gi, ok]
        rec["n_lines_with_value"] = int(ok.sum())
        rec["n_lines_ge1"] = int((v >= 1).sum())
        rec["passes_filter"] = bool(ok.sum() > 0 and rec["n_lines_ge1"] * 5 >= ok.sum())
        yv = np.log2(v + 1.0)
        rec["effect"] = rec["se"] = rec["t"] = rec["p"] = np.nan
        if ok.sum() > 0 and sub["ylow"].nunique() == 2:
            Xg = design(sub)
            Xg = Xg[:, [0, 1] + [j for j in range(2, Xg.shape[1]) if Xg[:, j].any()]]
            if np.linalg.matrix_rank(Xg) == Xg.shape[1] and len(yv) > Xg.shape[1]:
                e, se_, t_, p_, _ = ols_many(Xg, yv[:, None])
                rec["effect"], rec["se"], rec["t"], rec["p"] = float(e[0]), float(se_[0]), float(t_[0]), float(p_[0])
        rec["mean_log_Yexpr"] = float(yv[sub["ylow"].to_numpy() == 0].mean()) if (sub.ylow == 0).any() else np.nan
        rec["mean_log_Ylow"] = float(yv[sub["ylow"].to_numpy() == 1].mean()) if (sub.ylow == 1).any() else np.nan
        recs.append(rec)
    if recs:
        tabs.append(pd.DataFrame(recs))
    out = pd.concat(tabs, ignore_index=True)
    is_special = out["symbol"].isin(MARKERS + ["XIST"])
    out["family"] = out["passes_filter"].astype(bool) & out["chrom"].isin(AUTO_X) & ~is_special & out["p"].notna()
    out["q"] = np.nan
    out.loc[out["family"], "q"] = bh(out.loc[out["family"], "p"].to_numpy())
    info["n_genes_fitted_on_subset_of_lines"] = int((~complete).sum())
    return out, info


res["replicationA"] = {"status": "not_done"}
if CMP is not None:
    log("hashing CMP file")
    hashes[os.path.basename(CMP)] = {"sha256": sha256(CMP), "bytes": os.path.getsize(CMP)}
    with gzip.open(CMP, "rt") as f:
        header = f.readline().strip().split(",")
    res["cmp_input"] = {"header": header, "row_rule": "PLAN_E2_addendum_1.md: Sanger rows if any else Broad; "
                        "rsem_tpm; mean over repeated rows of a gene_id within the chosen source"}
    want_models = set(repA["model_id"]) | set(disc["model_id"])
    cols_needed = ["dataset_id", "model_id", "gene_id", "gene_symbol", "ensembl_gene_id", "rsem_tpm",
                   "data_source", "duplicate"]
    log("reading CMP long table")
    import pyarrow.csv as pacsv
    import pyarrow.compute as pc
    import pyarrow as pa
    convert = pacsv.ConvertOptions(include_columns=cols_needed,
                                   column_types={**{c: pa.string() for c in cols_needed}, "rsem_tpm": pa.float64()})
    reader = pacsv.open_csv(CMP, convert_options=convert, read_options=pacsv.ReadOptions(block_size=1 << 26))
    chunks, n_rows_total, models_all = [], 0, set()
    vs = pa.array(sorted(want_models))
    for batch in reader:
        n_rows_total += batch.num_rows
        mid = batch.column("model_id")
        models_all.update(pc.unique(mid).to_pylist())
        chunks.append(pa.Table.from_batches([batch]).filter(pc.is_in(mid, value_set=vs)))
    cmp = pa.concat_tables(chunks).to_pandas()
    del chunks
    log(f"CMP rows total {n_rows_total}, kept {len(cmp)}")
    res["cmp_input"].update({"n_rows": int(n_rows_total), "n_models": len(models_all)})

    # source per model (rule 1)
    src_sets = cmp.groupby("model_id")["data_source"].agg(lambda s: set(s))
    chosen = src_sets.map(lambda s: "Sanger" if "Sanger" in s else "Broad")

    def source_report(df):
        ids = df["model_id"]
        ch = chosen.reindex(ids)
        avail = src_sets.reindex(ids).map(lambda s: "+".join(sorted(s)) if isinstance(s, set) else "absent")
        return {"chosen_source": {k: int(v) for k, v in ch.fillna("absent").value_counts().items()},
                "sources_available": {k: int(v) for k, v in avail.value_counts().items()}}

    res["cmp_input"]["discovery_lines_source_if_CMP_were_used"] = source_report(disc)
    cmp = cmp[cmp["data_source"] == cmp["model_id"].map(chosen)]
    cmp_rep = cmp[cmp["model_id"].isin(set(repA["model_id"]))].copy()
    res["cmp_input"]["repA_rows_by_dataset_source_duplicate"] = {
        f"{a}|{b}|dup={c}": int(v) for (a, b, c), v in
        cmp_rep.groupby(["dataset_id", "data_source", "duplicate"]).size().items()}
    nrep = cmp_rep.groupby(["model_id", "gene_id"]).size()
    res["cmp_input"]["repA_model_gene_pairs_with_repeated_rows"] = int((nrep > 1).sum())
    res["cmp_input"]["repA_models_with_repeated_rows"] = int(nrep[nrep > 1].index.get_level_values(0).nunique())
    res["cmp_input"]["repA_rows_with_missing_tpm"] = int(cmp_rep["rsem_tpm"].isna().sum())
    mat = cmp_rep.groupby(["gene_id", "model_id"])["rsem_tpm"].mean().unstack("model_id")
    present = [m for m in repA["model_id"] if m in mat.columns]
    res["cmp_input"]["repA_models_absent_from_file"] = sorted(set(repA["model_id"]) - set(present))
    repA_used = repA[repA["model_id"].isin(present)].copy()
    if len(repA_used) < len(repA):
        repA_used, k2, pt2 = tissue_filter(repA_used, "ylow")
        res["cmp_input"]["repA_tissues_after_dropping_absent"] = k2
    res["roster"]["replicationA_CMP"]["lines_by_source"] = source_report(repA_used)
    res["roster"]["replicationA_CMP"]["lines_by_source_and_tissue"] = {
        f"{t}|{s}": int(v) for (t, s), v in
        repA_used.assign(src=repA_used.model_id.map(chosen)).groupby(["tissue", "src"]).size().items()}
    repA_used.assign(cmp_source=repA_used.model_id.map(chosen)).to_csv(
        os.path.join(OUT, "roster_replicationA.tsv"), sep="\t", index=False,
        columns=["model_id", "model_name", "CCLE_ID", "RRID", "tissue", "ccle_state", "cmp_state", "ylow", "cmp_source"])
    mat = mat[repA_used["model_id"].tolist()]
    res["cmp_input"]["repA_genes_in_matrix"] = int(mat.shape[0])
    res["cmp_input"]["repA_genes_with_missing_value_in_some_line"] = int(mat.isna().any(axis=1).sum())
    res["cmp_input"]["repA_missing_cells"] = int(mat.isna().sum().sum())
    gmeta = cmp_rep.drop_duplicates("gene_id").set_index("gene_id")
    assert cmp_rep.groupby("gene_id")["ensembl_gene_id"].nunique().max() <= 1
    genes_r = pd.DataFrame({"gene_id": mat.index.to_numpy()})
    genes_r["ensembl_id"] = gmeta.loc[mat.index, "ensembl_gene_id"].map(
        lambda v: strip_version(v) if isinstance(v, str) else None).to_numpy()
    genes_r["symbol"] = gmeta.loc[mat.index, "gene_symbol"].to_numpy()
    chrom_r, how_r = annotate_chrom(genes_r["ensembl_id"], genes_r["symbol"])
    genes_r["chrom"] = chrom_r
    genes_r["chrom_match"] = how_r
    log("fitting CMP replication A")
    tab_r, info_r = run_dataset_with_missing(mat.to_numpy(float), genes_r, repA_used, "log2(rsem_tpm+1)")
    tab_r.to_csv(os.path.join(OUT, "replicationA_CMP_all_genes.tsv.gz"), sep="\t", index=False, compression="gzip")

    # match discovery genes to CMP genes: Ensembl id without version (if unique in CMP), then symbol (if unique)
    idc = tab_r["ensembl_id"].value_counts()
    by_id = tab_r[tab_r["ensembl_id"].map(idc) == 1].set_index("ensembl_id")
    syc = tab_r["symbol"].value_counts()
    by_sym = tab_r[tab_r["symbol"].map(syc) == 1].set_index("symbol")
    sig = fam[fam.q < 0.05].copy()
    rows, match_how = [], []
    for _, r in sig.iterrows():
        if r["ensembl_id"] in by_id.index:
            rows.append(by_id.loc[r["ensembl_id"]]); match_how.append("id")
        elif r["symbol"] in by_sym.index:
            rows.append(by_sym.loc[r["symbol"]]); match_how.append("symbol")
        else:
            rows.append(None); match_how.append("none")
    sig["cmp_match"] = match_how
    sig["cmp_gene_id"] = [m["gene_id"] if m is not None else None for m in rows]
    sig["cmp_symbol"] = [m["symbol"] if m is not None else None for m in rows]
    sig["cmp_n_lines_with_value"] = [int(m["n_lines_with_value"]) if m is not None else 0 for m in rows]
    sig["cmp_n_lines_ge1"] = [int(m["n_lines_ge1"]) if m is not None else 0 for m in rows]
    sig["cmp_passes_filter"] = [bool(m["passes_filter"]) if m is not None else False for m in rows]
    sig["cmp_effect"] = [float(m["effect"]) if m is not None else np.nan for m in rows]
    sig["cmp_se"] = [float(m["se"]) if m is not None else np.nan for m in rows]
    sig["cmp_p"] = [float(m["p"]) if m is not None else np.nan for m in rows]
    same = np.sign(sig["cmp_effect"]) == np.sign(sig["effect"])
    sig["replicated"] = sig["cmp_passes_filter"] & same & (sig["cmp_p"] < 0.05)
    sig["replicated_ignoring_cmp_filter"] = same & (sig["cmp_p"] < 0.05)
    sig["replicated_complete_genes_only"] = sig["replicated"] & (sig["cmp_n_lines_with_value"] == len(repA_used))
    sig.to_csv(os.path.join(OUT, "discovery_q05_with_replicationA.tsv"), sep="\t", index=False)
    # statsmodels cross-check of the replication fits for the matched genes
    Xr = design(repA_used)
    dev_r = 0.0
    for gid, e, se_ in zip(sig["cmp_gene_id"], sig["cmp_effect"], sig["cmp_se"]):
        if gid is None:
            continue
        yv = np.log2(mat.loc[gid].to_numpy(float) + 1.0)
        ok = ~np.isnan(yv)
        Xg = Xr[ok][:, [0, 1] + [j for j in range(2, Xr.shape[1]) if Xr[ok][:, j].any()]]
        fit = sm.OLS(yv[ok], Xg).fit()
        dev_r = max(dev_r, abs(fit.params[1] - e), abs(fit.bse[1] - se_))
    res["statsmodels_max_abs_deviation_replicationA_G1_genes"] = float(dev_r)
    famr = tab_r[tab_r.family]
    res["replicationA"] = {
        "status": "done",
        **info_r,
        "n_genes_in_matrix": int(len(tab_r)),
        "n_genes_pass_filter_any_chrom": int(tab_r["passes_filter"].astype(bool).sum()),
        "n_tested_autosomal_X": int(len(famr)),
        "n_q_lt_0.05_within_repA": int((famr.q < 0.05).sum()),
        "chrom_match_counts": {k: int(v) for k, v in genes_r["chrom_match"].value_counts().items()},
        "G1_discovery_q05_matched_in_cmp": {k: int(v) for k, v in sig["cmp_match"].value_counts().items()},
        "G1_discovery_q05_tested_in_repA": int(sig["cmp_passes_filter"].sum()),
        "G1_n_replicated": int(sig["replicated"].sum()),
        "G1_n_replicated_positive": int((sig["replicated"] & (sig.effect > 0)).sum()),
        "G1_n_replicated_negative": int((sig["replicated"] & (sig.effect < 0)).sum()),
        "G1_n_replicated_if_cmp_filter_not_required": int(sig["replicated_ignoring_cmp_filter"].sum()),
        "G1_n_replicated_if_genes_with_missing_values_dropped": int(sig["replicated_complete_genes_only"].sum()),
        "G1_n_same_sign_among_tested": int((sig["cmp_passes_filter"] & same).sum()),
        "G1_per_gene": [
            {"symbol": r["symbol"], "ensembl_id": r["ensembl_id"], "disc_effect": float(r["effect"]),
             "disc_q": float(r["q"]), "cmp_match": r["cmp_match"], "cmp_gene_id": r["cmp_gene_id"],
             "cmp_n_lines_with_value": int(r["cmp_n_lines_with_value"]), "cmp_n_lines_ge1": int(r["cmp_n_lines_ge1"]),
             "cmp_passes_filter": bool(r["cmp_passes_filter"]),
             "cmp_effect": (None if pd.isna(r["cmp_effect"]) else float(r["cmp_effect"])),
             "cmp_se": (None if pd.isna(r["cmp_se"]) else float(r["cmp_se"])),
             "cmp_p": (None if pd.isna(r["cmp_p"]) else float(r["cmp_p"])),
             "replicated": bool(r["replicated"])} for _, r in sig.iterrows()],
    }
    log(f"replicated {res['replicationA']['G1_n_replicated']}")
else:
    log("no --cmp file: replication A not run")

res["input_hashes"] = hashes
with open(os.path.join(OUT, "independent_results_e2.json"), "w") as f:
    json.dump(res, f, indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o))
log("done")
