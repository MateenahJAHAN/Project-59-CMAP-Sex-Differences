#!/usr/bin/env python3
"""E2: genes that differ at baseline between male-labelled lines that do and do not express Y genes.

Implements plans/PLAN_E2_genes_by_Y_expression.md (outcomes G1 to G12) with plans/PLAN_E2_addendum_1.md
(which rows of the Cell Model Passports file are used). Exploratory; lines are the unit.
analysis/part_c/run.py supplies every argument from a Project 59 work directory.

Example (WORK is the work directory, PLANS is analysis/part_c/plans):
  python e2_analysis.py \
    --labels WORK/results/C/C_cellline_sex_labels.tsv --ccle WORK/sources/CCLE_RNAseq_genes_rpkm_20180929.gct.gz \
    --cmp WORK/sources/rnaseq_latest.csv.gz --model-list WORK/sources/model_list_20240110.csv \
    --tahoe-states partA_local_states.tsv --tahoe-pb WORK/tahoe/dmso/pseudobulk_counts.parquet \
    --tahoe-genes WORK/tahoe/dmso/genes.tsv --tahoe-groups WORK/tahoe/dmso/pseudobulk_groups.tsv \
    --gtf WORK/sources/Homo_sapiens.GRCh38.110.gtf.gz --cytoband WORK/sources/cytoBand.txt.gz \
    --go WORK/sources/GO_Biological_Process_2023.txt --kegg WORK/sources/KEGG_2021_Human.txt \
    --plan PLANS/PLAN_E2_genes_by_Y_expression.md --addendum PLANS/PLAN_E2_addendum_1.md --out WORK/results/part_c/genes
"""
import argparse
import gzip
import json
import os
import sys

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.csv as pacsv
import pyarrow.parquet as pq
from scipy import stats

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from e2_lib import (GAMETOLOGS, MARKERS, OLS, Log, annotate, apply_tissue_rule, bh, exclusion_ids,  # noqa: E402
                    file_record, fit_set, load_centromeres, load_gtf_genes, mark_family, match_genes,
                    perm_family_counts, statsmodels_check, tissue_design, within_tissue_permutations)

SEED_G1 = 20261127
SEED_G2 = 20261128


# ------------------------------------------------------------------ loaders
def load_ccle(path, log):
    with gzip.open(path, "rt") as fh:
        assert fh.readline().startswith("#1.2")
        dims = [int(v) for v in fh.readline().split()]
        df = pd.read_csv(fh, sep="\t")
    assert df.shape == (dims[0], dims[1] + 2), (df.shape, dims)
    assert df.Name.is_unique
    genes = pd.DataFrame({"dataset_gene_id": df.Name.values,
                          "id_base": df.Name.str.split(".").str[0].values,
                          "symbol": df.Description.values}, index=df.Name.values)
    raw = df.drop(columns=["Name", "Description"])
    raw.index = df.Name.values
    raw = raw.astype(float)
    assert np.isfinite(raw.values).all() and (raw.values >= 0).all()
    log(f"CCLE: {raw.shape[0]} genes x {raw.shape[1]} lines (header dims {dims})")
    return genes, raw


def load_tahoe(pb_path, genes_path, groups_path, log):
    t = pq.read_table(pb_path, columns=["cell_line_id", "token_id", "count"])
    t = t.set_column(0, "cell_line_id", pc.cast(t.column("cell_line_id"), pa.string()))
    agg = t.group_by(["cell_line_id", "token_id"]).aggregate([("count", "sum")]).to_pandas()
    g = pd.read_csv(genes_path, sep="\t")
    assert g.token_id.is_unique and g.ensembl_id.is_unique
    lines = sorted(agg.cell_line_id.unique())
    M = np.zeros((len(g), len(lines)), dtype=np.int64)
    ri = pd.Series(np.arange(len(g)), index=g.token_id.values)
    ci = pd.Series(np.arange(len(lines)), index=lines)
    assert agg.token_id.isin(ri.index).all()
    M[ri[agg.token_id].values, ci[agg.cell_line_id].values] = agg.count_sum.values
    counts = pd.DataFrame(M, index=g.ensembl_id.values, columns=lines)
    lib = counts.sum(0)
    grp = pd.read_csv(groups_path, sep="\t")
    umi = grp.groupby("cell_line_id").umi.sum()
    assert (umi.reindex(lines).values == lib.values).all(), "Tahoe library size differs from groups table"
    log(f"Tahoe: {len(lines)} lines, {len(g)} tokens, {len(agg)} nonzero line x token sums; "
        f"library sizes equal the summed UMIs of pseudobulk_groups.tsv")
    genes = pd.DataFrame({"dataset_gene_id": g.ensembl_id.values, "id_base": g.ensembl_id.values,
                          "symbol": g.gene_symbol.values}, index=g.ensembl_id.values)
    cpm = counts / lib * 1e6
    return genes, cpm, lib


def load_cmp(path, models, log):
    """Addendum 1: per model, Sanger-sourced rows if any, else Broad-sourced; rsem_tpm averaged over
    repeated rows of a gene within the chosen source; the duplicate flag is not used."""
    cols = ["dataset_id", "model_id", "gene_id", "gene_symbol", "ensembl_gene_id", "rsem_tpm", "data_source",
            "duplicate"]
    types = {c: pa.string() for c in cols}
    types["rsem_tpm"] = pa.float64()
    tbl = pacsv.read_csv(path, read_options=pacsv.ReadOptions(block_size=1 << 26),
                         convert_options=pacsv.ConvertOptions(include_columns=cols, column_types=types))
    n_rows = tbl.num_rows
    n_models_file = len(pc.unique(tbl.column("model_id")))
    tbl = tbl.filter(pc.is_in(tbl.column("model_id"), value_set=pa.array(sorted(models))))
    df = tbl.to_pandas()
    for c in ["dataset_id", "model_id", "gene_id", "gene_symbol", "ensembl_gene_id", "data_source", "duplicate"]:
        df[c] = df[c].astype("category")
    assert set(df.data_source.unique()) <= {"Sanger", "Broad"}
    has_s = df[df.data_source == "Sanger"].model_id.unique()
    src = pd.Series("Broad", index=sorted(df.model_id.unique()))
    src[src.index.isin(has_s)] = "Sanger"
    both = df.groupby("model_id", observed=True).data_source.nunique()
    chosen = src.reindex(df.model_id.cat.categories.astype(str)).values
    chosen_code = pd.Index(df.data_source.cat.categories.astype(str)).get_indexer(chosen)
    keep = df.data_source.cat.codes.values == chosen_code[df.model_id.cat.codes.values]
    d = df[keep]
    reps = d.groupby(["model_id", "gene_id"], observed=True).size()
    mean = d.groupby(["model_id", "gene_id"], observed=True).rsem_tpm.mean()  # NaN rows skipped
    tpm = mean.unstack("model_id")
    tpm.index = tpm.index.astype(str)
    tpm.columns = tpm.columns.astype(str)
    ginfo = df.drop_duplicates("gene_id")[["gene_id", "gene_symbol", "ensembl_gene_id"]].copy()
    ginfo.index = ginfo.gene_id.astype(str).values
    assert ginfo.index.is_unique
    tpm = tpm.reindex(ginfo.index)
    genes = pd.DataFrame({"dataset_gene_id": ginfo.index.values,
                          "id_base": ginfo.ensembl_gene_id.astype(str).values,
                          "symbol": ginfo.gene_symbol.astype(str).values}, index=ginfo.index.values)
    info = {"rows_in_file": int(n_rows), "models_in_file": int(n_models_file),
            "rows_for_label_table_models": int(len(df)), "models_for_label_table": int(len(src)),
            "models_with_both_sources": int((both > 1).sum()),
            "models_by_chosen_source": src.value_counts().to_dict(),
            "rows_kept_by_rule": int(keep.sum()),
            "model_gene_pairs_with_repeated_rows": int((reps > 1).sum()),
            "models_with_repeated_rows": sorted(set(reps[reps > 1].index.get_level_values(0).astype(str))),
            "rows_with_missing_tpm_in_chosen_source": int(d.rsem_tpm.isna().sum()),
            "genes": int(len(genes))}
    log(f"CMP: {n_rows} rows, {n_models_file} models in file; label-table models {len(src)} "
        f"(source {info['models_by_chosen_source']}, both sources {info['models_with_both_sources']}); "
        f"repeated (model, gene) pairs in chosen source {info['model_gene_pairs_with_repeated_rows']}; "
        f"missing TPM rows in chosen source {info['rows_with_missing_tpm_in_chosen_source']}")
    return genes, tpm, src, info


# ------------------------------------------------------------------ helpers
def prep(genes, gtf, cen, excl):
    return mark_family(annotate(genes, gtf, cen), excl)


def write_tsv(df, path, index=False):
    df.to_csv(path, sep="\t", index=index, float_format="%.6g")


GENE_COLS = ["dataset_gene_id", "id_base", "symbol", "gtf_gene_id", "gtf_name", "gtf_biotype", "chrom", "arm",
             "annot_by", "is_marker_or_xist", "in_family", "frac_lines_ge1", "mean_log_group0", "mean_log_group1",
             "effect", "se", "t", "p", "q", "n_group0", "n_group1"]


def write_dataset_table(res, path, labels):
    tab = res["tab"]
    out = tab[tab.tested][GENE_COLS].copy()
    out = out.rename(columns={"mean_log_group0": f"mean_log_{labels[0]}", "mean_log_group1": f"mean_log_{labels[1]}",
                              "n_group0": f"n_lines_{labels[0]}", "n_group1": f"n_lines_{labels[1]}"})
    write_tsv(out.sort_values("p"), path)


def roster_out(r, path, extra_cols=()):
    cols = ["line_col", "model_id", "model_name", "CCLE_ID", "RRID", "tissue", "state", "y_low"] + list(extra_cols) + \
           ["included", "exclusion_reason"]
    cols = [c for c in cols if c in r.columns]
    write_tsv(r[cols], path)


def linked(disc_tab, other_res, mapping):
    """Columns of the other dataset for each discovery gene (via the cross-dataset gene mapping)."""
    ot = other_res["tab"]
    key = mapping.reindex(disc_tab.index)
    present = key.notna() & key.isin(ot.index)
    sub = ot.reindex(key.where(present).fillna("__none__").values)
    return pd.DataFrame({"key": key.values, "tested": (present.values & sub.tested.fillna(False).values.astype(bool)),
                         "effect": sub.effect.values, "p": sub.p.values, "t": sub.t.values},
                        index=disc_tab.index)


def g1_block(D, A, mapA, nperm, seed, log, tag):
    dt = D["tab"]
    hits = dt[dt.q < 0.05].copy()
    la = linked(hits, A, mapA)
    hits["repA_gene"] = la.key
    hits["repA_tested"] = la.tested
    hits["repA_effect"] = la.effect
    hits["repA_p"] = la.p
    hits["replicated"] = hits.repA_tested & (np.sign(hits.repA_effect) == np.sign(hits.effect)) & (hits.repA_p < 0.05)
    n_rep = int(hits.replicated.sum())
    # chance: permute the label within tissue in replication A
    at = A["tab"]
    tested_hits = hits[hits.repA_tested]
    rows = at.index.get_indexer(tested_hits.repA_gene.values)
    Xp = within_tissue_permutations(A["x"], A["tissue"], nperm, seed)
    sub = OLS(A["expr"].iloc[rows].T.values, tissue_design(A["tissue"]))
    with np.errstate(invalid="ignore", divide="ignore"):
        bp, tp, pp = sub.fit_many(Xp)
    sgn = np.sign(tested_hits.effect.values)[:, None]
    null = ((np.sign(bp) == sgn) & (pp < 0.05)).sum(0)
    out = {"discovery_q05": int(len(hits)), "discovery_q05_up_in_low": int((hits.effect > 0).sum()),
           "discovery_q05_down_in_low": int((hits.effect < 0).sum()),
           "discovery_q05_tested_in_repA": int(hits.repA_tested.sum()),
           "replicated": n_rep, "replicated_up_in_low": int((hits.replicated & (hits.effect > 0)).sum()),
           "replicated_down_in_low": int((hits.replicated & (hits.effect < 0)).sum()),
           "chance_permutations": nperm, "chance_seed": seed,
           "chance_mean": float(null.mean()), "chance_p95": float(np.percentile(null, 95)),
           "chance_median": float(np.median(null)), "chance_max": int(null.max()),
           "chance_n_perm_ge_observed": int((null >= n_rep).sum()),
           "chance_empirical_p": float((1 + (null >= n_rep).sum()) / (nperm + 1))}
    log(f"{tag} G1: discovery q<0.05 {out['discovery_q05']}, tested in repA {out['discovery_q05_tested_in_repA']}, "
        f"replicated {n_rep}; chance mean {out['chance_mean']:.2f}, p95 {out['chance_p95']:.2f}")
    return hits, null, out


def g2_block(D, nperm, seed, log, tag):
    counts, beta, t, p, Xp = perm_family_counts(D, nperm, seed)
    obs = int((D["tab"].q < 0.05).sum())
    out = {"observed_q05": obs, "permutations": nperm, "seed": seed, "perm_mean": float(counts.mean()),
           "perm_median": float(np.median(counts)), "perm_p95": float(np.percentile(counts, 95)),
           "perm_max": int(counts.max()), "perm_min": int(counts.min()),
           "perm_n_zero": int((counts == 0).sum()), "perm_n_ge_observed": int((counts >= obs).sum()),
           "empirical_p": float((1 + (counts >= obs).sum()) / (nperm + 1)),
           "observed_percentile_rank": float((counts < obs).mean() * 100)}
    log(f"{tag} G2: observed {obs}; permutations mean {out['perm_mean']:.1f}, p95 {out['perm_p95']:.1f}, "
        f"max {out['perm_max']}, n >= observed {out['perm_n_ge_observed']}")
    return counts, beta, out


def g6_block(D):
    h = D["tab"][D["tab"].q < 0.05]
    a = h.effect.abs()
    if len(h) == 0:
        return {"n_q05": 0}
    return {"n_q05": int(len(h)), "n_abs_effect_gt1": int((a > 1).sum()),
            "abs_effect_q1": float(np.percentile(a, 25)), "abs_effect_median": float(np.percentile(a, 50)),
            "abs_effect_q3": float(np.percentile(a, 75)), "abs_effect_min": float(a.min()),
            "abs_effect_max": float(a.max())}


def g8_block(D, rep_mask_index, log, tag):
    dt = D["tab"]
    fam = dt[dt.in_family].copy()
    fam["replicated"] = fam.index.isin(rep_mask_index)
    M = len(fam)
    N = int(fam.replicated.sum())
    rows = []
    for arm, g in fam.groupby("arm"):
        k = int(g.replicated.sum())
        n = len(g)
        p = float(stats.hypergeom.sf(k - 1, M, n, N)) if N > 0 else np.nan
        rows.append({"arm": arm, "n_tested": n, "share_tested": n / M, "n_replicated": k,
                     "share_replicated": (k / N) if N else np.nan, "expected_replicated": n * N / M,
                     "n_replicated_up_in_low": int((g.replicated & (g.effect > 0)).sum()),
                     "n_replicated_down_in_low": int((g.replicated & (g.effect < 0)).sum()),
                     "p_hypergeom_over": p, "mean_discovery_effect": float(g.effect.mean()),
                     "median_discovery_effect": float(g.effect.median())})
    tab = pd.DataFrame(rows)
    tab["q_bh"] = bh(tab.p_hypergeom_over.values)
    chrom = tab.arm.str[:-1]
    order = {c: i for i, c in enumerate([str(i) for i in range(1, 23)] + ["X"])}
    tab["_o"] = chrom.map(order) * 2 + (tab.arm.str[-1] == "q")
    tab = tab.sort_values("_o").drop(columns="_o")
    log(f"{tag} G8: {len(tab)} arms; replicated genes {N}; arms with q<0.05: "
        f"{tab[tab.q_bh < 0.05].arm.tolist()}")
    return tab


def read_enrichr(path):
    lib = {}
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            a = line.rstrip("\n").split("\t")
            genes = {x.split(",")[0].strip() for x in a[2:] if x.strip()}
            lib[a[0]] = genes
    return lib


def enrich(list_syms, bg_syms, lib, libname, direction):
    bg = set(bg_syms)
    L = set(list_syms) & bg
    M, N = len(bg), len(L)
    rows = []
    for term, gs in lib.items():
        tb = gs & bg
        if not (10 <= len(tb) <= 500):
            continue
        ov = tb & L
        k = len(ov)
        rows.append({"library": libname, "direction": direction, "term": term, "n_term_background": len(tb),
                     "n_list": N, "n_background": M, "n_overlap": k,
                     "p_hypergeom": float(stats.hypergeom.sf(k - 1, M, len(tb), N)),
                     "overlap_genes": ",".join(sorted(ov))})
    t = pd.DataFrame(rows)
    t["q_bh"] = bh(t.p_hypergeom.values)
    return t.sort_values("p_hypergeom")


def spearman(a, b):
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    if len(a) < 3:
        return {"n": int(len(a)), "rho": None, "p": None}
    r = stats.spearmanr(a, b)
    return {"n": int(len(a)), "rho": float(r.statistic), "p": float(r.pvalue)}


def sign_agreement(a, b):
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    n = len(a)
    if n == 0:
        return {"n": 0}
    k = int((np.sign(a) == np.sign(b)).sum())
    bt = stats.binomtest(k, n, 0.5, alternative="two-sided")
    return {"n": n, "n_same_sign": k, "share_same_sign": k / n, "binom_p_two_sided": float(bt.pvalue)}


def jsonable(o):
    if isinstance(o, dict):
        return {str(k): jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [jsonable(v) for v in o]
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return None if not np.isfinite(o) else float(o)
    if isinstance(o, float) and not np.isfinite(o):
        return None
    if isinstance(o, (np.bool_,)):
        return bool(o)
    return o


# ------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for a in ["labels", "ccle", "cmp", "model-list", "tahoe-states", "tahoe-pb", "tahoe-genes", "tahoe-groups",
              "gtf", "cytoband", "go", "kegg", "plan", "addendum", "out"]:
        ap.add_argument("--" + a, required=True)
    ap.add_argument("--nperm", type=int, default=200)
    args = ap.parse_args()
    out = args.out
    os.makedirs(out, exist_ok=True)
    pdir = os.path.join(out, "e2_plot_data")
    os.makedirs(pdir, exist_ok=True)
    log = Log(os.path.join(out, "e2_run.log"))
    log("E2 run; python", sys.version.split()[0], "numpy", np.__version__, "pandas", pd.__version__)
    S = {"plan": {}, "inputs": {}, "seeds": {"G1_replicationA_permutations": SEED_G1,
                                              "G2_discovery_permutations": SEED_G2,
                                              "G12_uses_same_seeds": True}, "n_permutations": args.nperm}

    # -------------------------------------------------- hashes
    for k in ["plan", "addendum"]:
        S["plan"][k] = file_record(getattr(args, k))
    log("plan sha256", S["plan"]["plan"]["sha256"], "addendum sha256", S["plan"]["addendum"]["sha256"])
    for k in ["labels", "ccle", "cmp", "model_list", "tahoe_states", "tahoe_pb", "tahoe_genes", "tahoe_groups",
              "gtf", "cytoband", "go", "kegg"]:
        S["inputs"][k] = file_record(getattr(args, k))
        log(f"input {k}: {S['inputs'][k]['bytes']} bytes sha256 {S['inputs'][k]['sha256']}")
    S["inputs"]["cmp"]["recorded_sha256_in_public_repo"] = \
        "b160cc09fa6b46ebcdf81daedba60ee7283612851848539a70050704f7c9a48d"
    S["inputs"]["cmp"]["recorded_bytes_in_public_repo"] = 1168024092
    S["inputs"]["cmp"]["matches_recorded"] = (S["inputs"]["cmp"]["sha256"] ==
                                              S["inputs"]["cmp"]["recorded_sha256_in_public_repo"]
                                              and S["inputs"]["cmp"]["bytes"] == 1168024092)

    # -------------------------------------------------- annotation
    gtf = load_gtf_genes(args.gtf)
    cen = load_centromeres(args.cytoband)
    excl = exclusion_ids(gtf)
    log(f"GTF genes {len(gtf)}; centromere boundaries from cytoBand acen bands for {len(cen)} chromosomes")

    # -------------------------------------------------- labels
    L = pd.read_csv(args.labels, sep="\t")
    assert len(L) == 1103 and L.model_id.is_unique
    T = pd.read_csv(args.tahoe_states, sep="\t")
    assert len(T) == 50 and T.cellosaurus_id.is_unique
    L["is_tahoe"] = L.RRID.isin(set(T.cellosaurus_id))
    S["labels"] = {"rows": int(len(L)), "tahoe_lines_in_label_table": int(L.is_tahoe.sum()),
                   "tahoe_lines_not_in_label_table": T[~T.cellosaurus_id.isin(L.RRID)].cell_name.tolist()}
    base_m = (L.annotated_sex == "Male") & (~L.sex_specific_lineage.astype(bool)) & (~L.is_tahoe)
    base_f = (L.annotated_sex == "Female") & (~L.sex_specific_lineage.astype(bool)) & (~L.is_tahoe)

    def roster(mask, state_col, low, high, line_col):
        r = L[mask & L[state_col].isin([low, high])].copy()
        r["state"] = r[state_col]
        r["y_low"] = (r.state == low).astype(int)
        r["line_col"] = r[line_col].astype(str)
        return r

    # -------------------------------------------------- CCLE
    cg, craw = load_ccle(args.ccle, log)
    cg = prep(cg, gtf, cen, excl)
    S["annotation_ccle"] = cg.annot_by.value_counts().to_dict()
    clog = np.log2(craw + 1.0)
    cok = craw >= 1.0

    # -------------------------------------------------- Tahoe
    tg, tcpm, tlib = load_tahoe(args.tahoe_pb, args.tahoe_genes, args.tahoe_groups, log)
    tg = prep(tg, gtf, cen, excl)
    S["annotation_tahoe"] = tg.annot_by.value_counts().to_dict()
    tlog = np.log2(tcpm + 1.0)
    tok = tcpm >= 1.0

    # -------------------------------------------------- CMP
    cm_models = set(L.model_id)
    mg, mtpm, msrc, minfo = load_cmp(args.cmp, cm_models, log)
    mg = prep(mg, gtf, cen, excl)
    S["annotation_cmp"] = mg.annot_by.value_counts().to_dict()
    S["cmp_rule"] = minfo
    mlog = np.log2(mtpm + 1.0)
    mok = mtpm >= 1.0  # missing values compare False; such genes are not fitted in a set that lacks them

    # -------------------------------------------------- analysis sets
    sets = {}
    lab = L.set_index("model_id")

    # discovery (Y)
    r = roster(base_m, "ccle_state", "Y-lost", "XY", "CCLE_ID")
    assert r.line_col.isin(craw.columns).all()
    S["discovery_Y_candidates_from_label_table"] = {"n": int(len(r)), "by_state": r.state.value_counts().to_dict()}
    r, tt = apply_tissue_rule(r, 2)
    sets["discovery_Y"] = (r, tt)
    # replication A (Y)
    r = roster(base_m & (L.ccle_state == "not_measured"), "cmp_state", "Y-lost", "XY", "model_id")
    has = r.model_id.isin(mtpm.columns)
    r["cmp_source"] = r.model_id.map(msrc)
    S["repA_Y_candidates_from_label_table"] = {"n": int(len(r)), "by_state": r.state.value_counts().to_dict(),
                                               "with_cmp_rows": int(has.sum())}
    r = r[has]
    r, tt = apply_tissue_rule(r, 2)
    sets["repA_Y"] = (r, tt)
    # Tahoe (Y)
    tr = T[T.annotation == "Male"].copy()
    tr["tissue"] = tr.organ
    tr["y_low"] = (~tr.y_high.astype(bool)).astype(int)
    tr["state"] = np.where(tr.y_high, "y_score_at_or_above_cutoff", "y_score_below_cutoff")
    tr["line_col"] = tr.cellosaurus_id
    tr["model_name"] = tr.cell_name
    tr["RRID"] = tr.cellosaurus_id
    tr["label_table_annotated_sex"] = tr.RRID.map(L.set_index("RRID").annotated_sex)
    tr["part_a_state"] = T.set_index("cellosaurus_id").state.reindex(tr.RRID).values
    assert tr.line_col.isin(tcpm.columns).all()
    S["tahoe_Y_candidates"] = {"n": int(len(tr)), "y_high": int(tr.y_high.sum()), "y_low": int((~tr.y_high).sum())}
    trr, tt = apply_tissue_rule(tr, 1)
    sets["tahoe_Y"] = (trr, tt)
    # same lines, other laboratory (G11): discovery lines with Sanger-sourced CMP rows, CCLE state as grouping
    dr = sets["discovery_Y"][0]
    r = dr[dr.included].drop(columns=["tissue_kept", "included", "exclusion_reason"]).copy()
    r["cmp_source"] = r.model_id.map(msrc)
    S["samelines_Y_candidates"] = {"discovery_lines": int(len(r)),
                                   "cmp_source": r.cmp_source.fillna("none").value_counts().to_dict()}
    r = r[r.cmp_source == "Sanger"].copy()
    r["line_col"] = r.model_id
    r, tt = apply_tissue_rule(r, 2)
    sets["samelines_Y"] = (r, tt)
    # XIST contrast (G12)
    r = roster(base_f, "ccle_state", "XIST-lost", "XX-like", "CCLE_ID")
    assert r.line_col.isin(craw.columns).all()
    S["discovery_XIST_candidates_from_label_table"] = {"n": int(len(r)), "by_state": r.state.value_counts().to_dict()}
    r, tt = apply_tissue_rule(r, 2)
    sets["discovery_XIST"] = (r, tt)
    r = roster(base_f & (L.ccle_state == "not_measured"), "cmp_state", "XIST-lost", "XX-like", "model_id")
    has = r.model_id.isin(mtpm.columns)
    r["cmp_source"] = r.model_id.map(msrc)
    S["repA_XIST_candidates_from_label_table"] = {"n": int(len(r)), "by_state": r.state.value_counts().to_dict(),
                                                  "with_cmp_rows": int(has.sum())}
    r = r[has]
    r, tt = apply_tissue_rule(r, 2)
    sets["repA_XIST"] = (r, tt)

    S["analysis_sets"] = {}
    for name, (r, tt) in sets.items():
        inc = r[r.included]
        d = {"n_lines": int(len(inc)), "n_group0": int((inc.y_low == 0).sum()), "n_group1": int((inc.y_low == 1).sum()),
             "n_tissues": int(inc.tissue.nunique()), "tissues_kept": sorted(inc.tissue.unique()),
             "tissues_dropped": sorted(set(r.tissue) - set(inc.tissue)),
             "n_lines_dropped_by_tissue_rule": int((~r.included).sum())}
        if "cmp_source" in r.columns:
            d["lines_by_cmp_source"] = inc.cmp_source.value_counts().to_dict()
        S["analysis_sets"][name] = d
        roster_out(r, os.path.join(out, f"e2_roster_{name}.tsv"),
                   extra_cols=[c for c in ["cmp_source", "label_table_annotated_sex", "part_a_state", "organ"]
                               if c in r.columns])
        write_tsv(tt, os.path.join(out, f"e2_tissues_{name}.tsv"))
        log(f"set {name}: {d}")

    # -------------------------------------------------- fits
    def inc(name):
        return sets[name][0][sets[name][0].included]

    D = fit_set(clog, cok, cg, inc("discovery_Y"), "discovery_Y", log)
    A = fit_set(mlog, mok, mg, inc("repA_Y"), "repA_Y", log)
    TB = fit_set(tlog, tok, tg, inc("tahoe_Y"), "tahoe_Y", log)
    SL = fit_set(mlog, mok, mg, inc("samelines_Y"), "samelines_Y", log)
    DX = fit_set(clog, cok, cg, inc("discovery_XIST"), "discovery_XIST", log)
    AX = fit_set(mlog, mok, mg, inc("repA_XIST"), "repA_XIST", log)
    for name, R in [("discovery_Y", D), ("repA_Y", A), ("tahoe_Y", TB), ("samelines_Y", SL),
                    ("discovery_XIST", DX), ("repA_XIST", AX)]:
        S["analysis_sets"][name].update({"df_residual": int(R["ols"].df), "genes_fitted": int(len(R["tab"])),
                                         "genes_not_fitted_missing_values": R["n_incomplete_genes"],
                                         "genes_tested": int(R["tab"].tested.sum()),
                                         "genes_in_test_family": int(R["tab"].in_family.sum()),
                                         "tested_by_chrom": R["tab"][R["tab"].tested].chrom.fillna("unannotated")
                                         .value_counts().to_dict(),
                                         "q05_in_family": int((R["tab"].q < 0.05).sum())})
    ylab = ("Y_expressing", "Y_low")
    xlab = ("XX_like", "XIST_lost")
    write_dataset_table(D, os.path.join(out, "e2_discovery_ccle_Y_tested_genes.tsv"), ylab)
    write_dataset_table(A, os.path.join(out, "e2_replicationA_cmp_Y_tested_genes.tsv"), ylab)
    write_dataset_table(TB, os.path.join(out, "e2_replicationB_tahoe_Y_tested_genes.tsv"), ylab)
    write_dataset_table(SL, os.path.join(out, "e2_samelines_cmp_Y_tested_genes.tsv"), ylab)
    write_dataset_table(DX, os.path.join(out, "e2_discovery_ccle_XIST_tested_genes.tsv"), xlab)
    write_dataset_table(AX, os.path.join(out, "e2_replicationA_cmp_XIST_tested_genes.tsv"), xlab)

    # -------------------------------------------------- statsmodels check
    rng = np.random.default_rng(0)
    chk = []
    for R in [D, A, TB, SL, DX, AX]:
        tab = R["tab"]
        fam_keys = tab.index[tab.in_family]
        pick = list(rng.choice(fam_keys, 5, replace=False))
        mk = tab.index[tab.symbol.isin(["RPS4Y1", "XIST"])].tolist()
        chk += statsmodels_check(R["name"], R["expr"], R["x"], R["tissue"], pick + mk, tab.effect, tab.t, tab.p)

    # -------------------------------------------------- gene matching across datasets
    mapA, howA = match_genes(cg, mg)
    mapT, howT = match_genes(cg, tg)
    S["gene_matching_from_ccle"] = {"to_cmp": howA.value_counts().to_dict(), "to_tahoe": howT.value_counts().to_dict()}
    log("gene matching CCLE->CMP", S["gene_matching_from_ccle"]["to_cmp"], "CCLE->Tahoe",
        S["gene_matching_from_ccle"]["to_tahoe"])

    # -------------------------------------------------- G1 and G2 (Y)
    hits, nullA, g1 = g1_block(D, A, mapA, args.nperm, SEED_G1, log, "Y")
    g1["discovery_q05_share_replicated"] = g1["replicated"] / g1["discovery_q05"] if g1["discovery_q05"] else None
    g1["chance_mean_share"] = g1["chance_mean"] / g1["discovery_q05"] if g1["discovery_q05"] else None
    S["G1"] = g1
    lt = linked(hits, TB, mapT)
    hits["tahoe_gene"] = lt.key
    hits["tahoe_tested"] = lt.tested
    hits["tahoe_effect"] = lt.effect
    hits["tahoe_p"] = lt.p
    rep = hits[hits.replicated].copy()
    rep["direction"] = np.where(rep.effect > 0, "higher_in_Y_low", "lower_in_Y_low")
    rcols = ["dataset_gene_id", "id_base", "symbol", "gtf_name", "chrom", "arm", "direction", "effect", "se", "p", "q",
             "repA_gene", "repA_effect", "repA_p", "tahoe_tested", "tahoe_effect", "tahoe_p"]
    write_tsv(rep[rcols].sort_values("p"), os.path.join(out, "e2_replicated_Y.tsv"))
    write_tsv(hits[rcols[:6] + ["effect", "se", "p", "q", "repA_gene", "repA_tested", "repA_effect", "repA_p",
                                "replicated", "tahoe_tested", "tahoe_effect", "tahoe_p"]].sort_values("p"),
              os.path.join(out, "e2_G1_discovery_q05_genes_Y.tsv"))
    write_tsv(pd.DataFrame({"permutation": np.arange(1, args.nperm + 1), "n_replicated_by_chance": nullA}),
              os.path.join(out, "e2_G1_chance_permutations_Y.tsv"))

    g2counts, g2beta, g2 = g2_block(D, args.nperm, SEED_G2, log, "Y")
    S["G2"] = g2
    write_tsv(pd.DataFrame({"permutation": np.arange(1, args.nperm + 1), "n_q05": g2counts}),
              os.path.join(out, "e2_G2_permutations_Y.tsv"))

    # -------------------------------------------------- G3 markers and XIST
    g3 = []
    for setname, R, contrast in [("discovery_Y", D, "Y"), ("repA_Y", A, "Y"), ("tahoe_Y", TB, "Y"),
                                 ("samelines_Y", SL, "Y"), ("discovery_XIST", DX, "XIST"), ("repA_XIST", AX, "XIST")]:
        tab = R["tab"]
        for sym in MARKERS + ["XIST"]:
            g = tab[tab.symbol == sym]
            for k, row in g.iterrows():
                g3.append({"contrast": contrast, "analysis_set": setname, "symbol": sym, "gene": k,
                           "chrom": row.chrom, "passes_expression_filter": bool(row.tested), "effect": row.effect,
                           "se": row.se, "t": row.t, "p": row.p, "mean_log_group0": row.mean_log_group0,
                           "mean_log_group1": row.mean_log_group1})
    g3 = pd.DataFrame(g3)
    write_tsv(g3, os.path.join(out, "e2_G3_markers_xist.tsv"))
    S["G3"] = {s: {r.symbol: {"effect": r.effect, "p": r.p} for r in g3[g3.analysis_set == s].itertuples()}
               for s in g3.analysis_set.unique()}

    # -------------------------------------------------- G4 non-marker Y genes
    g4rows = []
    S["G4"] = {}
    for setname, R in [("discovery_Y", D), ("repA_Y", A), ("tahoe_Y", TB)]:
        tab = R["tab"]
        y = tab[tab.tested & (tab.chrom == "Y") & ~tab.is_marker_or_xist]
        for k, row in y.iterrows():
            g4rows.append({"analysis_set": setname, "gene": k, "symbol": row.symbol, "gtf_name": row.gtf_name,
                           "gtf_biotype": row.gtf_biotype, "effect": row.effect, "se": row.se, "p": row.p,
                           "frac_lines_ge1": row.frac_lines_ge1})
        S["G4"][setname] = {"n_genes": int(len(y)), "n_negative": int((y.effect < 0).sum()),
                            "share_negative": float((y.effect < 0).mean()) if len(y) else None,
                            "n_negative_p05": int(((y.effect < 0) & (y.p < 0.05)).sum()),
                            "n_positive_p05": int(((y.effect > 0) & (y.p < 0.05)).sum()),
                            "genes": y.symbol.tolist()}
        log(f"G4 {setname}: {S['G4'][setname]['n_genes']} Y genes, share negative {S['G4'][setname]['share_negative']}")
    write_tsv(pd.DataFrame(g4rows), os.path.join(out, "e2_G4_nonmarker_Y_genes.tsv"))

    # -------------------------------------------------- G5 X gametologs
    dt = D["tab"]
    g5 = []
    keys = []
    for sym in GAMETOLOGS:
        g = dt[dt.symbol == sym]
        assert len(g) == 1, sym
        k = g.index[0]
        keys.append(k)
        row = g.iloc[0]
        la = linked(g, A, mapA).iloc[0]
        lb = linked(g, TB, mapT).iloc[0]
        g5.append({"symbol": sym, "gene": k, "passes_filter_discovery": bool(row.tested), "effect": row.effect,
                   "se": row.se, "p": row.p, "q": row.q, "repA_tested": bool(la.tested), "repA_effect": la.effect,
                   "repA_p": la.p, "tahoe_tested": bool(lb.tested), "tahoe_effect": lb.effect, "tahoe_p": lb.p})
    g5 = pd.DataFrame(g5)
    idx = dt.index.get_indexer(keys)
    perm_means = g2beta[idx, :].mean(0)
    obs_mean = float(g5.effect.mean())
    p5 = float((1 + (np.abs(perm_means) >= abs(obs_mean)).sum()) / (args.nperm + 1))
    write_tsv(g5, os.path.join(out, "e2_G5_x_gametologs.tsv"))
    write_tsv(pd.DataFrame({"permutation": np.arange(1, args.nperm + 1), "mean_gametolog_effect": perm_means}),
              os.path.join(out, "e2_G5_permutation_means.tsv"))
    S["G5"] = {"genes": {r.symbol: {"effect": r.effect, "p": r.p, "passes_filter": r.passes_filter_discovery}
                         for r in g5.itertuples()},
               "mean_effect_8": obs_mean, "perm_p_two_sided": p5, "permutations": args.nperm, "seed": SEED_G2,
               "perm_mean_of_means": float(perm_means.mean()), "perm_sd_of_means": float(perm_means.std(ddof=1))}
    log(f"G5: mean effect {obs_mean:.4f}, permutation p {p5:.4f}")

    # -------------------------------------------------- G6
    S["G6"] = g6_block(D)
    write_tsv(pd.DataFrame([dict(contrast="Y", **S["G6"])]), os.path.join(out, "e2_G6_effect_sizes_Y.tsv"))

    # -------------------------------------------------- G7 Tahoe agreement
    g7 = {}
    for lbl, sub in [("replicated", hits[hits.replicated]), ("discovery_q05", hits)]:
        s = sub[sub.tahoe_tested]
        g7[lbl] = {"n_genes": int(len(sub)), "n_tested_in_tahoe": int(len(s)),
                   "sign": sign_agreement(s.effect, s.tahoe_effect), "spearman": spearman(s.effect, s.tahoe_effect)}
    S["G7"] = g7
    rows = []
    for k, v in g7.items():
        rows.append({"gene_set": k, "n_genes": v["n_genes"], "n_tested_in_tahoe": v["n_tested_in_tahoe"],
                     "n_same_sign": v["sign"].get("n_same_sign"), "share_same_sign": v["sign"].get("share_same_sign"),
                     "binom_p_two_sided": v["sign"].get("binom_p_two_sided"), "spearman_rho": v["spearman"]["rho"],
                     "spearman_p": v["spearman"]["p"]})
    write_tsv(pd.DataFrame(rows), os.path.join(out, "e2_G7_tahoe_agreement.tsv"))
    log("G7", g7)

    # -------------------------------------------------- G8 arms
    g8 = g8_block(D, rep.index, log, "Y")
    write_tsv(g8, os.path.join(out, "e2_G8_arms_Y.tsv"))
    S["G8"] = {"n_arms": int(len(g8)), "n_replicated": int(len(rep)),
               "arms_q05": g8[g8.q_bh < 0.05].arm.tolist(),
               "min_q": float(g8.q_bh.min()) if g8.q_bh.notna().any() else None,
               "arm_min_q": g8.loc[g8.q_bh.idxmin(), "arm"] if g8.q_bh.notna().any() else None}

    # -------------------------------------------------- G9 ploidy
    ml = pd.read_csv(args.model_list, low_memory=False)
    assert ml.model_id.is_unique
    ploidy = ml.set_index("model_id").ploidy_wes.fillna(ml.set_index("model_id").ploidy_snp6)
    pl_src = np.where(ml.set_index("model_id").ploidy_wes.notna(), "ploidy_wes",
                      np.where(ml.set_index("model_id").ploidy_snp6.notna(), "ploidy_snp6", "none"))
    pl_src = pd.Series(pl_src, index=ml.model_id)
    dr = D["roster"].copy()
    dr["ploidy"] = dr.model_id.map(ploidy)
    dr["ploidy_source"] = dr.model_id.map(pl_src)
    pr = dr[dr.ploidy.notna()]
    sel = D["roster"].line_col.isin(pr.line_col).values
    xp = D["x"][sel]
    tisp = D["tissue"][sel]
    Ep = D["expr"].loc[hits.index, pr.line_col.tolist()]
    Zp = np.column_stack([tissue_design(tisp), pr.ploidy.values])
    op = OLS(Ep.T.values, Zp)
    with np.errstate(invalid="ignore", divide="ignore"):
        bpl, sepl, tpl, ppl = op.fit(xp)
    g9 = hits[["dataset_gene_id", "symbol", "chrom", "arm", "effect", "p", "q", "replicated"]].copy()
    g9["effect_ploidy_adjusted"] = bpl
    g9["se_ploidy_adjusted"] = sepl
    g9["p_ploidy_adjusted"] = ppl
    g9["ratio_adjusted_to_original"] = g9.effect_ploidy_adjusted / g9.effect
    g9["keeps_sign_and_half"] = g9.ratio_adjusted_to_original >= 0.5
    write_tsv(g9.sort_values("p"), os.path.join(out, "e2_G9_ploidy.tsv"))
    write_tsv(dr[["line_col", "model_id", "model_name", "tissue", "state", "y_low", "ploidy", "ploidy_source"]],
              os.path.join(out, "e2_G9_ploidy_lines.tsv"))
    # ploidy coefficient check against statsmodels for 3 genes
    chk += statsmodels_check("G9_ploidy", Ep, xp, tisp, list(Ep.index[:3]) if len(Ep) else [],
                             pd.Series(bpl, index=Ep.index), pd.Series(tpl, index=Ep.index),
                             pd.Series(ppl, index=Ep.index), extra=pr.ploidy.values)
    S["G9"] = {"discovery_lines": int(len(dr)), "lines_with_ploidy": int(len(pr)),
               "lines_with_ploidy_by_group": {"Y_expressing": int((pr.y_low == 0).sum()), "Y_low": int((pr.y_low == 1).sum())},
               "ploidy_source": pr.ploidy_source.value_counts().to_dict(),
               "mean_ploidy_by_group": {"Y_expressing": float(pr[pr.y_low == 0].ploidy.mean()),
                                        "Y_low": float(pr[pr.y_low == 1].ploidy.mean())},
               "G1_discovery_genes": int(len(g9)), "keep_sign_and_half": int(g9.keeps_sign_and_half.sum()),
               "replicated_genes": int(g9.replicated.sum()),
               "replicated_keep_sign_and_half": int((g9.replicated & g9.keeps_sign_and_half).sum()),
               "adjusted_p05": int((g9.p_ploidy_adjusted < 0.05).sum())}
    log("G9", S["G9"])

    # -------------------------------------------------- G10 enrichment
    go = read_enrichr(args.go)
    kegg = read_enrichr(args.kegg)
    fam = dt[dt.in_family]
    sym = fam.gtf_name.where(fam.gtf_name.notna(), fam.symbol)
    bg = set(sym)
    rep_sym = rep.gtf_name.where(rep.gtf_name.notna(), rep.symbol)
    g10 = []
    S["G10"] = {"background_genes": len(bg), "libraries": {"GO_Biological_Process_2023": len(go),
                                                         "KEGG_2021_Human": len(kegg)}}
    for direction in ["higher_in_Y_low", "lower_in_Y_low"]:
        ls = set(rep_sym[rep.direction == direction])
        S["G10"][direction] = {"n_genes": len(ls)}
        if len(ls) < 10:
            S["G10"][direction]["run"] = False
            log(f"G10 {direction}: {len(ls)} genes, fewer than 10, not run")
            continue
        S["G10"][direction]["run"] = True
        for libname, lib in [("GO_Biological_Process_2023", go), ("KEGG_2021_Human", kegg)]:
            e = enrich(ls, bg, lib, libname, direction)
            g10.append(e)
            sig = e[(e.q_bh < 0.05) & (e.n_overlap >= 5)]
            S["G10"][direction][libname] = {"terms_tested": int(len(e)), "terms_q05_overlap_ge5": int(len(sig)),
                                            "terms": sig.term.tolist()[:50]}
            log(f"G10 {direction} {libname}: {len(e)} terms tested, {len(sig)} at q<0.05 with >=5 genes")
    g10 = pd.concat(g10) if g10 else pd.DataFrame(columns=["library", "direction", "term"])
    write_tsv(g10, os.path.join(out, "e2_G10_enrichment_all_terms.tsv"))
    g10s = g10[(g10.q_bh < 0.05) & (g10.n_overlap >= 5)] if len(g10) else g10
    write_tsv(g10s, os.path.join(out, "e2_G10_enrichment_q05.tsv"))

    # -------------------------------------------------- G11 same lines
    mapS, _ = match_genes(cg, mg)
    ls = linked(dt[dt.in_family], SL, mapS)
    both = ls[ls.tested]
    df_g11 = pd.DataFrame({"gene": both.index, "symbol": dt.loc[both.index, "symbol"].values,
                           "discovery_effect": dt.loc[both.index, "effect"].values,
                           "discovery_q": dt.loc[both.index, "q"].values,
                           "samelines_gene": both.key.values, "samelines_effect": both.effect.values,
                           "samelines_p": both.p.values})
    sp = spearman(df_g11.discovery_effect, df_g11.samelines_effect)
    sph = spearman(df_g11[df_g11.discovery_q < 0.05].discovery_effect,
                   df_g11[df_g11.discovery_q < 0.05].samelines_effect)
    S["G11"] = {"lines": S["analysis_sets"]["samelines_Y"]["n_lines"], "genes_tested_in_both": sp["n"],
                "spearman_rho": sp["rho"], "spearman_p": sp["p"],
                "descriptive_discovery_q05_subset": sph}
    write_tsv(pd.DataFrame([{"lines": S["G11"]["lines"], "genes_tested_in_both": sp["n"], "spearman_rho": sp["rho"],
                             "spearman_p": sp["p"], "q05_subset_n": sph["n"], "q05_subset_rho": sph["rho"]}]),
              os.path.join(out, "e2_G11_samelines_summary.tsv"))
    write_tsv(df_g11, os.path.join(out, "e2_G11_samelines_effects.tsv"))
    log("G11", S["G11"])

    # -------------------------------------------------- G12 XIST contrast
    mapAX, _ = match_genes(cg, mg)
    hx, nullX, g1x = g1_block(DX, AX, mapAX, args.nperm, SEED_G1, log, "XIST")
    g2xc, _, g2x = g2_block(DX, args.nperm, SEED_G2, log, "XIST")
    repx = hx[hx.replicated].copy()
    repx["direction"] = np.where(repx.effect > 0, "higher_in_XIST_lost", "lower_in_XIST_lost")
    write_tsv(repx[["dataset_gene_id", "id_base", "symbol", "gtf_name", "chrom", "arm", "direction", "effect", "se",
                    "p", "q", "repA_gene", "repA_effect", "repA_p"]].sort_values("p"),
              os.path.join(out, "e2_replicated_XIST.tsv"))
    write_tsv(hx[["dataset_gene_id", "symbol", "chrom", "arm", "effect", "se", "p", "q", "repA_gene", "repA_tested",
                  "repA_effect", "repA_p", "replicated"]].sort_values("p"),
              os.path.join(out, "e2_G12_G1_discovery_q05_genes_XIST.tsv"))
    write_tsv(pd.DataFrame({"permutation": np.arange(1, args.nperm + 1), "n_replicated_by_chance": nullX}),
              os.path.join(out, "e2_G12_G1_chance_permutations_XIST.tsv"))
    write_tsv(pd.DataFrame({"permutation": np.arange(1, args.nperm + 1), "n_q05": g2xc}),
              os.path.join(out, "e2_G12_G2_permutations_XIST.tsv"))
    g6x = g6_block(DX)
    write_tsv(pd.DataFrame([dict(contrast="XIST", **g6x)]), os.path.join(out, "e2_G12_G6_effect_sizes_XIST.tsv"))
    g8x = g8_block(DX, repx.index, log, "XIST")
    write_tsv(g8x, os.path.join(out, "e2_G12_G8_arms_XIST.tsv"))
    S["G12"] = {"G1": g1x, "G2": g2x, "G6": g6x,
                "G8": {"n_arms": int(len(g8x)), "n_replicated": int(len(repx)),
                       "arms_q05": g8x[g8x.q_bh < 0.05].arm.tolist(),
                       "min_q": float(g8x.q_bh.min()) if g8x.q_bh.notna().any() else None,
                       "arm_min_q": g8x.loc[g8x.q_bh.idxmin(), "arm"] if g8x.q_bh.notna().any() else None}}

    # -------------------------------------------------- checks and plot data
    chk = pd.DataFrame(chk)
    write_tsv(chk, os.path.join(out, "e2_check_statsmodels.tsv"))
    S["statsmodels_check"] = {"n_fits": int(len(chk)), "max_abs_diff_t": float(chk.abs_diff_t.max()),
                              "max_abs_diff_effect": float(chk.abs_diff_effect.max()),
                              "max_abs_diff_p": float(chk.abs_diff_p.max())}
    log("statsmodels check", S["statsmodels_check"])

    la = linked(dt, A, mapA)
    lt = linked(dt, TB, mapT)
    for nm, R, lnk in [("Y", D, (la, lt)), ("XIST", DX, (linked(DX["tab"], AX, mapAX), None))]:
        tb = R["tab"]
        f = tb[tb.tested]
        v = pd.DataFrame({"gene": f.index, "symbol": f.symbol.values, "chrom": f.chrom.values, "arm": f.arm.values,
                          "in_family": f.in_family.values, "discovery_effect": f.effect.values,
                          "discovery_p": f.p.values, "discovery_q": f.q.values})
        l1 = lnk[0].loc[f.index]
        v["repA_tested"] = l1.tested.values
        v["repA_effect"] = l1.effect.values
        v["repA_p"] = l1.p.values
        if lnk[1] is not None:
            l2 = lnk[1].loc[f.index]
            v["tahoe_tested"] = l2.tested.values
            v["tahoe_effect"] = l2.effect.values
            v["tahoe_p"] = l2.p.values
        repset = rep.index if nm == "Y" else repx.index
        v["replicated"] = v.gene.isin(repset)
        write_tsv(v, os.path.join(pdir, f"discovery_vs_replication_{nm}.tsv"))
    write_tsv(g8, os.path.join(pdir, "arms_Y.tsv"))
    write_tsv(g8x, os.path.join(pdir, "arms_XIST.tsv"))
    write_tsv(g10, os.path.join(pdir, "enrichment_Y.tsv"))
    write_tsv(pd.DataFrame({"permutation": np.arange(1, args.nperm + 1), "G2_n_q05": g2counts,
                            "G1_n_replicated_by_chance": nullA}), os.path.join(pdir, "permutation_nulls_Y.tsv"))

    with open(os.path.join(out, "e2_summary.json"), "w") as fh:
        json.dump(jsonable(S), fh, indent=1, default=str)
    log("done")


if __name__ == "__main__":
    main()
