"""Shared functions for E2 (plans/PLAN_E2_genes_by_Y_expression.md).

Per-gene OLS is vectorised: covariates (tissue fixed effects, optionally ploidy) are projected out of
both the expression matrix and the group indicator with one QR decomposition per analysis set, then
the residualised expression is regressed on the residualised indicator (Frisch-Waugh-Lovell).
"""
import gzip
import hashlib
import os
import re
import sys
import time

import numpy as np
import pandas as pd
from scipy import stats

MARKERS = ["RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY", "ZFY", "USP9Y", "NLGN4Y"]
GAMETOLOGS = ["RPS4X", "DDX3X", "KDM5C", "KDM6A", "EIF1AX", "ZFX", "USP9X", "NLGN4X"]
AUTX = [str(i) for i in range(1, 23)] + ["X"]
CHROMS = AUTX + ["Y"]


# ------------------------------------------------------------------ logging and hashing
class Log:
    def __init__(self, path):
        self.fh = open(path, "w", encoding="utf-8")
        self.t0 = time.time()

    def __call__(self, *a):
        msg = " ".join(str(x) for x in a)
        line = f"[{time.time() - self.t0:8.1f}s] {msg}"
        print(line, flush=True)
        self.fh.write(line + "\n")
        self.fh.flush()


def sha256(path, block=1 << 23):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while True:
            b = fh.read(block)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def file_record(path):
    return {"path": os.path.basename(path), "bytes": os.path.getsize(path), "sha256": sha256(path)}


# ------------------------------------------------------------------ annotation
def load_gtf_genes(path):
    rows = []
    rid = re.compile(r'gene_id "([^"]+)"')
    rname = re.compile(r'gene_name "([^"]+)"')
    rbt = re.compile(r'gene_biotype "([^"]+)"')
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            a = line.split("\t")
            if a[2] != "gene":
                continue
            m = rname.search(a[8])
            b = rbt.search(a[8])
            rows.append((rid.search(a[8]).group(1), m.group(1) if m else None, a[0], int(a[3]), int(a[4]),
                         b.group(1) if b else None))
    g = pd.DataFrame(rows, columns=["gene_id", "gene_name", "chrom", "start", "end", "biotype"])
    assert g.gene_id.is_unique
    return g.set_index("gene_id")


def load_centromeres(path):
    """Boundary between p and q arm: end of the last p-arm 'acen' band (= start of the q-arm acen band)."""
    cb = pd.read_csv(path, sep="\t", header=None, names=["chrom", "start", "end", "band", "stain"])
    cen = {}
    for c in CHROMS:
        a = cb[(cb.chrom == "chr" + c) & (cb.stain == "acen")]
        assert len(a) == 2, c
        p = a[a.band.str.startswith("p")]
        q = a[a.band.str.startswith("q")]
        assert len(p) == 1 and len(q) == 1 and int(p.end.iloc[0]) == int(q.start.iloc[0])
        cen[c] = int(p.end.iloc[0])
    return cen


def annotate(genes, gtf, cen):
    """genes: DataFrame with id_base and symbol. Match to the GTF on Ensembl id without version, then on
    symbol when the symbol occurs once in the GTF. Arm from the gene midpoint against the centromere."""
    out = genes.copy()
    name_counts = gtf.gene_name.value_counts()
    uniq_names = gtf[gtf.gene_name.isin(name_counts[name_counts == 1].index)]
    by_name = pd.Series(uniq_names.index, index=uniq_names.gene_name)
    gid = out.id_base.where(out.id_base.isin(gtf.index))
    out["annot_by"] = np.where(gid.notna(), "ensembl_id", None)
    miss = gid.isna()
    alt = out.loc[miss, "symbol"].map(by_name)
    gid.loc[miss] = alt
    out.loc[miss & gid.notna(), "annot_by"] = "symbol"
    out["gtf_gene_id"] = gid
    sub = gtf.reindex(gid.fillna("__none__").values)
    out["chrom"] = sub.chrom.values
    out["gtf_name"] = sub.gene_name.values
    out["gtf_biotype"] = sub.biotype.values
    mid = (sub.start.values + sub.end.values) / 2.0
    out["midpoint"] = mid
    arm = []
    for c, m in zip(out.chrom.values, mid):
        if isinstance(c, str) and c in cen:
            arm.append(c + ("p" if m < cen[c] else "q"))
        elif c == "MT":
            arm.append("MT")
        else:
            arm.append(None)
    out["arm"] = arm
    out["annot_by"] = out["annot_by"].fillna("none")
    return out


def exclusion_ids(gtf):
    """GTF ids of the 8 markers (chromosome Y copies) and XIST."""
    m = gtf[(gtf.gene_name.isin(MARKERS)) & (gtf.chrom == "Y")]
    x = gtf[gtf.gene_name == "XIST"]
    assert len(m) == 8 and len(x) == 1, (len(m), len(x))
    return set(m.index) | set(x.index)


def mark_family(genes, excl_ids):
    is_excl = genes.gtf_gene_id.isin(excl_ids) | genes.symbol.isin(MARKERS + ["XIST"])
    genes = genes.copy()
    genes["is_marker_or_xist"] = is_excl.values
    genes["autosomal_or_x"] = genes.chrom.isin(AUTX).values
    genes["in_family_if_tested"] = genes.autosomal_or_x & ~genes.is_marker_or_xist
    return genes


def match_genes(a, b):
    """Map genes of table a (index = key) to genes of table b (index = key): first on Ensembl id without
    version, then, for genes unmatched on both sides, on symbol where the symbol is unique in each table.
    Returns a Series indexed by a's keys with b's key (NaN if none) and a Series with the match type."""
    bi = b[b.id_base.notna()]
    bid = pd.Series(bi.index, index=bi.id_base)
    bid = bid[~bid.index.duplicated(keep=False)]
    m = a.id_base.map(bid)
    how = pd.Series(np.where(m.notna(), "ensembl_id", "none"), index=a.index)
    used = set(m.dropna())
    ca = a.symbol.value_counts()
    cb = b.symbol.value_counts()
    bsym = b[b.symbol.isin(cb[cb == 1].index) & ~b.index.isin(used)]
    bsym = pd.Series(bsym.index, index=bsym.symbol)
    cand = m.isna() & a.symbol.isin(ca[ca == 1].index)
    alt = a.loc[cand, "symbol"].map(bsym)
    m.loc[cand] = alt
    how.loc[cand & m.notna()] = "symbol"
    return m, how


# ------------------------------------------------------------------ statistics
def bh(p):
    p = np.asarray(p, float)
    q = np.full(p.shape, np.nan)
    ok = np.isfinite(p)
    pv = p[ok]
    n = len(pv)
    if n == 0:
        return q
    o = np.argsort(pv)
    r = pv[o] * n / np.arange(1, n + 1)
    r = np.minimum.accumulate(r[::-1])[::-1]
    r = np.minimum(r, 1.0)
    out = np.empty(n)
    out[o] = r
    q[ok] = out
    return q


def tissue_design(tissue):
    t = pd.Categorical(tissue)
    Z = np.zeros((len(t), len(t.categories)))
    Z[np.arange(len(t)), t.codes] = 1.0
    return Z


class OLS:
    """Y (n x G) on indicator x plus covariates Z (n x k, includes the intercept or a full set of
    tissue dummies)."""

    def __init__(self, Y, Z):
        self.Y = np.asarray(Y, float)
        Q, R = np.linalg.qr(np.asarray(Z, float))
        d = np.abs(np.diag(R))
        keep = d > 1e-10 * d.max()
        self.Q = Q[:, keep]
        self.rank = int(keep.sum())
        self.n = self.Y.shape[0]
        self.Yr = self.Y - self.Q @ (self.Q.T @ self.Y)
        self.yy = (self.Yr ** 2).sum(0)
        self.df = self.n - self.rank - 1

    def resid_x(self, X):
        X = np.asarray(X, float)
        return X - self.Q @ (self.Q.T @ X)

    def fit(self, x):
        xr = self.resid_x(x)
        sxx = float(xr @ xr)
        beta = (xr @ self.Yr) / sxx
        rss = self.yy - beta ** 2 * sxx
        rss = np.where(rss > 1e-12 * np.maximum(self.yy, 1e-300), rss, np.nan)
        se = np.sqrt(rss / self.df / sxx)
        t = beta / se
        p = 2 * stats.t.sf(np.abs(t), self.df)
        return beta, se, t, p

    def fit_many(self, X):
        """X: n x B indicators (e.g. permutations). Returns beta, t, p as G x B."""
        xr = self.resid_x(X)
        sxx = (xr ** 2).sum(0)
        beta = (self.Yr.T @ xr) / sxx
        rss = self.yy[:, None] - beta ** 2 * sxx[None, :]
        rss = np.where(rss > 0, rss, np.nan)
        se = np.sqrt(rss / self.df / sxx[None, :])
        t = beta / se
        p = 2 * stats.t.sf(np.abs(t), self.df)
        return beta, t, p


def within_tissue_permutations(x, tissue, n, seed):
    """n permutations of x within tissue; tissues are visited in sorted order for each permutation."""
    rng = np.random.default_rng(seed)
    x = np.asarray(x, float)
    tissue = np.asarray(tissue)
    groups = [np.where(tissue == t)[0] for t in sorted(set(tissue))]
    X = np.empty((len(x), n))
    for b in range(n):
        xp = x.copy()
        for idx in groups:
            xp[idx] = x[idx][rng.permutation(len(idx))]
        X[:, b] = xp
    return X


# ------------------------------------------------------------------ analysis sets
def apply_tissue_rule(roster, min_each):
    """roster: one row per candidate line with columns tissue and y_low (0/1). Keeps a tissue only if it
    has at least min_each lines in each group."""
    ct = pd.crosstab(roster.tissue, roster.y_low)
    for v in (0, 1):
        if v not in ct.columns:
            ct[v] = 0
    keep_t = ct[(ct[0] >= min_each) & (ct[1] >= min_each)].index
    r = roster.copy()
    r["tissue_kept"] = r.tissue.isin(keep_t)
    r["included"] = r.tissue_kept
    r["exclusion_reason"] = np.where(r.included, "", f"tissue has < {min_each} line(s) in a group")
    tab = ct.rename(columns={0: "n_group0", 1: "n_group1"})[["n_group0", "n_group1"]].copy()
    tab["kept"] = tab.index.isin(keep_t)
    return r, tab.reset_index()


def fit_set(expr_log, expr_raw_ok, genes, roster, name, log):
    """Fit the per-gene model for one analysis set.
    expr_log: DataFrame genes x lines (log values); expr_raw_ok: DataFrame genes x lines of booleans
    (value >= 1 before the log). genes: annotation indexed like expr_log.
    roster: included lines with columns line_col (column in expr_log), tissue, y_low.
    Genes with a missing value in any line of the set (only possible in CMP, where Broad-sourced models
    lack some genes) are not fitted and not tested.
    Returns a dict with the OLS object, per-gene table (complete genes), indicator and tissue arrays."""
    cols = roster.line_col.tolist()
    X = expr_log.loc[:, cols]
    complete = X.notna().all(1)
    n_incomplete = int((~complete).sum())
    if n_incomplete:
        log(f"{name}: {n_incomplete} genes have a missing value in at least one line; not fitted")
    X = X[complete]
    genes = genes.loc[X.index]
    ok = expr_raw_ok.loc[X.index, cols]
    assert X.notna().all().all(), f"{name}: missing values"
    frac = ok.mean(1)
    tested = frac >= 0.20
    x = roster.y_low.values.astype(float)
    tis = roster.tissue.values
    Z = tissue_design(tis)
    ols = OLS(X.T.values, Z)
    with np.errstate(invalid="ignore", divide="ignore"):
        b, se, t, p = ols.fit(x)
    tab = genes.copy()
    tab["frac_lines_ge1"] = frac.values
    tab["tested"] = tested.values
    tab["mean_log_group0"] = X.loc[:, roster.y_low.values == 0].mean(1).values
    tab["mean_log_group1"] = X.loc[:, roster.y_low.values == 1].mean(1).values
    tab["effect"] = b
    tab["se"] = se
    tab["t"] = t
    tab["p"] = p
    tab["n_group0"] = int((x == 0).sum())
    tab["n_group1"] = int((x == 1).sum())
    tab["in_family"] = tab.tested & tab.in_family_if_tested
    tab["q"] = np.nan
    fam = tab.in_family.values
    tab.loc[fam, "q"] = bh(tab.loc[fam, "p"].values)
    log(f"{name}: lines {len(cols)} (group0 {int((x == 0).sum())}, group1 {int((x == 1).sum())}), "
        f"tissues {len(set(tis))}, df {ols.df}, genes tested {int(tested.sum())}, family {int(fam.sum())}, "
        f"q<0.05 {int((tab.q < 0.05).sum())}")
    return {"ols": ols, "tab": tab, "x": x, "tissue": tis, "roster": roster, "name": name,
            "fam_mask": fam, "expr": X, "n_incomplete_genes": n_incomplete}


def perm_family_counts(res, n, seed):
    """Permute the label within tissue n times; BH over the family genes; count q < 0.05.
    Also returns the permuted effects for all genes (G x n)."""
    Xp = within_tissue_permutations(res["x"], res["tissue"], n, seed)
    with np.errstate(invalid="ignore", divide="ignore"):
        beta, t, p = res["ols"].fit_many(Xp)
    fam = res["fam_mask"]
    counts = np.array([int((bh(p[fam, j]) < 0.05).sum()) for j in range(n)])
    return counts, beta, t, p, Xp


def statsmodels_check(name, expr, x, tissue, genes, eff, t, p, extra=None):
    """Compare vectorised effect, t and p with statsmodels OLS (intercept, indicator, tissue dummies with
    the first level dropped, optional extra covariate) for the given gene keys."""
    import statsmodels.api as sm
    D = pd.get_dummies(pd.Categorical(tissue), drop_first=True).astype(float).values
    design = np.column_stack([np.ones(len(x)), x, D] + ([extra] if extra is not None else []))
    rows = []
    for g in genes:
        fit = sm.OLS(expr.loc[g].values.astype(float), design).fit()
        rows.append({"analysis": name, "gene": g,
                     "effect_vectorised": float(eff[g]), "effect_statsmodels": float(fit.params[1]),
                     "t_vectorised": float(t[g]), "t_statsmodels": float(fit.tvalues[1]),
                     "p_vectorised": float(p[g]), "p_statsmodels": float(fit.pvalues[1]),
                     "abs_diff_effect": abs(float(eff[g]) - float(fit.params[1])),
                     "abs_diff_t": abs(float(t[g]) - float(fit.tvalues[1])),
                     "abs_diff_p": abs(float(p[g]) - float(fit.pvalues[1]))})
    return rows
