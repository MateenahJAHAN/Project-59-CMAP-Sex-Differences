#!/usr/bin/env python3
"""E1: per-cell loss-of-Y calls in cells of known Y status (Tahoe-100M vehicle cells).

Carries out plans/PLAN_E1_percell_Y_calls.md, outcomes M1 to M8. The six-line checks (TMSB4Y, M9) are in
e1_six_lines.py. Reads only local tables; writes TSV and JSON under --out.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks
from scipy.stats import gaussian_kde, spearmanr
from sklearn.ensemble import RandomForestClassifier

SEED = 20261127
Y8 = ["RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY", "ZFY", "USP9Y", "NLGN4Y"]
EDGES = [0, 1000, 2000, 4000, 8000, np.inf]
BIN_NAMES = ["<1,000", "1,000-1,999", "2,000-3,999", "4,000-7,999", ">=8,000"]
PUBLISHED_CONSTANT = 0.093194
PLAN_PRESENT = ["A-172", "A-427", "A549", "C32", "CHP-212", "H4", "HepG2/C3A", "J82", "LoVo", "NCI-H460", "NCI-H661",
                "SK-MEL-2", "SNU-1", "SNU-423", "SW 1088", "hTERT-HPNE"]
PLAN_OUTSIDE = ["NCI-H596", "NCI-H2122", "HCT15", "COLO 205", "CFPAC-1", "NCI-H2030"]
EXPECTED_SHA = {"cells": "60ec6da0f9ffc34d5088358aa61f5c3067ee73090cc98ed435fa15cf71e31483",
                "states": "dc98d7895f698271cbe27d4371a81e8d8ab48fa81d87b450b87651d07c04bc22"}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 22), b""):
            h.update(block)
    return h.hexdigest()


def score_from_counts(counts, total):
    """Sum over genes of log(1 + counts per 10,000 UMIs)."""
    return np.log1p(counts / total[:, None] * 1e4).sum(axis=1)


def valley_threshold(values, sigma=2.0, points=1024):
    """Reference recipe: Gaussian KDE, light smoothing, valley between the two tallest modes.
    Modes include a maximum at either end of the grid, which find_peaks alone does not report."""
    grid = np.linspace(values.min(), values.max(), points)
    dens = gaussian_kde(values)(grid)
    smooth = gaussian_filter1d(dens, sigma)
    padded = np.concatenate([[-np.inf], smooth, [-np.inf]])
    modes = find_peaks(padded)[0] - 1
    valleys = find_peaks(-smooth)[0]
    out = {"grid": grid, "density": dens, "smoothed": smooth,
           "modes": [(float(grid[i]), float(smooth[i])) for i in modes],
           "valleys": [(float(grid[i]), float(smooth[i])) for i in valleys]}
    if len(modes) < 2:
        out["threshold"] = None
        return out
    top = sorted(sorted(modes, key=lambda i: -smooth[i])[:2])
    between = [i for i in valleys if top[0] < i < top[1]]
    out["two_tallest_modes"] = [float(grid[top[0]]), float(grid[top[1]])]
    out["threshold"] = float(grid[min(between, key=lambda i: smooth[i])]) if between else None
    return out


def pair_auc(pos_sorted_unused, pos, neg_sorted):
    """P(pos > neg) + 0.5 P(tie) for one pair of lines; neg_sorted is sorted ascending."""
    if len(pos) == 0 or len(neg_sorted) == 0:
        return np.nan
    less = np.searchsorted(neg_sorted, pos, side="left")
    leq = np.searchsorted(neg_sorted, pos, side="right")
    return float((less + 0.5 * (leq - less)).sum() / (len(pos) * len(neg_sorted)))


def auc_matrix(score, line_code, pos_codes, neg_codes, keep=None):
    """Pairwise AUC and cell counts for every Y-present line against every Y-absent line."""
    sel = np.ones(len(score), bool) if keep is None else keep
    pos = [score[sel & (line_code == c)] for c in pos_codes]
    neg = [np.sort(score[sel & (line_code == c)]) for c in neg_codes]
    U = np.array([[pair_auc(None, p, n) for n in neg] for p in pos])
    return U, np.array([len(p) for p in pos]), np.array([len(n) for n in neg])


def pooled(U, npos, nneg, wi=None, wj=None):
    wi = np.ones(len(npos)) if wi is None else wi
    wj = np.ones(len(nneg)) if wj is None else wj
    a, b = npos * wi, nneg * wj
    ok = ~np.isnan(U)
    w = np.outer(a, b) * ok
    return float((np.nan_to_num(U) * w).sum() / w.sum()) if w.sum() > 0 else np.nan


def line_bootstrap(U, npos, nneg, draws, rng):
    vals = []
    for _ in range(draws):
        wi = np.bincount(rng.integers(0, len(npos), len(npos)), minlength=len(npos))
        wj = np.bincount(rng.integers(0, len(nneg), len(nneg)), minlength=len(nneg))
        vals.append(pooled(U, npos, nneg, wi, wj))
    return [float(np.nanpercentile(vals, 2.5)), float(np.nanpercentile(vals, 97.5))]


def summary(values):
    v = np.asarray(values, float)
    return {"n_lines": int(len(v)), "median": float(np.median(v)), "min": float(v.min()), "max": float(v.max())}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cells", type=Path, required=True)
    ap.add_argument("--states", type=Path, required=True)
    ap.add_argument("--str-table", type=Path, required=True)
    ap.add_argument("--bulk-patterns", type=Path, required=True)
    ap.add_argument("--emerald", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)
    res = {"plan_sha256_expected_in": "plan/PLAN_E1.sha256", "seed": SEED, "deviations": []}

    # ---- inputs and checks
    got = {"cells": sha256(a.cells), "states": sha256(a.states)}
    assert got == EXPECTED_SHA, got
    cells = pd.read_parquet(a.cells, columns=["cell_name", "cell_line_id", "plate", "total_umi"] + Y8)
    assert len(cells) == 2205786
    states = pd.read_csv(a.states, sep="\t")
    strt = pd.read_csv(a.str_table, sep="\t")
    strt = strt[strt.in_tahoe == True][["accession", "amelogenin_class"]].rename(columns={"accession": "cellosaurus_id"})  # noqa: E712
    lines = states.merge(strt, on="cellosaurus_id", how="left", validate="one_to_one")
    n_by_line = cells.groupby("cell_name").size()
    assert (lines.set_index("cell_name").n_vehicle_cells_before_filter == n_by_line.reindex(lines.cell_name).values).all()
    res["input_checks"] = {"cells_rows": int(len(cells)), "lines": int(len(lines)), "sha256": got,
                           "per_line_cell_counts_match_part_A": True}

    # ---- reference classes by rule
    high = lines.confidence == "high"
    present = lines[lines.y_high & lines.yp_high & lines.yq_high & high & (lines.amelogenin_class == "X,Y")].cell_name.tolist()
    absent = lines[~lines.y_high & ~lines.yp_high & ~lines.yq_high & high & (lines.amelogenin_class == "X only")].cell_name.tolist()
    outside = sorted(set(lines.cell_name) - set(present) - set(absent))
    assert sorted(present) == sorted(PLAN_PRESENT) and len(absent) == 28 and sorted(outside) == sorted(PLAN_OUTSIDE)
    primary = [x for x in present if x != "A549"]
    cls = {n: ("Y-present" if n in primary else "A549" if n == "A549" else "Y-absent" if n in absent else "outside")
           for n in lines.cell_name}
    lines["reference_class"] = lines.cell_name.map(cls)
    res["reference_classes"] = {"Y-present_primary": sorted(primary), "A549": ["A549"], "Y-absent": sorted(absent),
                                "outside": outside}

    # ---- score
    counts = cells[Y8].to_numpy(np.float64)
    total = cells.total_umi.to_numpy(np.float64)
    y_sum = counts.sum(axis=1)
    per_gene = np.log1p(counts / total[:, None] * 1e4)
    score = per_gene.sum(axis=1)
    name = cells.cell_name.to_numpy()
    cats = {n: i for i, n in enumerate(sorted(lines.cell_name))}
    code = np.fromiter((cats[n] for n in name), dtype=np.int16, count=len(name))
    in_primary = np.isin(code, [cats[n] for n in primary])
    in_absent = np.isin(code, [cats[n] for n in absent])

    # ---- R2: valley rule; training cells are a random 70% of the primary Y-present cells
    idx = np.flatnonzero(in_primary)
    perm = rng.permutation(idx)
    n_train = int(round(0.7 * len(idx)))
    train, test = perm[:n_train], perm[n_train:]
    v = valley_threshold(score[train])
    thr = v["threshold"]
    assert thr is not None
    pd.DataFrame({"score": v["grid"], "density": v["density"], "smoothed": v["smoothed"]}).to_csv(
        a.out / "e1_kde_training.tsv", sep="\t", index=False, float_format="%.8g")
    res["R2"] = {"threshold": thr, "modes": v["modes"], "valleys": v["valleys"], "two_tallest_modes": v["two_tallest_modes"],
                 "n_training_cells": int(len(train)), "n_held_out_cells": int(len(test)),
                 "sensitivity_sigma": {str(s): valley_threshold(score[train], s)["threshold"] for s in (1, 2, 3, 4, 5)},
                 "threshold_all_primary_cells": valley_threshold(score[idx])["threshold"]}
    male = np.isin(code, [cats[n] for n in lines[lines.annotation == "Male"].cell_name])
    midx = rng.permutation(np.flatnonzero(male))
    vm = valley_threshold(score[midx[:int(round(0.7 * len(midx)))]])
    res["R2"]["threshold_trained_on_all_male_labelled"] = vm["threshold"]
    res["R2"]["modes_trained_on_all_male_labelled"] = vm["modes"]
    pd.DataFrame({"score": vm["grid"], "density": vm["density"], "smoothed": vm["smoothed"]}).to_csv(
        a.out / "e1_kde_training_all_male.tsv", sep="\t", index=False, float_format="%.8g")

    loy = {"R2": score < thr, "R1": y_sum == 0, "R0": score < PUBLISHED_CONSTANT}
    if vm["threshold"] is not None:
        loy["R2_male_trained"] = score < vm["threshold"]
    res["rules_differ_cells"] = {f"{x}_vs_{y}": int((loy[x] != loy[y]).sum())
                                 for x, y in (("R0", "R1"), ("R0", "R2"), ("R1", "R2"))}
    one_umi = (y_sum == 1)
    res["R2"]["cells_with_exactly_one_Y_UMI"] = int(one_umi.sum())
    res["R2"]["of_those_called_LOY_by_R2"] = int((one_umi & loy["R2"]).sum())
    res["R2"]["depth_above_which_one_UMI_scores_below_threshold"] = float(1e4 / np.expm1(thr))

    # ---- random forest on R2 labels, as in the reference paper (M6)
    fit = train[:400000]
    held = test[:200000]
    rf = RandomForestClassifier(random_state=SEED, n_jobs=-1)
    rf.fit(per_gene[fit], loy["R2"][fit])
    acc = float((rf.predict(per_gene[held]) == loy["R2"][held]).mean())
    loy["RF"] = np.concatenate([rf.predict(per_gene[i:i + 500000]) for i in range(0, len(score), 500000)]).astype(bool)
    res["M6_random_forest"] = {"n_fit": int(len(fit)), "n_test": int(len(held)), "test_accuracy_against_R2_labels": acc,
                               "share_LOY_label_in_fit": float(loy["R2"][fit].mean()),
                               "cells_where_RF_differs_from_R2_all": int((loy["RF"] != loy["R2"]).sum())}

    # ---- M1, M2, M8: per-line ratios, with plate ranges
    cells["depth_bin"] = pd.cut(cells.total_umi, EDGES, right=False, labels=BIN_NAMES)
    for k, m in loy.items():
        cells["loy_" + k] = m
    rules = list(loy)
    per_line = cells.groupby("cell_name")[["loy_" + k for k in rules]].mean()
    per_plate = cells.groupby(["cell_name", "plate"])["loy_R2"].agg(["mean", "size"]).reset_index()
    per_plate.assign(reference_class=per_plate.cell_name.map(cls)).rename(columns={"mean": "loy_R2", "size": "n_cells"}).to_csv(
        a.out / "e1_line_plate.tsv", sep="\t", index=False, float_format="%.6g")
    per_plate = per_plate[per_plate["size"] >= 50]
    rng_plate = per_plate.groupby("cell_name")["mean"].agg(plate_min="min", plate_max="max", plates_used="size")
    pooled_rate = cells.assign(y=y_sum).groupby("cell_name")[["y", "total_umi"]].sum()
    tab = (lines[["cell_name", "cellosaurus_id", "organ", "annotation", "state", "arm_state", "confidence",
                  "amelogenin_class", "reference_class", "y_score"]]
           .merge(n_by_line.rename("n_cells"), left_on="cell_name", right_index=True)
           .merge(cells.groupby("cell_name").total_umi.median().rename("median_umi"), left_on="cell_name", right_index=True)
           .merge((pooled_rate.y / pooled_rate.total_umi * 1e3).rename("y_umi_per_1000"), left_on="cell_name", right_index=True)
           .merge(per_line, left_on="cell_name", right_index=True)
           .merge(rng_plate, left_on="cell_name", right_index=True, how="left"))
    assert len(tab) == 50
    tab.sort_values(["reference_class", "loy_R2"]).to_csv(a.out / "e1_lines.tsv", sep="\t", index=False, float_format="%.6g")
    t = tab.set_index("cell_name")
    res["M1_apparent_LOY_ratio_in_Y_present_lines"] = {k: summary(t.loc[primary, "loy_" + k]) for k in rules}
    res["M2_share_called_WTY_in_Y_absent_lines"] = {k: summary(1 - t.loc[absent, "loy_" + k]) for k in rules}
    res["M8_A549_and_outside"] = {n: {k: float(t.loc[n, "loy_" + k]) for k in rules} for n in ["A549"] + outside}

    # ---- M3: depth bins with the Poisson expectation of no Y UMI under homogeneous expression
    rate = (pooled_rate.y / pooled_rate.total_umi)
    cells["exp_zero"] = np.exp(-cells.cell_name.map(rate).to_numpy() * total)
    g = cells.groupby(["cell_name", "depth_bin"], observed=True)
    bins = g.agg(n_cells=("loy_R2", "size"), loy_R2=("loy_R2", "mean"), loy_R1=("loy_R1", "mean"), loy_R0=("loy_R0", "mean"),
                 loy_RF=("loy_RF", "mean"), expected_zero_poisson=("exp_zero", "mean"),
                 median_umi=("total_umi", "median")).reset_index()
    bins["reference_class"] = bins.cell_name.map(cls)
    bins["usable"] = bins.n_cells >= 100
    bins.to_csv(a.out / "e1_depth_bins.tsv", sep="\t", index=False, float_format="%.6g")
    ub = bins[bins.usable]
    res["M3_depth_bins"] = {}
    for b in BIN_NAMES:
        p = ub[(ub.depth_bin == b) & (ub.reference_class == "Y-present")]
        n = ub[(ub.depth_bin == b) & (ub.reference_class == "Y-absent")]
        res["M3_depth_bins"][b] = {
            "Y-present_LOY_ratio_R2": summary(p.loy_R2) if len(p) else None,
            "Y-present_LOY_ratio_R1": summary(p.loy_R1) if len(p) else None,
            "Y-present_expected_zero_poisson": summary(p.expected_zero_poisson) if len(p) else None,
            "Y-absent_WTY_share_R2": summary(1 - n.loy_R2) if len(n) else None}

    # ---- M4: thinning the same deep cells
    rows = []
    deep_all = total >= 8000
    for n in present:
        sel = np.flatnonzero(deep_all & (code == cats[n]))
        if len(sel) < 200:
            continue
        c, d = counts[sel].astype(np.int64), total[sel].astype(np.int64)
        rows.append({"cell_name": n, "target_depth": "full", "replicate": -1, "n_cells": len(sel),
                     "median_depth": float(np.median(d)), "loy_R1": float((c.sum(1) == 0).mean()),
                     "loy_R2": float((score[sel] < thr).mean())})
        for target in (500, 1000, 2000, 4000):
            p = target / d
            for r in range(20):
                g2 = np.random.default_rng(SEED + r + 1000 * target)
                yt = g2.binomial(c, p[:, None])
                rest = g2.binomial(d - c.sum(1), p)
                tot = yt.sum(1) + rest
                ok = tot > 0
                s = np.where(ok, np.log1p(yt / np.maximum(tot, 1)[:, None] * 1e4).sum(1), 0.0)
                rows.append({"cell_name": n, "target_depth": str(target), "replicate": r, "n_cells": len(sel),
                             "median_depth": float(np.median(tot)), "loy_R1": float((yt.sum(1) == 0).mean()),
                             "loy_R2": float((s < thr).mean())})
    thin = pd.DataFrame(rows)
    thin.to_csv(a.out / "e1_thinning_replicates.tsv", sep="\t", index=False, float_format="%.6g")
    tsum = (thin.groupby(["cell_name", "target_depth"]).agg(n_cells=("n_cells", "first"), loy_R1=("loy_R1", "mean"),
            loy_R1_min=("loy_R1", "min"), loy_R1_max=("loy_R1", "max"), loy_R2=("loy_R2", "mean"),
            loy_R2_min=("loy_R2", "min"), loy_R2_max=("loy_R2", "max")).reset_index())
    tsum["reference_class"] = tsum.cell_name.map(cls)
    tsum.to_csv(a.out / "e1_thinning.tsv", sep="\t", index=False, float_format="%.6g")
    res["M4_thinning"] = {"lines_with_200_deep_cells": sorted(tsum.cell_name.unique().tolist())}
    for target in ("full", "4000", "2000", "1000", "500"):
        p = tsum[(tsum.target_depth == target) & (tsum.reference_class == "Y-present")]
        res["M4_thinning"][target] = {"R1": summary(p.loy_R1), "R2": summary(p.loy_R2)} if len(p) else None

    # ---- M5: per-cell discrimination, overall and by depth, with a line bootstrap
    pc, nc = [cats[n] for n in primary], [cats[n] for n in absent]
    res["M5_auc"] = {}
    roc_rows = []
    binidx = np.digitize(total, EDGES[1:-1])
    for label, keep in [("all", None)] + [(b, binidx == i) for i, b in enumerate(BIN_NAMES)]:
        U, npos, nneg = auc_matrix(score, code, pc, nc, keep)
        k = np.ones(len(score), bool) if keep is None else keep
        sens = float((~loy["R2"][k & in_primary]).mean()) if (k & in_primary).any() else None
        spec = float((loy["R2"][k & in_absent]).mean()) if (k & in_absent).any() else None
        res["M5_auc"][label] = {"auc_pooled_cells": pooled(U, npos, nneg), "line_bootstrap_95": line_bootstrap(U, npos, nneg, 2000, np.random.default_rng(SEED)),
                                "auc_mean_over_line_pairs": float(np.nanmean(U)), "n_present_cells": int(npos.sum()),
                                "n_absent_cells": int(nneg.sum()), "R2_share_of_Y_present_cells_called_WTY": sens,
                                "R2_share_of_Y_absent_cells_called_LOY": spec}
        # ROC curve for plotting: thresholds on the pooled score
        sp, sn = np.sort(score[k & in_primary]), np.sort(score[k & in_absent])
        if len(sp) and len(sn):
            ths = np.unique(np.concatenate([[0.0, thr, PUBLISHED_CONSTANT], np.quantile(np.concatenate([sp, sn]), np.linspace(0, 1, 400))]))
            for th in ths:
                roc_rows.append({"subset": label, "threshold": th, "tpr": 1 - np.searchsorted(sp, th, "left") / len(sp),
                                 "fpr": 1 - np.searchsorted(sn, th, "left") / len(sn)})
    pd.DataFrame(roc_rows).to_csv(a.out / "e1_roc.tsv", sep="\t", index=False, float_format="%.6g")

    # ---- M7: agreement at the level of lines
    def rank_auc(x, y):  # P(x_pos > x_neg) with ties one half
        x, y = np.asarray(x, float), np.asarray(y, bool)
        d = x[y][:, None] - x[~y][None, :]
        return float(((d > 0) + 0.5 * (d == 0)).mean())
    rho = spearmanr(t.loy_R2, t.y_score)
    amel = t.amelogenin_class.isin(["X,Y", "X only"])
    bulk = pd.read_csv(a.bulk_patterns, sep="\t").set_index("cell_name").reindex(t.index)
    hasb = bulk.bulk_pattern.notna()
    em = pd.read_csv(a.emerald, sep="\t")
    em = em[["cellosaurus_id", "y_score"]].rename(columns={"y_score": "emerald_y"}) if "cellosaurus_id" in em else None
    res["M7_line_level"] = {
        "spearman_LOY_ratio_vs_Tahoe_y_score": {"rho": float(rho.statistic), "n": int(len(t))},
        "auc_LOY_ratio_absent_vs_present_AMELY": {"auc": rank_auc(t.loy_R2[amel], (t.amelogenin_class[amel] == "X only")),
                                                   "n_XY": int((t.amelogenin_class == "X,Y").sum()), "n_X_only": int((t.amelogenin_class == "X only").sum())},
        "auc_LOY_ratio_external_bulk_no_Y_vs_Y": {"auc": rank_auc(t.loy_R2[hasb], ~bulk.bulk_pattern[hasb].isin(["Y only", "both"])),
                                                   "n_bulk_Y": int(bulk.bulk_pattern[hasb].isin(["Y only", "both"]).sum()),
                                                   "n_bulk_no_Y": int((~bulk.bulk_pattern[hasb].isin(["Y only", "both"])).sum())}}
    res["deviations"].append("M7: the published Part A tables give the external bulk RNA-seq call but not its score, so the "
                             "line-level comparison with bulk RNA-seq is an AUC against the bulk call.")
    if em is not None:
        j = tab.merge(em, on="cellosaurus_id")
        r2 = spearmanr(j.loy_R2, j.emerald_y)
        res["M7_line_level"]["spearman_LOY_ratio_vs_EmeraldBay_y_score_added"] = {"rho": float(r2.statistic), "n": int(len(j))}
        res["deviations"].append("M7: Spearman correlation with the EmeraldBay Y score (another culture and atlas) was added.")
    res["deviations"].append("M5: the mean AUC over line pairs (each pair of lines weighted equally) is reported beside the pooled-cell AUC; added.")
    res["deviations"].append("Per-plate ranges use plates with at least 50 cells of the line.")

    (a.out / "e1_summary.json").write_text(json.dumps(res, indent=1) + "\n")
    print(json.dumps({k: res[k] for k in ("R2", "rules_differ_cells", "M6_random_forest", "M1_apparent_LOY_ratio_in_Y_present_lines",
                                           "M2_share_called_WTY_in_Y_absent_lines", "M8_A549_and_outside", "M4_thinning", "M7_line_level")}, indent=1))
    print(json.dumps(res["M5_auc"], indent=1))


if __name__ == "__main__":
    main()
