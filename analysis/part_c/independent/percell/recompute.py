#!/usr/bin/env python
"""Independent second implementation of parts of PLAN_E1_percell_Y_calls.md.

Written from the frozen plan only, without sight of the first implementation's
code or results. Recomputes (8-gene version): reference classes of lines, the
per-cell score, the R2 valley threshold, M1 and M2 under R2 / R1 / R0, the
pairwise disagreement of the three rules, the overall and per-depth-bin M5 AUC,
and the per-line cell counts.

Run:  python -I recompute.py --cells WORK/tahoe/dmso/cells_markers.parquet --readme TABLE \
          --states partA_local_states.tsv --amelogenin figure3_supp_table_amelogenin_by_line.tsv --out DIR
Writes independent_results.json into --out. Reads inputs only. --readme is the Markdown note with the
table "## DMSO cells per line" that the original run compared the per-line cell counts with.
"""
import hashlib
import json
import platform
import re
import time
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
import sklearn
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks
from scipy.stats import gaussian_kde, rankdata
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import train_test_split

HERE = Path(__file__).resolve().parent
CELLS = README = STATES = AMEL = OUT = None  # set from the command line below
PLAN = HERE.parents[1] / "plans" / "PLAN_E1_percell_Y_calls.md"
PLAN_SHA_FILE = HERE.parents[1] / "plans" / "PLAN_E1.sha256"

SEED = 20261127
Y8 = ["RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY", "ZFY", "USP9Y", "NLGN4Y"]
R0_THRESHOLD = 0.093194
N_GRID = 1024
SIGMA_PRIMARY = 2
TRAIN_FRAC = 0.7
EXPECTED_ROWS = 2_205_786
# sha256 fragments quoted in the plan (first 8 ... last 4 hex digits)
PLAN_SHA = {"cells": ("60ec6da0", "1483"), "states": ("dc98d789", "bc22")}

# Names as written in the plan. Used ONLY to compare with the lists derived
# from the tables by rule; never used to select cells.
PLAN_Y_PRESENT_16 = [
    "A-172", "A-427", "A549", "C32", "CHP-212", "H4", "HepG2/C3A", "J82", "LoVo",
    "NCI-H460", "NCI-H661", "SK-MEL-2", "SNU-1", "SNU-423", "SW 1088", "hTERT-HPNE",
]
PLAN_OUTSIDE_6 = ["NCI-H596", "NCI-H2122", "HCT15", "COLO 205", "CFPAC-1", "NCI-H2030"]
PLAN_Y_ABSENT_COUNTS = {"total": 28, "male_labelled_excl_A498": 11, "female_labelled": 15}

DEPTH_BINS = [
    ("lt1000", 0, 1000),
    ("1000_1999", 1000, 2000),
    ("2000_3999", 2000, 4000),
    ("4000_7999", 4000, 8000),
    ("ge8000", 8000, np.inf),
]


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


# --------------------------------------------------------------------------
# Reference classes
# --------------------------------------------------------------------------
def derive_classes():
    st = pd.read_csv(STATES, sep="\t")
    am = pd.read_csv(AMEL, sep="\t")
    assert len(st) == 50 and st.cell_name.is_unique and st.cellosaurus_id.is_unique
    assert am.accession.is_unique
    for c in ("y_high", "yp_high", "yq_high"):
        assert st[c].dtype == bool, (c, st[c].dtype)
    m = st.merge(
        am[["accession", "amelogenin_class", "in_tahoe"]],
        left_on="cellosaurus_id", right_on="accession", how="left", validate="one_to_one",
    )
    assert m.amelogenin_class.notna().all(), "a Tahoe line has no STR row"
    assert bool(m.in_tahoe.all()), "a Tahoe line is not flagged in_tahoe in the STR table"
    assert int(am.in_tahoe.sum()) == 50

    hi_conf = m.confidence.eq("high")
    present = m.y_high & m.yp_high & m.yq_high & hi_conf & m.amelogenin_class.eq("X,Y")
    absent = (~m.y_high) & (~m.yp_high) & (~m.yq_high) & hi_conf & m.amelogenin_class.eq("X only")
    assert not (present & absent).any()
    # does the STR criterion change membership, given the expression criteria?
    present_no_str = m.y_high & m.yp_high & m.yq_high & hi_conf
    absent_no_str = (~m.y_high) & (~m.yp_high) & (~m.yq_high) & hi_conf
    str_changes = {
        "lines_dropped_from_y_present_by_STR_alone": sorted(m.loc[present_no_str & ~present, "cell_name"]),
        "lines_dropped_from_y_absent_by_STR_alone": sorted(m.loc[absent_no_str & ~absent, "cell_name"]),
    }
    m["ref_class"] = np.where(present, "y_present", np.where(absent, "y_absent", "outside"))

    y_present_16 = sorted(m.loc[present, "cell_name"])
    y_present_15 = [x for x in y_present_16 if x != "A549"]
    y_absent = sorted(m.loc[absent, "cell_name"])
    outside = sorted(m.loc[~present & ~absent, "cell_name"])

    ab = m[absent]
    absent_by_label = {k: sorted(v) for k, v in ab.groupby("annotation").cell_name}
    male_excl_a498 = [x for x in absent_by_label.get("Male", []) if x != "A498"]

    out_rows = m[~present & ~absent]
    outside_detail = {
        r.cell_name: {
            "confidence": r.confidence,
            "y_high": bool(r.y_high), "yp_high": bool(r.yp_high), "yq_high": bool(r.yq_high),
            "n_arm_scores_high": int(r.yp_high) + int(r.yq_high),
            "amelogenin_class": r.amelogenin_class, "annotation": r.annotation,
        }
        for r in out_rows.itertuples()
    }

    check = {
        "y_present_16_equals_plan": y_present_16 == sorted(PLAN_Y_PRESENT_16),
        "y_present_only_in_derived": sorted(set(y_present_16) - set(PLAN_Y_PRESENT_16)),
        "y_present_only_in_plan": sorted(set(PLAN_Y_PRESENT_16) - set(y_present_16)),
        "a549_in_derived_y_present": "A549" in y_present_16,
        "n_y_present_primary": len(y_present_15),
        "n_y_absent": len(y_absent),
        "y_absent_n_equals_plan": len(y_absent) == PLAN_Y_ABSENT_COUNTS["total"],
        "y_absent_n_male_labelled_excl_A498": len(male_excl_a498),
        "y_absent_n_female_labelled": len(absent_by_label.get("Female", [])),
        "y_absent_composition_equals_plan": (
            len(male_excl_a498) == PLAN_Y_ABSENT_COUNTS["male_labelled_excl_A498"]
            and len(absent_by_label.get("Female", [])) == PLAN_Y_ABSENT_COUNTS["female_labelled"]
            and "A498" in y_absent and "RKO" in y_absent
        ),
        "a498_annotation": m.loc[m.cell_name.eq("A498"), "annotation"].item(),
        "rko_annotation": m.loc[m.cell_name.eq("RKO"), "annotation"].item(),
        "outside_6_equals_plan": outside == sorted(PLAN_OUTSIDE_6),
        "outside_only_in_derived": sorted(set(outside) - set(PLAN_OUTSIDE_6)),
        "outside_only_in_plan": sorted(set(PLAN_OUTSIDE_6) - set(outside)),
        "n_male_labelled_lines_all_50": int(m.annotation.eq("Male").sum()),
    }
    classes = {
        "rule_y_present": "y_high & yp_high & yq_high & confidence=='high' & amelogenin_class=='X,Y'",
        "rule_y_absent": "~y_high & ~yp_high & ~yq_high & confidence=='high' & amelogenin_class=='X only'",
        "y_present_16": y_present_16,
        "y_present_primary_15": y_present_15,
        "y_absent_28": y_absent,
        "y_absent_by_donor_label": absent_by_label,
        "outside_6": outside,
        "outside_detail": outside_detail,
        "effect_of_STR_criterion": str_changes,
        "check_against_plan": check,
    }
    return m, classes


# --------------------------------------------------------------------------
# Valley rule
# --------------------------------------------------------------------------
def kde_on_grid(train_scores):
    """gaussian_kde (default = Scott bandwidth) on 1,024 points from min to max."""
    s = np.asarray(train_scores, dtype=np.float64)
    kde = gaussian_kde(s)
    grid = np.linspace(s.min(), s.max(), N_GRID)
    dens = kde(grid)
    info = {
        "n_train": int(s.size),
        "train_score_min": float(s.min()),
        "train_score_max": float(s.max()),
        "grid_step": float(grid[1] - grid[0]),
        "kde_scott_factor": float(kde.factor),
        "kde_bandwidth_sd": float(np.sqrt(kde.covariance[0, 0])),
        "train_share_score_zero": float((s == 0).mean()),
    }
    return grid, dens, info


def analyse_density(grid, dens, sigma):
    """Modes, valleys and the valley threshold under two readings of 'modes'.

    Reading A (used as primary here): a mode is any local maximum of the smoothed
    density on the grid, including a maximum at either end of the grid.
    Reading B: modes are only what scipy.signal.find_peaks returns on the
    smoothed density (find_peaks never returns the first or last grid point).
    Valleys are always find_peaks(-smoothed density), as the plan states.
    """
    sm = gaussian_filter1d(dens, sigma=sigma)  # defaults: mode='reflect', truncate=4.0
    valleys = find_peaks(-sm)[0]
    interior = find_peaks(sm)[0]
    boundary = []
    if sm[0] > sm[1]:
        boundary.append(0)
    if sm[-1] > sm[-2]:
        boundary.append(len(sm) - 1)
    modes_a = np.array(sorted(set(interior.tolist()) | set(boundary)), dtype=int)

    def pick(modes):
        if len(modes) < 2:
            return None, None, None
        order = modes[np.argsort(-sm[modes], kind="stable")]
        lo, hi = sorted(order[:2].tolist())
        between = valleys[(valleys > lo) & (valleys < hi)]
        if len(between) == 0:
            return [lo, hi], None, None
        v = int(between[np.argmin(sm[between])])
        return [lo, hi], v, float(grid[v])

    two_a, v_a, thr_a = pick(modes_a)
    two_b, v_b, thr_b = pick(interior)

    def rows(idx, flag_boundary=False):
        out = []
        for i in idx:
            r = {"grid_index": int(i), "x": float(grid[i]), "density_smoothed": float(sm[i])}
            if flag_boundary:
                r["at_grid_boundary"] = bool(i in boundary)
                r["returned_by_find_peaks"] = bool(i in set(interior.tolist()))
            out.append(r)
        return out

    def two(idx):
        return None if idx is None else rows(idx)

    return {
        "sigma_grid_points": sigma,
        "argmax_smoothed_density_grid_index": int(np.argmax(sm)),
        "modes_all_local_maxima_incl_boundary": rows(modes_a, flag_boundary=True),
        "valleys_find_peaks_on_negative_density": rows(valleys),
        "readingA_modes_incl_boundary": {
            "two_tallest_modes": two(two_a),
            "valley_grid_index": v_a,
            "threshold": thr_a,
            "density_at_valley": None if v_a is None else float(sm[v_a]),
        },
        "readingB_modes_find_peaks_only": {
            "two_tallest_modes": two(two_b),
            "valley_grid_index": v_b,
            "threshold": thr_b,
            "density_at_valley": None if v_b is None else float(sm[v_b]),
        },
    }


def fit_valley(train_scores, sigmas=(SIGMA_PRIMARY,)):
    grid, dens, info = kde_on_grid(train_scores)
    res = dict(info)
    res["by_sigma"] = {str(s): analyse_density(grid, dens, s) for s in sigmas}
    return res


def thr(fit, reading="A", sigma=SIGMA_PRIMARY):
    key = "readingA_modes_incl_boundary" if reading == "A" else "readingB_modes_find_peaks_only"
    return fit["by_sigma"][str(sigma)][key]["threshold"]


# --------------------------------------------------------------------------
# Summaries
# --------------------------------------------------------------------------
def summarise(per_line):
    names = list(per_line)
    v = np.array([per_line[n] for n in names], dtype=float)
    return {
        "n_lines": len(names),
        "median": float(np.median(v)),
        "min": float(v.min()),
        "max": float(v.max()),
        "min_line": names[int(v.argmin())],
        "max_line": names[int(v.argmax())],
    }


def auc_ties_half(score_pos, score_neg):
    """P(pos > neg) + 0.5 P(pos == neg), from average ranks (Mann-Whitney U)."""
    n1, n0 = len(score_pos), len(score_neg)
    if n1 == 0 or n0 == 0:
        return None
    r = rankdata(np.concatenate([score_pos, score_neg]), method="average")
    u = r[:n1].sum() - n1 * (n1 + 1) / 2.0
    return float(u / (n1 * float(n0)))


def main():
    t0 = time.time()
    res = {}

    # ---------------- inputs ----------------
    log("hashing inputs")
    sha = {"cells_markers.parquet": sha256(CELLS), "partA_local_states.tsv": sha256(STATES),
           "figure3_supp_table_amelogenin_by_line.tsv": sha256(AMEL), "dmso/README.md": sha256(README)}
    sha_ok = {
        "cells_matches_plan_fragment": sha["cells_markers.parquet"].startswith(PLAN_SHA["cells"][0])
        and sha["cells_markers.parquet"].endswith(PLAN_SHA["cells"][1]),
        "states_matches_plan_fragment": sha["partA_local_states.tsv"].startswith(PLAN_SHA["states"][0])
        and sha["partA_local_states.tsv"].endswith(PLAN_SHA["states"][1]),
    }

    plan_sha = sha256(PLAN)
    recorded = PLAN_SHA_FILE.read_text().split()[0]
    sha_ok["plan_file_sha256"] = plan_sha
    sha_ok["plan_file_matches_PLAN_E1.sha256"] = plan_sha == recorded

    states, classes = derive_classes()
    res["reference_classes"] = classes
    P15 = classes["y_present_primary_15"]
    ABS = classes["y_absent_28"]
    log(f"classes: {len(classes['y_present_16'])} Y-present (15 primary), {len(ABS)} Y-absent, "
        f"{len(classes['outside_6'])} outside")

    log("reading per-cell table")
    df = pd.read_parquet(CELLS, columns=["cell_name", "cell_line_id", "plate", "total_umi", "y8"] + Y8)
    n_rows = len(df)
    assert n_rows == EXPECTED_ROWS, n_rows
    assert df[Y8].notna().all().all() and (df[Y8].to_numpy() >= 0).all()
    assert (df.total_umi > 0).all()
    # line identity: cell_name <-> cell_line_id is one-to-one and equals the state table
    pairs = df[["cell_name", "cell_line_id"]].drop_duplicates()
    assert len(pairs) == 50 and pairs.cell_name.is_unique and pairs.cell_line_id.is_unique
    st_map = dict(zip(states.cell_name, states.cellosaurus_id))
    assert all(st_map[a] == b for a, b in zip(pairs.cell_name, pairs.cell_line_id)), "name/id mismatch"

    name = df.cell_name.to_numpy()
    plate = df.plate.to_numpy()
    tot_i = df.total_umi.to_numpy()
    counts = df[Y8].to_numpy(dtype=np.float64)
    tot = tot_i.astype(np.float64)

    # ---------------- per-cell score ----------------
    # per gene: counts per 10,000 UMIs = count * 1e4 / total_umi ; log(1 + x) natural log ;
    # score = sum over the 8 Y genes (float64, summed in the gene order of Y8)
    score = np.log1p(counts * 1e4 / tot[:, None]).sum(axis=1)
    y_umi = counts.sum(axis=1)
    assert ((score == 0) == (y_umi == 0)).all()
    # the table's own y8 column (sum of the 8 genes, written by the extraction) agrees
    assert (df.y8.to_numpy() == y_umi).all()
    nz = score[score > 0]
    res["score"] = {
        "definition": "sum over 8 Y genes of ln(1 + count*1e4/total_umi), float64",
        "genes": Y8,
        "n_cells": int(n_rows),
        "n_cells_score_zero": int((score == 0).sum()),
        "share_cells_score_zero": float((score == 0).mean()),
        "min_nonzero_score": float(nz.min()),
        "max_score": float(score.max()),
        "mean_score": float(score.mean()),
        "n_cells_score_gt0_and_lt_R0": int(((score > 0) & (score < R0_THRESHOLD)).sum()),
        "total_umi_min": int(tot_i.min()),
        "total_umi_max": int(tot_i.max()),
        "total_umi_median": float(np.median(tot_i)),
    }

    # ---------------- per-line cell counts vs README ----------------
    n_by_line = df.groupby("cell_name", sort=True).size()
    readme_txt = README.read_text()
    tab = readme_txt.split("## DMSO cells per line", 1)[1].split("\n## ", 1)[0]
    readme_counts = {}
    for ln in tab.splitlines():
        mm = re.match(r"^\|\s*(.+?)\s*\|\s*([\d,]+)\s*\|\s*([\d,]+)\s*\|\s*$", ln)
        if mm:
            readme_counts[mm.group(1)] = int(mm.group(2).replace(",", ""))
    diffs = {k: [int(n_by_line.get(k, -1)), readme_counts.get(k, -1)]
             for k in sorted(set(n_by_line.index) | set(readme_counts))
             if int(n_by_line.get(k, -1)) != readme_counts.get(k, -1)}
    st_before = dict(zip(states.cell_name, states.n_vehicle_cells_before_filter))
    diffs_states = {k: [int(n_by_line[k]), int(st_before[k])] for k in n_by_line.index
                    if int(n_by_line[k]) != int(st_before[k])}
    plates_per_line = df.groupby("cell_name").plate.nunique()
    res["per_line_cell_counts"] = {
        "counts": {k: int(v) for k, v in n_by_line.items()},
        "n_lines": int(len(n_by_line)),
        "sum": int(n_by_line.sum()),
        "n_readme_rows_parsed": len(readme_counts),
        "all_equal_readme_table": len(diffs) == 0 and len(readme_counts) == 50,
        "differences_vs_readme": diffs,
        "all_equal_states_n_vehicle_cells_before_filter": len(diffs_states) == 0,
        "differences_vs_states_before_filter": diffs_states,
        "n_plates": int(df.plate.nunique()),
        "min_plates_per_line": int(plates_per_line.min()),
        "cells_in_15_primary_y_present_lines": int(n_by_line[P15].sum()),
        "cells_in_28_y_absent_lines": int(n_by_line[ABS].sum()),
        "cells_in_A549": int(n_by_line["A549"]),
        "cells_in_6_outside_lines": int(n_by_line[classes["outside_6"]].sum()),
    }
    log(f"per-line counts equal README: {res['per_line_cell_counts']['all_equal_readme_table']}")

    # ---------------- R2 threshold ----------------
    is_p15 = np.isin(name, P15)
    idx15 = np.flatnonzero(is_p15)  # row positions in file order, ascending
    n15 = idx15.size
    n_train = int(round(TRAIN_FRAC * n15))
    s15 = score[idx15]

    # PRIMARY DRAW: numpy Generator (PCG64) seeded with 20261127; one permutation of
    # 0..n15-1 (positions within the file-ordered vector of the 15 lines' cells);
    # the first round(0.7*n15) entries are the training cells.
    perm = np.random.default_rng(SEED).permutation(n15)
    train_pos = perm[:n_train]
    log(f"R2 primary fit on {n_train} of {n15} cells")
    fit_primary = fit_valley(s15[train_pos], sigmas=(1, 2, 3, 4, 5))
    fit_primary["draw"] = (
        "cells of the 15 primary Y-present lines taken in parquet row order (n15 cells); "
        "perm = numpy.random.default_rng(20261127).permutation(n15); training cells = "
        "perm[:int(round(0.7*n15))]; no stratification by line or plate"
    )
    fit_primary["n_cells_15_lines"] = int(n15)
    fit_primary["train_cells_per_line"] = {
        k: int(v) for k, v in pd.Series(name[idx15[train_pos]]).value_counts().sort_index().items()}

    log("R2 fit on all cells of the 15 lines")
    fit_all = fit_valley(s15, sigmas=(1, 2, 3, 4, 5))

    # other ways the "random 70%, seed 20261127" could have been drawn
    log("R2 fits for alternative draws")
    alt = {}
    rs_perm = np.random.RandomState(SEED).permutation(n15)[:n_train]
    alt["numpy_RandomState_permutation_first70pct"] = rs_perm
    pd_pos = pd.Series(np.arange(n15)).sample(frac=TRAIN_FRAC, random_state=SEED).to_numpy()
    alt["pandas_sample_frac0.7_random_state"] = pd_pos
    alt["numpy_default_rng_choice_no_replace"] = np.random.default_rng(SEED).choice(
        n15, size=n_train, replace=False)
    sk_train, _ = train_test_split(np.arange(n15), train_size=TRAIN_FRAC, random_state=SEED)
    alt["sklearn_train_test_split_train_size0.7"] = sk_train
    alt["numpy_default_rng_bernoulli_p0.7"] = np.flatnonzero(
        np.random.default_rng(SEED).random(n15) < TRAIN_FRAC)
    # 70% within each line (lines in sorted-name order, one Generator)
    g = np.random.default_rng(SEED)
    names15 = name[idx15]
    strat = []
    for ln in sorted(P15):
        pos = np.flatnonzero(names15 == ln)
        strat.append(g.permutation(pos)[: int(round(TRAIN_FRAC * pos.size))])
    alt["numpy_default_rng_70pct_within_each_line"] = np.concatenate(strat)
    alt_out = {}
    for k, pos in alt.items():
        f = fit_valley(s15[pos])
        alt_out[k] = {
            "n_train": int(len(pos)),
            "same_cells_as_primary_draw": bool(np.array_equal(np.sort(pos), np.sort(train_pos))),
            "train_score_max": f["train_score_max"],
            "threshold_readingA": thr(f, "A"),
            "threshold_readingB": thr(f, "B"),
        }
    alt_out["pandas_sample_same_cells_as_RandomState_permutation"] = bool(
        np.array_equal(np.sort(pd_pos), np.sort(rs_perm)))

    # spread of the threshold over the random draw itself: 20 further seeds, same draw method
    log("R2 fits for 20 further seeds")
    seeds_out = {}
    for k in range(1, 21):
        p = np.random.default_rng(SEED + k).permutation(n15)[:n_train]
        f = fit_valley(s15[p])
        seeds_out[str(SEED + k)] = {"train_score_max": f["train_score_max"],
                                    "threshold_readingA": thr(f, "A"),
                                    "threshold_readingB": thr(f, "B")}
    thr_a_all = [v["threshold_readingA"] for v in seeds_out.values()] + [
        v["threshold_readingA"] for k, v in alt_out.items() if isinstance(v, dict)] + [
        thr(fit_primary, "A"), thr(fit_all, "A")]
    thr_b_all = [v["threshold_readingB"] for v in seeds_out.values()] + [
        v["threshold_readingB"] for k, v in alt_out.items() if isinstance(v, dict)] + [
        thr(fit_primary, "B"), thr(fit_all, "B")]

    def span(vals):
        lo, hi = float(min(vals)), float(max(vals))
        return {"min": lo, "max": hi,
                "n_cells_all_lines_with_score_in_[min,max)": int(((score >= lo) & (score < hi)).sum())}

    T2 = thr(fit_primary, "A")      # primary R2 threshold used below
    T2_all = thr(fit_all, "A")
    T2_B = thr(fit_primary, "B")
    T2_B_all = thr(fit_all, "B")
    res["R2_threshold"] = {
        "settings": {
            "kde": "scipy.stats.gaussian_kde, default bandwidth (Scott)",
            "grid": "numpy.linspace(min, max of the TRAINING scores, 1024)",
            "smoothing": "scipy.ndimage.gaussian_filter1d(sigma=2), defaults mode='reflect', truncate=4.0",
            "valleys": "scipy.signal.find_peaks(-smoothed), no other arguments",
            "modes_primary_reading_A": "all local maxima of the smoothed density incl. grid end points",
            "modes_alternative_reading_B": "scipy.signal.find_peaks(smoothed) only (never an end point)",
            "threshold": "x of the lowest-density valley strictly between the two tallest modes",
            "call": "LOY if score < threshold, else WTY",
        },
        "primary_threshold_70pct_draw_readingA": T2,
        "all_cells_threshold_readingA": T2_all,
        "alternative_threshold_70pct_draw_readingB": T2_B,
        "alternative_threshold_all_cells_readingB": T2_B_all,
        "sigma_sensitivity_70pct_draw": {
            s: {"readingA": thr(fit_primary, "A", int(s)), "readingB": thr(fit_primary, "B", int(s))}
            for s in fit_primary["by_sigma"]},
        "sigma_sensitivity_all_cells": {
            s: {"readingA": thr(fit_all, "A", int(s)), "readingB": thr(fit_all, "B", int(s))}
            for s in fit_all["by_sigma"]},
        "fit_primary_70pct_draw": fit_primary,
        "fit_all_cells_of_15_lines": fit_all,
        "alternative_draws_same_seed_sigma2": alt_out,
        "further_seeds_same_draw_method_sigma2": seeds_out,
        "threshold_span_over_all_fits_readingA": span(thr_a_all),
        "threshold_span_over_all_fits_readingB": span(thr_b_all),
    }
    log(f"R2 threshold: primary {T2:.6f}  all-cells {T2_all:.6f}  "
        f"(reading B: {T2_B:.6f} / {T2_B_all:.6f})")

    # ---------------- rules ----------------
    loy = {
        "R2": score < T2,
        "R1": y_umi == 0,
        "R0": score < R0_THRESHOLD,
        "R2_allcells_threshold": score < T2_all,
        "R2_readingB": score < T2_B,
        "R2_readingB_allcells_threshold": score < T2_B_all,
    }
    cls_of = dict(zip(states.cell_name, states.ref_class))
    line_tab = pd.DataFrame({"cell_name": name, **loy}).groupby("cell_name", sort=True).mean()
    plate_tab = (pd.DataFrame({"cell_name": name, "plate": plate, **{k: loy[k] for k in ("R2", "R1", "R0")}})
                 .groupby(["cell_name", "plate"], sort=True).mean())

    def m1_block(rule):
        per = {ln: float(line_tab.loc[ln, rule]) for ln in P15}
        out = {"per_line_loy_share": per, "across_lines": summarise(per),
               "A549_loy_share": float(line_tab.loc["A549", rule])}
        if rule in plate_tab.columns:
            out["per_line_plate_range"] = {
                ln: {"min": float(plate_tab.loc[ln, rule].min()), "max": float(plate_tab.loc[ln, rule].max()),
                     "n_plates": int(plate_tab.loc[ln, rule].size)} for ln in P15 + ["A549"]}
        return out

    def m2_block(rule):
        per = {ln: float(1.0 - line_tab.loc[ln, rule]) for ln in ABS}
        out = {"per_line_wty_share": per, "across_lines": summarise(per)}
        if rule in plate_tab.columns:
            out["per_line_plate_range"] = {
                ln: {"min": float(1 - plate_tab.loc[ln, rule].max()), "max": float(1 - plate_tab.loc[ln, rule].min()),
                     "n_plates": int(plate_tab.loc[ln, rule].size)} for ln in ABS}
        return out

    d_line = (line_tab["R2"] - line_tab["R2_allcells_threshold"]).abs()
    r2_only = loy["R2"] & ~loy["R1"]
    res["R2_threshold"]["effect_of_draw_on_calls"] = {
        "n_cells_score_exactly_at_primary_threshold": int((score == T2).sum()),
        "n_cells_called_differently_primary_vs_all_cells_threshold": int(
            (loy["R2"] != loy["R2_allcells_threshold"]).sum()),
        "max_abs_difference_in_any_line_LOY_share_primary_vs_all_cells_threshold": float(d_line.max()),
        "line_with_max_difference": str(d_line.idxmax()),
    }
    res["R2_threshold"]["cells_LOY_under_R2_but_not_R1"] = {
        "n": int(r2_only.sum()),
        "all_have_exactly_one_Y_UMI": bool((y_umi[r2_only] == 1).all()),
        "min_total_umi_among_them": int(tot_i[r2_only].min()) if r2_only.any() else None,
        "total_umi_above_which_a_one_Y_UMI_cell_scores_below_threshold": float(1e4 / np.expm1(T2)),
    }
    res["R0_note"] = {
        "smallest_score_a_cell_with_one_Y_UMI_can_have_here": float(np.log1p(1e4 / tot_i.max())),
        "total_umi_needed_for_a_one_Y_UMI_cell_to_fall_below_R0": float(1e4 / np.expm1(R0_THRESHOLD)),
        "R0_calls_identical_to_R1": bool((loy["R0"] == loy["R1"]).all()),
    }

    res["M1_loy_share_y_present"] = {r: m1_block(r) for r in ("R2", "R1", "R0")}
    res["M2_wty_share_y_absent"] = {r: m2_block(r) for r in ("R2", "R1", "R0")}
    res["thresholds_used"] = {"R2": T2, "R1": "no UMI of any of the 8 Y genes", "R0": R0_THRESHOLD}

    # ---------------- rule disagreements over all cells ----------------
    def disagree(a, b):
        x, y = loy[a], loy[b]
        return {"n_differ": int((x != y).sum()),
                f"n_{a}_LOY_{b}_WTY": int((x & ~y).sum()),
                f"n_{a}_WTY_{b}_LOY": int((~x & y).sum())}

    res["rule_disagreement_all_cells"] = {
        "n_cells": int(n_rows),
        "R0_vs_R1": disagree("R0", "R1"),
        "R0_vs_R2": disagree("R0", "R2"),
        "R1_vs_R2": disagree("R1", "R2"),
        "n_LOY": {k: int(loy[k].sum()) for k in ("R0", "R1", "R2")},
        "R1_vs_R2_differ_by_class": {
            c: int(((loy["R1"] != loy["R2"]) & np.isin(name, lines)).sum())
            for c, lines in (("y_present_primary_15", P15), ("A549", ["A549"]),
                             ("y_absent_28", ABS), ("outside_6", classes["outside_6"]))},
    }

    # ---------------- alternative results (not primary) ----------------
    def alt_block(rule):
        return {"threshold": {"R2_allcells_threshold": T2_all, "R2_readingB": T2_B,
                              "R2_readingB_allcells_threshold": T2_B_all}[rule],
                "M1": m1_block(rule), "M2": m2_block(rule),
                "n_differ_vs_R1_all_cells": int((loy[rule] != loy["R1"]).sum()),
                "n_differ_vs_R0_all_cells": int((loy[rule] != loy["R0"]).sum()),
                "n_differ_vs_primary_R2_all_cells": int((loy[rule] != loy["R2"]).sum())}

    res["alternatives_not_primary"] = {
        "R2_threshold_from_all_cells_of_15_lines": alt_block("R2_allcells_threshold"),
        "R2_modes_find_peaks_only_70pct_draw": alt_block("R2_readingB"),
        "R2_modes_find_peaks_only_all_cells": alt_block("R2_readingB_allcells_threshold"),
    }

    # ---------------- M5: AUC ----------------
    log("AUC")
    is_abs = np.isin(name, ABS)
    assert not (is_p15 & is_abs).any()
    auc_overall = auc_ties_half(score[is_p15], score[is_abs])
    lab = np.r_[np.ones(int(is_p15.sum())), np.zeros(int(is_abs.sum()))]
    sk = float(roc_auc_score(lab, np.r_[score[is_p15], score[is_abs]]))
    assert abs(sk - auc_overall) < 1e-10, (sk, auc_overall)
    bins = {}
    for label, lo, hi in DEPTH_BINS:
        inb = (tot_i >= lo) & (tot_i < hi)
        p, n = score[is_p15 & inb], score[is_abs & inb]
        bins[label] = {
            "total_umi_ge": lo, "total_umi_lt": None if np.isinf(hi) else hi,
            "n_pos_cells": int(p.size), "n_neg_cells": int(n.size),
            "auc": auc_ties_half(p, n),
            "n_cells_all_lines": int(inb.sum()),
        }
    assert sum(b["n_cells_all_lines"] for b in bins.values()) == n_rows
    res["M5_auc"] = {
        "definition": "P(score_pos > score_neg) + 0.5*P(equal); pos = cells of the 15 primary "
                      "Y-present lines, neg = cells of the 28 Y-absent lines; cells pooled over lines",
        "overall": {"auc": auc_overall, "auc_sklearn_roc_auc_score": sk,
                    "n_pos_cells": int(is_p15.sum()), "n_neg_cells": int(is_abs.sum())},
        "by_depth_bin": bins,
    }

    # ---------------- all 50 lines, for cross-checking ----------------
    res["per_line_all_50"] = {
        ln: {"ref_class": ("y_present_A549" if ln == "A549" else cls_of[ln]),
             "n_cells": int(n_by_line[ln]),
             "loy_share_R2": float(line_tab.loc[ln, "R2"]),
             "loy_share_R1": float(line_tab.loc[ln, "R1"]),
             "loy_share_R0": float(line_tab.loc[ln, "R0"]),
             "loy_share_R2_readingB": float(line_tab.loc[ln, "R2_readingB"])}
        for ln in line_tab.index}

    res["meta"] = {
        "written": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "script": "independent_check/recompute.py",
        "plan": "plan/PLAN_E1_percell_Y_calls.md",
        "scope": "8-gene version; no TMSB4Y, no autosomal control, no random forest, no thinning, no bootstrap",
        "seed": SEED,
        "versions": {"python": platform.python_version(), "numpy": np.__version__, "pandas": pd.__version__,
                     "scipy": scipy.__version__, "sklearn": sklearn.__version__},
        "input_sha256": sha,
        "input_sha256_vs_plan": sha_ok,
        "n_rows_cells_markers": int(n_rows),
        "n_rows_expected": EXPECTED_ROWS,
        "runtime_seconds": round(time.time() - t0, 1),
    }
    order = ["meta", "reference_classes", "per_line_cell_counts", "score", "R2_threshold", "thresholds_used", "R0_note",
             "M1_loy_share_y_present", "M2_wty_share_y_absent", "rule_disagreement_all_cells", "M5_auc",
             "alternatives_not_primary", "per_line_all_50"]
    OUT.write_text(json.dumps({k: res[k] for k in order}, indent=1) + "\n")
    log(f"wrote {OUT}  ({time.time() - t0:.0f} s)")

    # ---------------- console summary ----------------
    for r in ("R2", "R1", "R0"):
        a = res["M1_loy_share_y_present"][r]["across_lines"]
        b = res["M2_wty_share_y_absent"][r]["across_lines"]
        print(f"M1 {r}: median {a['median']:.6f} min {a['min']:.6f} ({a['min_line']}) max {a['max']:.6f} "
              f"({a['max_line']}) | A549 {res['M1_loy_share_y_present'][r]['A549_loy_share']:.6f}")
        print(f"M2 {r}: median {b['median']:.6f} min {b['min']:.6f} ({b['min_line']}) max {b['max']:.6f} "
              f"({b['max_line']})")
    print("disagreements:", {k: v["n_differ"] for k, v in res["rule_disagreement_all_cells"].items()
                             if isinstance(v, dict) and "n_differ" in v})
    print(f"AUC overall {auc_overall:.6f}; bins " + ", ".join(f"{k} {v['auc']:.6f}" for k, v in bins.items()))


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for name in ("cells", "readme", "states", "amelogenin", "out"):
        ap.add_argument("--" + name, type=Path, required=True)
    a = ap.parse_args()
    CELLS, README, STATES, AMEL, OUT = a.cells, a.readme, a.states, a.amelogenin, a.out / "independent_results.json"
    a.out.mkdir(parents=True, exist_ok=True)
    main()
