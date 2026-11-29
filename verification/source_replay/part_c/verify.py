"""Check the Part C tables offline: file hashes, then the headline numbers recomputed from the tables.

Standard library only. Prints one line per check group and exits with status 1 if any check fails.
"""
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import statistics
import sys

ROOT = Path(__file__).resolve().parent
PLANS = ROOT.parents[2] / "analysis/part_c/plans"
LINES3 = ("A549", "LoVo", "NCI-H460")


class Group:
    def __init__(self):
        self.errors, self.n = [], 0

    def equal(self, label, got, want):
        self.n += 1
        if got != want:
            self.errors.append(f"{label}: recomputed {got!r}, recorded {want!r}")

    def close(self, label, got, want, rel=1e-5, tol=1e-6):
        """Tables carry six significant figures; the summaries carry full precision."""
        self.n += 1
        if want is None or got is None or not math.isclose(got, want, rel_tol=rel, abs_tol=tol):
            self.errors.append(f"{label}: recomputed {got!r}, recorded {want!r}")


def table(name):
    with (ROOT / name).open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def load(name):
    return json.loads((ROOT / name).read_text())


def summary(values):
    v = [float(x) for x in values]
    return {"n_lines": len(v), "median": statistics.median(v), "min": min(v), "max": max(v)}


def compare_summary(g, label, values, recorded):
    got = summary(values)
    g.equal(label + " lines", got["n_lines"], recorded["n_lines"])
    for key in ("median", "min", "max"):
        g.close(f"{label} {key}", got[key], recorded[key])


def percentile(values, q):
    """numpy.percentile with its default linear interpolation."""
    v = sorted(values)
    position = (len(v) - 1) * q / 100
    low = math.floor(position)
    high = min(low + 1, len(v) - 1)
    return v[low] + (v[high] - v[low]) * (position - low)


def bh(p):
    order = sorted(range(len(p)), key=lambda i: p[i])
    q, running = [0.0] * len(p), 1.0
    for rank in range(len(p), 0, -1):
        i = order[rank - 1]
        running = min(running, p[i] * len(p) / rank)
        q[i] = running
    return q


def compare_bh(g, label, rows, p_col, q_col):
    q = bh([float(r[p_col]) for r in rows])
    worst = max(abs(a - float(r[q_col])) / float(r[q_col]) for a, r in zip(q, rows))
    g.n += 1
    if worst > 2e-5:
        g.errors.append(f"{label}: q recomputed from p differs from the table by a relative {worst:.2e}")
    return len(rows)


def is_true(value):
    return value == "True"


# ---------------------------------------------------------------- files and plans
def files(g):
    listed = {}
    for line in (ROOT / "SHA256SUMS").read_text().splitlines():
        digest, name = line.split("  ", 1)
        listed[name] = digest
    present = {p.relative_to(ROOT).as_posix() for p in ROOT.rglob("*") if p.is_file()
               and "__pycache__" not in p.parts and not p.name.startswith(".")} - {"SHA256SUMS"}
    g.equal("files on disk without a manifest line", sorted(present - set(listed)), [])
    g.equal("manifest lines without a file", sorted(set(listed) - present), [])
    for name in sorted(present & set(listed)):
        g.equal(name, hashlib.sha256((ROOT / name).read_bytes()).hexdigest(), listed[name])
    return f"Part C files: all {len(listed)} files match SHA256SUMS."


def plans(g):
    n = 0
    for record in sorted(PLANS.glob("*.sha256")):
        for line in record.read_text().splitlines():
            match = re.fullmatch(r"([0-9a-f]{64})  (\S+)", line)
            if match:
                g.equal(match[2], hashlib.sha256((PLANS / match[2]).read_bytes()).hexdigest(), match[1])
                n += 1
    g.equal("plan files with a hash record", n, 4)
    return f"Part C plans: {n} plan files match the hashes recorded before each run."


# ---------------------------------------------------------------- E1
def e1_lines(g):
    s = load("percell/e1_summary.json")
    lines = table("percell/e1_lines.tsv")
    by_class = {}
    for r in lines:
        by_class.setdefault(r["reference_class"], []).append(r)
    g.equal("lines", len(lines), s["input_checks"]["lines"])
    g.equal("cells", sum(int(r["n_cells"]) for r in lines), s["input_checks"]["cells_rows"])
    classes = s["reference_classes"]
    g.equal("Y-present lines", sorted(r["cell_name"] for r in by_class["Y-present"]), sorted(classes["Y-present_primary"]))
    g.equal("Y-absent lines", sorted(r["cell_name"] for r in by_class["Y-absent"]), sorted(classes["Y-absent"]))
    g.equal("outside lines", sorted(r["cell_name"] for r in by_class["outside"]), sorted(classes["outside"]))
    for rule, recorded in s["M1_apparent_LOY_ratio_in_Y_present_lines"].items():
        compare_summary(g, f"M1 {rule}", [r["loy_" + rule] for r in by_class["Y-present"]], recorded)
    for rule, recorded in s["M2_share_called_WTY_in_Y_absent_lines"].items():
        compare_summary(g, f"M2 {rule}", [1 - float(r["loy_" + rule]) for r in by_class["Y-absent"]], recorded)
    rows = {r["cell_name"]: r for r in lines}
    for name, rules in s["M8_A549_and_outside"].items():
        for rule, value in rules.items():
            g.close(f"M8 {name} {rule}", float(rows[name]["loy_" + rule]), value)
    m1 = s["M1_apparent_LOY_ratio_in_Y_present_lines"]["R2"]
    m2 = s["M2_share_called_WTY_in_Y_absent_lines"]["R2"]
    return (f"Part C E1 lines: {len(lines)} lines and {sum(int(r['n_cells']) for r in lines):,} cells; median LOY share "
            f"{m1['median']:.3f} in {m1['n_lines']} Y-present lines and Y-positive share {m2['median']:.3f} in "
            f"{m2['n_lines']} Y-absent lines, for all {len(s['M1_apparent_LOY_ratio_in_Y_present_lines'])} rules.")


def e1_depth(g):
    s = load("percell/e1_summary.json")
    bins = table("percell/e1_depth_bins.tsv")
    for name, recorded in s["M3_depth_bins"].items():
        present = [r for r in bins if r["depth_bin"] == name and r["reference_class"] == "Y-present" and is_true(r["usable"])]
        absent = [r for r in bins if r["depth_bin"] == name and r["reference_class"] == "Y-absent" and is_true(r["usable"])]
        for key, rows, column, flip in (("Y-present_LOY_ratio_R2", present, "loy_R2", False),
                                        ("Y-present_LOY_ratio_R1", present, "loy_R1", False),
                                        ("Y-present_expected_zero_poisson", present, "expected_zero_poisson", False),
                                        ("Y-absent_WTY_share_R2", absent, "loy_R2", True)):
            if recorded[key] is None:
                g.equal(f"M3 {name} {key} rows", len(rows), 0)
            else:
                values = [1 - float(r[column]) if flip else r[column] for r in rows]
                compare_summary(g, f"M3 {name} {key}", values, recorded[key])
    thin = table("percell/e1_thinning.tsv")
    reps = table("percell/e1_thinning_replicates.tsv")
    g.equal("M4 lines", sorted({r["cell_name"] for r in thin}), s["M4_thinning"]["lines_with_200_deep_cells"])
    for r in thin:
        draws = [x for x in reps if x["cell_name"] == r["cell_name"] and x["target_depth"] == r["target_depth"]]
        g.equal(f"M4 {r['cell_name']} {r['target_depth']} draws", len(draws), 1 if r["target_depth"] == "full" else 20)
        for rule in ("R1", "R2"):
            values = [float(x["loy_" + rule]) for x in draws]
            g.close(f"M4 {r['cell_name']} {r['target_depth']} {rule} mean", statistics.fmean(values), float(r["loy_" + rule]))
            g.close(f"M4 {r['cell_name']} {r['target_depth']} {rule} min", min(values), float(r[f"loy_{rule}_min"]))
            g.close(f"M4 {r['cell_name']} {r['target_depth']} {rule} max", max(values), float(r[f"loy_{rule}_max"]))
    medians = []
    for target in ("full", "4000", "2000", "1000", "500"):
        rows = [r for r in thin if r["target_depth"] == target and r["reference_class"] == "Y-present"]
        for rule in ("R1", "R2"):
            compare_summary(g, f"M4 {target} {rule}", [r["loy_" + rule] for r in rows], s["M4_thinning"][target][rule])
        medians.append(f"{statistics.median(float(r['loy_R2']) for r in rows):.2f}")
    return (f"Part C E1 depth: per-bin shares in {len(s['M3_depth_bins'])} depth bins, {len(thin)} thinning means "
            f"from {len(reps)} draws, and median LOY shares {', '.join(medians)} at full depth and 4,000 to 500 UMIs.")


def e1_discrimination(g):
    s = load("percell/e1_summary.json")
    threshold = s["R2"]["threshold"]
    lines, bins, roc = table("percell/e1_lines.tsv"), table("percell/e1_depth_bins.tsv"), table("percell/e1_roc.tsv")
    for subset, recorded in s["M5_auc"].items():
        if subset == "all":
            cells = {c: sum(int(r["n_cells"]) for r in lines if r["reference_class"] == c) for c in ("Y-present", "Y-absent")}
        else:
            cells = {c: sum(int(r["n_cells"]) for r in bins if r["depth_bin"] == subset and r["reference_class"] == c)
                     for c in ("Y-present", "Y-absent")}
        g.equal(f"M5 {subset} Y-present cells", cells["Y-present"], recorded["n_present_cells"])
        g.equal(f"M5 {subset} Y-absent cells", cells["Y-absent"], recorded["n_absent_cells"])
        curve = sorted(((float(r["threshold"]), float(r["fpr"]), float(r["tpr"])) for r in roc if r["subset"] == subset))
        at = min(curve, key=lambda row: abs(row[0] - threshold))
        g.close(f"M5 {subset} ROC threshold", at[0], threshold)
        g.close(f"M5 {subset} Y-present share called WTY", at[2], recorded["R2_share_of_Y_present_cells_called_WTY"])
        g.close(f"M5 {subset} Y-absent share called LOY", 1 - at[1], recorded["R2_share_of_Y_absent_cells_called_LOY"])
        # The curve is written at about 400 score quantiles and six significant figures; the scores take few
        # distinct values, so the trapezoid area reproduces the pooled-cell AUC to about 5e-6.
        points = sorted({(f, t) for _, f, t in curve})
        area = sum((f2 - f1) * (t1 + t2) / 2 for (f1, t1), (f2, t2) in zip(points, points[1:]))
        g.close(f"M5 {subset} area under the written ROC curve", area, recorded["auc_pooled_cells"], rel=0, tol=2e-5)
    return (f"Part C E1 discrimination: cell counts, the shares called at the threshold {threshold:.4f} and the area under "
            f"the ROC curve agree with the AUC in all {len(s['M5_auc'])} subsets (overall {s['M5_auc']['all']['auc_pooled_cells']:.3f}).")


def e1_six(g):
    s = load("percell/e1_six_summary.json")
    tm = table("percell/e1_six_tmsb4y.tsv")
    g.equal("TMSB4Y lines", [r["line"] for r in tm], [r["line"] for r in s["tmsb4y"]])
    for r, recorded in zip(tm, s["tmsb4y"]):
        for key, value in recorded.items():
            if key != "line":
                g.close(f"TMSB4Y {r['line']} {key}", float(r[key]), value)
        g.close(f"TMSB4Y {r['line']} share", int(r["of_those_with_TMSB4Y_UMI"]) / int(r["cells_without_UMI_of_8_genes"]),
                recorded["share"])
    g.equal("TMSB4Y re-extraction", any(float(r["share"]) > s["tmsb4y_rule"]["threshold_share"] for r in tm),
            s["tmsb4y_rule"]["re_extract_for_all_lines"])
    overall = [r for r in table("percell/e1_six_autosomal_control.tsv") if r["depth_bin"] == "all"]
    g.equal("M9 lines", [r["line"] for r in overall], [r["line"] for r in s["m9_overall"]])
    for r, recorded in zip(overall, s["m9_overall"]):
        for key, value in recorded.items():
            if key not in ("line", "depth_bin"):
                g.close(f"M9 {r['line']} {key}", float(r[key]), value)
    return f"Part C E1 six lines: TMSB4Y shares and the autosomal-control summaries for {', '.join(r['line'] for r in tm)} agree."


# ---------------------------------------------------------------- E2
def e2(g):
    summary_c, s = load("genes/genes_summary.json"), load("genes/e2_summary.json")
    text = []
    for contrast, tag, g1, g2, g6, set_name in (("Y", "Y", s["G1"], s["G2"], s["G6"], "discovery_Y"),
                                                ("XIST", "XIST", s["G12"]["G1"], s["G12"]["G2"], s["G12"]["G6"], "discovery_XIST")):
        rows, rec = table(f"genes/genes_{contrast}.tsv"), summary_c[contrast]
        x = [r["chrom"] == "X" for r in rows]
        par = [is_true(r["par1"]) for r in rows]
        hit = [float(r["discovery_q"]) < 0.05 for r in rows]
        rep = [is_true(r["replicated"]) for r in rows]
        eff = [float(r["discovery_effect"]) for r in rows]
        sym = [r["symbol"] for r in rows]
        idx = range(len(rows))
        got = {"genes_tested": len(rows), "par1_genes_tested": sum(par), "x_genes_tested": sum(x), "q05": sum(hit),
               "q05_par1": sum(h and p for h, p in zip(hit, par)),
               "q05_x_outside_par1": sum(h and a and not p for h, a, p in zip(hit, x, par)),
               "q05_autosomal": sum(h and not a for h, a in zip(hit, x)),
               "q05_lower": sum(h and e < 0 for h, e in zip(hit, eff)), "replicated": sum(rep),
               "replicated_par1": sum(r and p for r, p in zip(rep, par)),
               "replicated_x_outside_par1": sum(r and a and not p for r, a, p in zip(rep, x, par)),
               "replicated_autosomal": sum(r and not a for r, a in zip(rep, x)),
               "par1_tested_negative": sum(p and e < 0 for p, e in zip(par, eff)),
               "q05_genes_par1": sorted(sym[i] for i in idx if hit[i] and par[i]),
               "q05_genes_x_outside_par1": sorted(sym[i] for i in idx if hit[i] and x[i] and not par[i]),
               "q05_genes_autosomal": sorted(sym[i] for i in idx if hit[i] and not x[i]),
               "replicated_genes": sorted(sym[i] for i in idx if rep[i]),
               "n_abs_effect_gt1_q05": sum(h and abs(e) > 1 for h, e in zip(hit, eff))}
        for key, value in got.items():
            g.equal(f"{contrast} {key}", value, rec[key])
        g.close(f"{contrast} par1_mean_effect", statistics.fmean(e for e, p in zip(eff, par) if p), rec["par1_mean_effect"])
        g.close(f"{contrast} smallest_q_autosomal", min(float(r["discovery_q"]) for r, a in zip(rows, x) if not a),
                rec["smallest_q_autosomal"])
        sets = s["analysis_sets"][set_name]
        g.equal(f"{contrast} test family", len(rows), sets["genes_in_test_family"])
        g.equal(f"{contrast} family q < 0.05", got["q05"], sets["q05_in_family"])
        g.equal(f"{contrast} G1 discovery q < 0.05", got["q05"], g1["discovery_q05"])
        g.equal(f"{contrast} G1 lower in the low group", got["q05_lower"], g1["discovery_q05_down_in_low"])
        g.equal(f"{contrast} G1 higher in the low group", got["q05"] - got["q05_lower"], g1["discovery_q05_up_in_low"])
        g.equal(f"{contrast} G1 replicated", got["replicated"], g1["replicated"])
        g.equal(f"{contrast} G1 replicated lower", sum(r and e < 0 for r, e in zip(rep, eff)), g1["replicated_down_in_low"])
        g.equal(f"{contrast} G2 observed", got["q05"], g2["observed_q05"])
        size = [abs(e) for e, h in zip(eff, hit) if h]
        g.equal(f"{contrast} G6 genes", len(size), g6["n_q05"])
        g.equal(f"{contrast} G6 |effect| > 1", sum(a > 1 for a in size), g6["n_abs_effect_gt1"])
        for key, q in (("abs_effect_q1", 25), ("abs_effect_median", 50), ("abs_effect_q3", 75)):
            g.close(f"{contrast} G6 {key}", percentile(size, q), g6[key])
        replicated = table(f"genes/e2_replicated_{tag}.tsv")
        g.equal(f"{contrast} replicated table", sorted(r["id_base"] for r in replicated),
                sorted(r["ensembl_id"] for r in rows if is_true(r["replicated"])))
        discovered = table(f"genes/e2_G{'1' if tag == 'Y' else '12_G1'}_discovery_q05_genes_{tag}.tsv")
        g.equal(f"{contrast} G1 table rows", len(discovered), got["q05"])
        g.equal(f"{contrast} G1 table replicated", sum(is_true(r["replicated"]) for r in discovered), got["replicated"])
        compare_bh(g, f"{contrast} BH", rows, "discovery_p", "discovery_q")
        text.append(f"{contrast}: {got['q05']} of {len(rows):,} genes at q < 0.05 ({got['q05_par1']} PAR1, "
                    f"{got['q05_x_outside_par1']} other X, {got['q05_autosomal']} autosomal), {got['replicated']} replicated")
    return "Part C E2 genes: " + "; ".join(text) + "; q recomputed from p by Benjamini-Hochberg."


# ---------------------------------------------------------------- E3
def e3(g):
    s, par_summary = load("within_line/e3_summary.json"), load("within_line/added_par_summary.json")
    means = {r["line"]: r for r in table("within_line/w1_means.tsv")}
    counts = {r["line"]: r for r in table("within_line/w2_counts.tsv")}
    w1_genes, par = table("within_line/w1_y_genes.tsv"), table("within_line/added_par_genes.tsv")
    specific, specific_summary = table("within_line/added_line_specific_genes.tsv"), load("within_line/added_line_specific_summary.json")
    text = []
    for line in LINES3:
        genes = [r for r in w1_genes if r["line"] == line]
        mean = statistics.fmean(float(r["effect"]) for r in genes)
        g.equal(f"W1 {line} genes", len(genes), int(means[line]["n_genes"]))
        g.equal(f"W1 {line} genes in summary", len(genes), s["lines"][line]["W1"]["n_genes"])
        g.close(f"W1 {line} mean", mean, float(means[line]["mean"]))
        g.close(f"W1 {line} mean in summary", mean, s["lines"][line]["W1"]["mean"])
        tested = table(f"within_line/genes_tested_{line}.tsv")
        ax = [r for r in tested if r["chrom_class"] in ("autosome", "X")]
        hits = [r for r in ax if float(r["q"]) < 0.05]
        got = {"n_tested": len(tested), "n_tested_autosomal_X": len(ax), "n_q05": len(hits),
               "n_q05_abs_gt1": sum(abs(float(r["effect"])) > 1 for r in hits),
               "n_q05_abs_gt05": sum(abs(float(r["effect"])) > 0.5 for r in hits),
               "n_q05_up": sum(float(r["effect"]) > 0 for r in hits), "n_q05_down": sum(float(r["effect"]) < 0 for r in hits),
               "n_tested_abs_gt1": sum(abs(float(r["effect"])) > 1 for r in ax),
               "n_tested_abs_gt05": sum(abs(float(r["effect"])) > 0.5 for r in ax)}
        for key, value in got.items():
            g.equal(f"W2 {line} {key}", value, int(counts[line][key]))
            g.equal(f"W2 {line} {key} in summary", value, s["lines"][line]["W2"][key])
        compare_bh(g, f"W2 {line} BH", tested, "p", "q")
        by_id = {r["ensembl_id"]: r for r in tested}
        rows = [r for r in par if r["line"] == line]
        for r in rows:
            for key in ("effect", "p", "q"):
                g.close(f"PAR {line} {r['gene_symbol']} {key}", float(r[key]), float(by_id[r["ensembl_id"]][key]))
        p1 = [r for r in rows if r["region"] == "PAR1"]
        effects = [float(r["effect"]) for r in p1]
        rec = par_summary[line]
        g.equal(f"PAR1 {line} genes", len(p1), rec["par1_genes_tested"])
        g.equal(f"PAR1 {line} q < 0.05", sum(float(r["q"]) < 0.05 for r in p1), rec["par1_q05"])
        g.equal(f"PAR1 {line} negative", sum(e < 0 for e in effects), rec["par1_negative"])
        g.close(f"PAR1 {line} mean", statistics.fmean(effects), rec["par1_mean_effect"])
        g.close(f"PAR1 {line} median", statistics.median(effects), rec["par1_median_effect"])
        g.equal(f"PAR2 {line} genes", sum(r["region"] == "PAR2" for r in rows), rec["par2_genes_tested"])
        g.equal(f"PAR {line} genes", len(rows), rec["par_genes_tested"])
        g.equal(f"PAR {line} q < 0.05", sum(float(r["q"]) < 0.05 for r in rows), rec["par_q05"])
        own = [r for r in specific if r["line"] == line]
        for r in own:
            g.close(f"line-specific {line} {r['gene_symbol']} effect", float(r["effect"]), float(by_id[r["ensembl_id"]]["effect"]))
            g.equal(f"line-specific {line} {r['gene_symbol']} criteria", float(r["line_cpm_all_cells"]) >= specific_summary["min_cpm"]
                    and float(r["line_cpm_all_cells"]) >= specific_summary["min_ratio_to_other_lines"] * float(r["other_lines_mean_cpm"]), True)
        effects, rec = [float(r["effect"]) for r in own], specific_summary[line]
        g.equal(f"line-specific {line} genes", len(own), rec["line_specific_genes_tested"])
        g.equal(f"line-specific {line} negative", sum(e < 0 for e in effects), rec["negative"])
        g.close(f"line-specific {line} mean", statistics.fmean(effects), rec["mean_effect"])
        g.close(f"line-specific {line} median", statistics.median(effects), rec["median_effect"])
        text.append(f"{line} {mean:.2f}")
    a, rule = means["A549"], s["reading_rule"]
    mean = float(a["mean"])
    g.equal("reading rule 1", mean < 0 and float(a["ci_hi"]) < 0, rule["cond1_negative_and_interval_excludes_zero"])
    g.equal("reading rule 2", all(mean < float(means[x]["mean"]) for x in ("LoVo", "NCI-H460")), rule["cond2_below_both_control_lines"])
    g.equal("reading rule 3", mean < float(a["control_min"]) or mean > float(a["control_max"]),
            rule["cond3_outside_range_of_20_control_groupings"])
    g.equal("reading rule met", rule["cond1_negative_and_interval_excludes_zero"] and rule["cond2_below_both_control_lines"]
            and rule["cond3_outside_range_of_20_control_groupings"], rule["met"])
    return (f"Part C E3 within line: mean effect of the other Y genes {', '.join(text)}; W2 counts, Benjamini-Hochberg q, "
            f"the PAR1 and line-specific gene summaries and the A549 reading rule recomputed.")


def main():
    failed = 0
    for check in (files, plans, e1_lines, e1_depth, e1_discrimination, e1_six, e2, e3):
        g = Group()
        try:
            message = check(g)
        except Exception as exc:  # a missing file or column is a failed check, not a crash
            message = f"Part C {check.__name__}: could not be checked"
            g.errors.append(f"{type(exc).__name__}: {exc}")
        if g.errors:
            failed += 1
            print(f"FAILED {message}", flush=True)
            for error in g.errors[:20]:
                print(f"  {error}", flush=True)
        else:
            print(message, flush=True)
    if failed:
        sys.exit(f"Part C: {failed} check group(s) failed.")


if __name__ == "__main__":
    main()
