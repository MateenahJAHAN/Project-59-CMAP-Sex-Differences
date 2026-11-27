# Independent recomputation of E1 (8-gene version): notes

Written 27 November 2026 from `plan/PLAN_E1_percell_Y_calls.md` (sha256 `c91c0f1e...0251`, equal to the hash in `PLAN_E1.sha256`). Nothing under `code/`, `results/` or `figures/` was opened or listed. Script: `recompute.py`; numbers: `independent_results.json`. Run time about 40 s.

Scope: reference classes, per-cell score, R2 threshold, M1 and M2 under R2 / R1 / R0, pairwise disagreement of the rules, overall and per-depth-bin M5 AUC, per-line cell counts. Not done (as instructed): TMSB4Y and the six-line comparison, autosomal control, random forest, thinning, bootstrap intervals, M3, M7. The "all 33 male-labelled lines" training sensitivity was not run either.

## 1. The one point that changes the result: where the "two tallest modes" are

The plan says valleys come from `find_peaks` on the negative density and the threshold is "the deepest valley between the two tallest modes". It does not say how modes are found.

- 30.3% of the cells of the 15 primary Y-present lines have score exactly 0, and the grid starts at the lowest score, which is 0. The tallest point of the density is therefore the first grid point (index 0). This holds unsmoothed and at sigma 1 to 5 (`gaussian_filter1d` default `mode='reflect'` keeps the maximum at the edge).
- `scipy.signal.find_peaks` never returns the first or last sample. If modes are taken from `find_peaks(density)`, the mode at 0 is not in the list.

Two readings, both computed:

| reading | two tallest modes (x) | threshold, 70% draw | threshold, all cells |
|---|---|---|---|
| A: every local maximum on the grid counts, end points included (used as primary here) | 0.0000 and 2.0806 | 0.592286 | 0.561913 |
| B: modes = `find_peaks(smoothed density)` only | 2.0806 and 3.9182 | 3.098114 | 3.067740 |

I took A as the literal reading of "modes of the density" (the global maximum is a mode). B is in `alternatives_not_primary` and `R2_threshold` in the JSON. The two give very different calls: under B, 364,906 cells change call against A, the M1 median is 0.7129 (range 0.5480 to 0.8342, A549 0.7657) and the M2 median is 0.0015 (range 0.0007 to 0.0073). If the two implementations disagree on R2, this is the first thing to check. The plan needs one sentence that fixes it.

## 2. Choices made where the plan was open

1. **Reference classes.** Joined `partA_local_states.tsv` to the STR table on `cellosaurus_id` = `accession`. Y-present: `y_high & yp_high & yq_high & confidence == 'high' & amelogenin_class == 'X,Y'`. Y-absent: all three flags False, `confidence == 'high'`, `amelogenin_class == 'X only'`. Primary set = Y-present without A549.
2. **Score.** `sum over the 8 genes of ln(1 + count * 1e4 / total_umi)`, natural log, float64, `total_umi` from the table (all genes). Computed as `(count*1e4)/total_umi`.
3. **The 70% draw.** Cells of the 15 primary lines in parquet row order (603,109 cells). `perm = numpy.random.default_rng(20261127).permutation(603109)`; training cells are `perm[:422176]` (422176 = round(0.7 x 603109); floor gives the same). One draw over the pooled cells, not stratified by line or plate. numpy 2.5.4.
4. **Density grid.** `numpy.linspace(min, max, 1024)` of the *training* scores (not of all cells). `gaussian_kde` with no arguments (Scott factor; bandwidth sd 0.1554 for the 70% draw, 0.1445 for all cells).
5. **Smoothing.** `gaussian_filter1d(density, sigma=2)`, all other arguments default (`mode='reflect'`, `truncate=4.0`).
6. **Valleys.** `find_peaks(-smoothed)` with no other arguments. "Deepest" = lowest smoothed density. "Between" = grid index strictly between the two modes. Threshold = the grid x of that valley.
7. **Calls.** R2: LOY if score < threshold (strict). R1: LOY if the 8 counts sum to 0. R0: LOY if score < 0.093194.
8. **M1 / M2 denominators.** Every cell of the line in the per-cell table, training cells included. Median, min and max are over lines, unweighted.
9. **AUC.** Cells pooled over lines (not averaged per line): P(pos > neg) + 0.5 P(tie), from average ranks; equal to `sklearn.metrics.roc_auc_score` to 1e-10. Positive = 15 primary Y-present lines, negative = 28 Y-absent lines. A549 and the 6 outside lines are in neither.
10. **Depth bins.** On `total_umi`: < 1000; 1000 to 1999; 2000 to 3999; 4000 to 7999; >= 8000. The 100-cell minimum of M3 does not bind for the pooled AUC (smallest bin has 6,260 positive cells).

## 3. Dependence of the R2 threshold on the draw

The threshold sits on a grid of step 0.01519, and the grid itself moves when the highest training score changes (the top-scoring cell, 15.536, is in the training set with probability 0.7).

- Reading A, sigma 2: primary draw 0.592286; all cells 0.561913; six other ways of drawing "70%, seed 20261127" (numpy `RandomState` permutation, pandas `.sample`, `Generator.choice`, sklearn `train_test_split`, Bernoulli p = 0.7, 70% within each line) give 0.5771 to 0.5923; 20 further seeds with the primary method give 0.5771 to 0.5923.
- Over all of these fits the threshold spans 0.5619 to 0.5923. 75 cells of 2,205,786 have a score in that span. The largest change in any line's LOY share between the primary and the all-cells threshold is 0.00026 (HEC-1-A).
- So two implementations with different draws should agree on the threshold to within about two grid steps (0.03) and on per-line shares to within about 3e-4, not to the last digit. The all-cells threshold is the draw-free number to compare exactly.
- Sigma 1 to 5 (reading A): 0.5771, 0.5923, 0.5923, 0.6075, 0.6227 for the 70% draw; 0.5619, 0.5619, 0.5771, 0.5771, 0.5923 for all cells.

## 4. Things in the plan that are ambiguous or look like a problem

1. **Modes at the grid edge** (section 1). Material.
2. **R0 is the same rule as R1 in these data.** The highest `total_umi` is 20,221, so a cell with one Y UMI scores at least ln(1 + 10000/20221) = 0.4018; the lowest non-zero score observed is 0.4064. A one-UMI cell would need more than 102,380 UMIs to fall below 0.093194. R0 and R1 give the same call for all 2,205,786 cells, so R0 adds no separate result. The plan's caveat about units stands, but as written R0 is not a third rule.
3. **R2 (reading A) is almost the same rule as R1.** The threshold lies in the gap between 0 and the lowest non-zero scores. The 205 cells that differ all have exactly one Y UMI and `total_umi` >= 12,382 (cut implied by the threshold: 12,374). 14 are in the 15 primary lines, 184 in the 28 Y-absent lines, 7 in the outside lines, 0 in A549.
4. **"Random 70% (seed 20261127)"** does not name the generator, whether the draw is pooled or per line, or the rounding. See section 3 for the size of the effect.
5. **Grid range.** "From the lowest to the highest value" does not say of which cells; I used the training cells.
6. **M5 unit.** The plan states that lines are the unit of every summary, but the M5 point estimate pools cells, so large lines dominate (NCI-H460 is 126,345 of 603,109 positive cells; SW480 is 139,224 of 1,377,531 negative cells). Not a mistake, but the pooled AUC is not a per-line average.
7. **Wording of the Y-absent set.** "11 male-labelled lines, 15 female-labelled lines, A498 and RKO": A498 has `annotation` = Male in the state table (state "discordant"), so 12 of the 28 carry a Male label; RKO is "Unknown". The total of 28 is right.
8. **Wording of the outside set.** The six names are right, but the two groups overlap: COLO 205 is medium confidence as well as one-arm-high; NCI-H2122 is one-arm-high (Yq) as well as medium confidence; NCI-H596 is low confidence and also "X only" in STR.
9. **The STR criterion never decides membership.** No line passes the expression and confidence criteria and then fails on Amelogenin, in either class. The classes would be the same without the STR table.
10. **Lowest depth bin.** No cell has fewer than 700 UMIs, so "below 1,000" is 700 to 999.

## 5. Input checks and oddities

- `cells_markers.parquet`: 2,205,786 rows; sha256 starts `60ec6da0`, ends `1483` (as in the plan). `partA_local_states.tsv`: starts `dc98d789`, ends `bc22` (as in the plan). Amelogenin table sha256 `41d2c138...dcce` (the plan gives no hash for it).
- 50 lines, 14 plates, every line on all 14 plates. `cell_name` and `cell_line_id` map one to one and agree with the state table.
- Per-line cell counts equal the README table for all 50 lines, and equal `n_vehicle_cells_before_filter` in the state table. They do not equal `n_vehicle_cells` there, which is after Part A's removal of cells on marker counts; the plan uses every cell, so the README counts are the right denominators.
- The table's own `y8` column equals the sum of the 8 gene columns in every row. No negative or missing counts; `total_umi` ranges 700 to 20,221, median 1,842.
- 72.9% of all cells have score 0. No cell has a score between 0 and 0.4064.
- `plate` is a string (`plate1` ... `plate14`), so a plain sort is not numeric; this does not affect any number here.
- The STR table has 1,102 rows, 50 with `in_tahoe` True (32 "X only", 18 "X,Y"); all 50 Tahoe lines have a row.
- Float detail: mathematically tied scores built from three or more non-zero genes could differ in the last bit depending on summation order. Ties at score 0 (the bulk) are exact. The effect on the AUC is far below the digits reported.

## 6. Extras in the JSON beyond what was asked

LOY shares for all 50 lines (`per_line_all_50`), per-line plate ranges for M1 and M2, the full list of modes and valleys for both fits and sigma 1 to 5, thresholds for alternative draws and 20 further seeds, and M1 / M2 under reading B and under the all-cells threshold.
