# E1. How well does a per-cell loss-of-Y call recover cells of known Y status?

Written 27 November 2026, 08:55 EST, before any per-cell outcome of this analysis was computed. The hash of this file is recorded in `PLAN_E1.sha256` before the first run. This is an exploratory, post hoc analysis of a public atlas that Project 59 has already studied.

## Why this analysis

Fan et al. (Nucleic Acids Research 2026, doi:10.1093/nar/gkag1065, "XYcellAtlas") call loss of Y (LOY) in single cells. They sum the expression of nine Y genes per cell, place a threshold at the valley of a kernel density, train a random forest on the labels that threshold gives, and report cell-type-specific "LOY ratios" (the share of cells called LOY). Their Discussion notes that cells with few RNA counts may be called LOY by mistake. Their check of the calls is at the level of samples (27 colorectal tumours), and the classifier's reported test accuracy (0.9938) is measured against labels made from the same features.

Tahoe-100M gives a test their tissue data cannot: every cell is assigned to a cancer cell line by its genotype, without use of Y or XIST expression, and Project 59 has a line-level Y call for each line that agrees with DNA typing. So we can ask how often a per-cell rule of this kind calls LOY in cells from lines that carry and express Y, and how that share moves with sequencing depth.

## What was already known when this was written

- The published Part A results: line states, cut-offs, STR Amelogenin classes (manuscript Table 1, Notes S9 to S14).
- From Notes S11 and S12: among XY lines with at least 1,000 cells, 57% to 82% of cells had a Y UMI (48% in A549); among cells with at least 3,000 UMIs, the share with no Y UMI was 0.35 in A549, 0.04 in NCI-H460 and 0.15 in LoVo; on each plate 5.5% to 9.0% of cells of Y-low lines had some Y UMI.
- So the direction of the main result is known: a rule that reads "no Y UMI" as LOY will call a large share of cells in Y-expressing lines. What is new here is the size of that share under the reference paper's recipe, its dependence on depth in the same cells (thinning), the per-cell discrimination by depth, and a matched autosomal control.
- For this analysis only the schema and row counts of the input tables were inspected. No per-cell score, threshold, ratio or AUC had been computed.

## Data

- `dmso/cells_markers.parquet` (sha256 60ec6da0...1483): 2,205,786 Tahoe-100M vehicle (DMSO_TF) cells that pass the atlas filter, 50 lines, 14 plates, with raw UMI counts for 8 Y genes (RPS4Y1, DDX3Y, KDM5D, UTY, EIF1AY, ZFY, USP9Y, NLGN4Y), total UMIs, and the line the atlas assigned by genotype.
- `partA_local_states.tsv` (sha256 dc98d789...bc22): the frozen line-level calls.
- `figure3_supp_table_amelogenin_by_line.tsv` from the public repository: STR Amelogenin class per line.
- `dmso/six_lines/plate*.parquet`: all genes for the vehicle cells of A549, HT-29, LoVo, NCI-H460, RKO and SW48 (381,695 cells), for the two checks that need other genes.
- Every atlas-passing cell is used. No cell is removed on its marker counts, because that would select on the outcome.

The reference paper's ninth gene, TMSB4Y, is not in the per-cell table. Its effect is measured first in the six lines with all genes. If adding TMSB4Y gives a Y UMI to more than 1% of the cells that otherwise have none, in any of the three Y-present lines among the six (A549, LoVo, NCI-H460), TMSB4Y is re-extracted for all lines and the analysis uses nine genes. Otherwise the analysis uses eight genes and reports the six-line nine-gene comparison.

## Reference classes of lines (fixed here, from published line-level results)

- **Y-present (16 lines):** Y score high, both arm scores high, high confidence, and AMELY detected in the STR profile: A-172, A-427, A549, C32, CHP-212, H4, HepG2/C3A, J82, LoVo, NCI-H460, NCI-H661, SK-MEL-2, SNU-1, SNU-423, SW 1088, hTERT-HPNE.
  - A549 is kept out of the primary set and reported on its own. ATCC's karyotype of its seed stock records loss of Y in 20 of 50 cells, and Part A left its marker-negative cells unresolved. The primary Y-present set therefore has 15 lines.
- **Y-absent (28 lines):** Y score low, both arm scores low, high confidence, and AMELX only in the STR profile, whatever the donor label: 11 male-labelled lines, 15 female-labelled lines, A498 and RKO.
- **Outside both sets (6 lines), reported descriptively:** NCI-H596 and NCI-H2122 (low or medium confidence), HCT15, COLO 205, CFPAC-1 and NCI-H2030 (exactly one arm score high).

Limits of this truth. A line-level call does not prove that each cell of a Y-present line carries Y: a real Y-negative subclone would count here as a wrong call. Results for Y-present lines are therefore upper bounds on the rule's error, and the depth analyses (thinning, the autosomal control) are what separate sampling from biology. A cell assigned to a Y-absent line can be a doublet or misassigned (Note S11), which works against the rule in the other direction.

## Per-cell score and rules

Score: for each cell, each gene's count is scaled to counts per 10,000 UMIs and transformed with log(1 + x) (the Scanpy default the reference pipeline uses); the score is the sum over the Y genes. The reference paper does not state its normalization, so this is our reading of "summed expression".

- **R2, valley rule (primary).** Following the reference recipe: Gaussian kernel density (`scipy.stats.gaussian_kde`, default bandwidth) of the score in the training cells, evaluated on 1,024 points from the lowest to the highest value; smoothing with `scipy.ndimage.gaussian_filter1d` (sigma 2 grid points; sigma 1 to 5 reported as sensitivity); valleys from `scipy.signal.find_peaks` on the negative density; the threshold is the deepest valley between the two tallest modes. A cell below the threshold is called LOY, otherwise WTY. Training cells: a random 70% of the cells of the 15 primary Y-present lines (seed 20261127), the nearest analogue of male normal tissue in which Y is expected. Sensitivity: training on a random 70% of the cells of all 33 male-labelled lines.
- **R1, zero rule.** LOY if the cell has no UMI of any Y gene.
- **R0, published constant.** LOY if the score is below 0.093194, the reference paper's threshold, applied to our score. Reported with the caveat that their units may differ.
- The number of cells that R0, R1 and R2 classify differently is reported.
- **Random forest, as in the reference paper.** `sklearn.ensemble.RandomForestClassifier` with default settings (random_state 20261127), features the per-gene log(1 + CP10K) values, labels from R2, 70% of the training population for fitting and 30% for testing. To bound run time, at most 400,000 cells are drawn for fitting and 200,000 for testing (same seed). Two readings are reported side by side: its accuracy against the R2 labels (the reference paper's evaluation) and its calls against the reference classes.

## Outcomes

Lines are the unit of every summary. Cell-level proportions are not given cell-level confidence intervals as primary results, because cells of a line on a plate are not independent.

- **M1 (primary).** For each of the 15 primary Y-present lines, the apparent LOY ratio: the share of its vehicle cells that R2 calls LOY. Reported per line, with the median, minimum and maximum across lines, and the range across the 14 plates for each line. The same for R1, R0 and the random forest.
- **M2.** For each of the 28 Y-absent lines, the share of cells called WTY. Same summaries.
- **M3. Depth bins.** M1 and M2 within total-UMI bins: below 1,000; 1,000 to 1,999; 2,000 to 3,999; 4,000 to 7,999; 8,000 and above. A line-by-bin value needs at least 100 cells. Beside each observed value, the share of cells expected to have no Y UMI if every cell of the line expressed Y at the line's pooled rate (Poisson, rate = pooled Y UMIs over pooled total UMIs, times the cell's depth, averaged over the cells in the bin).
- **M4. Thinning (same cells, less depth).** Cells with at least 8,000 UMIs from each Y-present line with at least 200 such cells. For target depths 500, 1,000, 2,000 and 4,000, each Y gene's count is thinned with Binomial(count, target/depth) and the remaining UMIs likewise; the score is recomputed and R1 and R2 (threshold fixed from the unthinned training cells) are applied. 20 replicates with seeds 20261127 + replicate. Reported: the LOY ratio of these cells at full depth and at each target, per line and as the median across lines. The spread over replicates reflects thinning only.
- **M5. Discrimination per cell.** The area under the ROC curve of the score for cells of the 15 Y-present against cells of the 28 Y-absent lines, over all cells and within each depth bin. Interval: percentile bootstrap that resamples lines within each class (2,000 draws, seed 20261127). Also the sensitivity and specificity of R2 at each depth bin.
- **M6. The reference paper's own evaluation, reproduced.** Test accuracy of the random forest against R2 labels.
- **M7. Agreement at the level of lines.** Across all 50 lines: Spearman correlation of the R2 LOY ratio with the Tahoe line Y score (same cells), and with the external bulk RNA-seq Y score where the Part A tables give one (other cultures); and the AUC of the LOY ratio for separating lines with and without AMELY. This is the analogue of the reference paper's sample-level validation and shows how well line-level agreement can hold whatever the per-cell error is.
- **M8.** A549 and the 6 lines outside the reference sets: LOY ratio overall and by depth bin, descriptive.
- **M9. Matched autosomal control (six lines with all genes).** In A549, LoVo and NCI-H460: for each of the 8 Y genes, the autosomal genes (chromosomes 1 to 22) whose pseudobulk CPM in that line lies within 10% of the Y gene's. 200 random control sets of 8 genes, one matched to each Y gene (seed 20261127). For each set, the share of cells with no UMI of any of its genes, overall and by depth bin. Reported: where the Y zero share falls in the distribution over control sets (the ratio to the control median, and the share of control sets at or above it). Autosomal genes are present in every cell, so a Y zero share inside the control distribution is what sampling alone gives; a share above it points to heterogeneity beyond sampling. Matching on mean expression does not match burst kinetics, so this is a reference, not a proof. HT-29, RKO and SW48 have no Y expression to match and are not used.

## What will and will not be concluded

- No claim about the reference paper's own data. Their tissue data come from another chemistry and are deeper; results here are given by depth so that they can be read at any depth.
- No claim that a called cell has or lacks a Y chromosome. The rules read RNA.
- No drug-response outcome is touched.
- If M1 is small (median below 0.05) at Tahoe's depth, that is reported as the result. No threshold is tuned after seeing outcomes; any analysis added later is labelled as added.

## Checks

- Row count and the sha256 of each input before use; the per-line cell counts must equal those in the vehicle-cell README.
- A second implementation, written from this plan without sight of the first one's code or results, recomputes M1, M2, the R2 threshold and the overall M5. The two must agree before any number is quoted.
