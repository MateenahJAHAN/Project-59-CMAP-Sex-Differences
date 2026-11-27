# E2 notes: choices, ambiguities and deviations

Plan: `plan/PLAN_E2_genes_by_Y_expression.md` (sha256 0bd5a8d8f9cefc43ca1f96c6754f1f877883958fc36698ec31bf58713d01062b, equal to `plan/PLAN_E2.sha256` and to the frozen copy). Addendum 1: `plan/PLAN_E2_addendum_1.md` (sha256 7dd0cbb50d6211e91965b1f2bbe4d77709720ecc5dc0fc55d509d65be7421e33, equal to `plan/PLAN_E2.sha256`), applied.

Code: `code/e2_analysis.py` (driver) and `code/e2_lib.py` (shared functions). Interpreter `python -I` (Python 3.12.11, numpy 2.5.4, pandas 3.1.1, scipy 1.18.1, statsmodels 0.15.0, pyarrow 26.0.1). Nothing installed.

## Section A. Choices fixed before the first full run

These were written into the code and into this section before any expression outcome was computed. The only things looked at beforehand were file layouts, line counts by label/state/tissue in the label table, and the composition of the CMP file by `data_source`, `duplicate` and missing values (to apply addendum 1).

### Lines and groups
1. Discovery (Y): label table, `annotated_sex == Male`, `sex_specific_lineage == False`, `ccle_state` in {XY, Y-lost}, `RRID` not among the 50 Tahoe `cellosaurus_id`s. Y-low indicator = 1 for Y-lost. 368 lines before the tissue rule, as the plan says.
2. Replication A (Y): same, but `cmp_state` in {XY, Y-lost} and `ccle_state == not_measured`. 162 lines before the tissue rule.
3. Tahoe (Y): the 33 lines with `annotation == Male` in `partA_local_states.tsv` (the plan's "33 male-labelled lines"). Grouping by `y_high` (True = at or above the cut-off = Y-expressing; False = Y-low). Tissue = `organ`. Note: of these 33, 31 are `Male` in the label table, hTERT-HPNE (CVCL_C466) is not in the label table and one line is `conflict` there (see roster `e2_roster_tahoe_Y.tsv`, column `label_table_annotated_sex`). The Tahoe annotation column was used as written, because it is the label the plan's count of 33 refers to.
4. Same lines, other laboratory (G11): the discovery lines that remain after the discovery tissue rule and that have Sanger-sourced CMP rows (addendum rule 4), grouped by CCLE state; the tissue rule (at least 2 lines in each group) is applied again to this subset, because the plan applies it to every analysis set.
5. XIST contrast (G12): as 1 and 2 with `annotated_sex == Female`, states {XIST-lost, XX-like}; indicator = 1 for XIST-lost. Sex-specific lineages are excluded, as in the Y contrast ("the same pipeline").
6. Tissue rule: a tissue enters a set only if it has at least 2 lines in each group (at least 1 in Tahoe); lines of other tissues are removed from that set entirely. The expression filter is computed on the lines that remain.

### Expression values
7. CCLE: log2(RPKM + 1). Filter: RPKM >= 1 in at least 20% of the set's lines.
8. CMP (addendum 1): per model, Sanger-sourced rows if any, else Broad-sourced; `rsem_tpm` averaged over repeated rows of a (model, gene) in the chosen source (one model, SIDM00096, has two Broad rows per gene; no Sanger-sourced model has repeated rows); then log2(TPM + 1). TPM is present, so FPKM is not used. The `duplicate` flag is not used. Filter: mean TPM >= 1 in at least 20% of the set's lines. Genes are keyed by CMP `gene_id` (unique; one Ensembl id and one symbol each).
9. CMP missing values: Broad-sourced rows have no `rsem_tpm` for 247 genes (small RNAs: snoRNAs, 5S and U6 pseudogenes, miRNAs) and the Broad dataset covers 36,686 genes against 41,122 for Sanger. A gene with a missing value in any line of a set is not fitted and not tested in that set (the per-gene OLS needs every line). The number of such genes per set is in `e2_summary.json` (`genes_not_fitted_missing_values`).
10. Tahoe: counts summed over plates, samples and all strata per line (no cell removed); CPM = count / (sum of all gene-token counts of the line) x 1e6; log2(CPM + 1). Filter: CPM >= 1 in at least 20% of the set's lines. The library sizes were checked against the summed UMIs of `pseudobulk_groups.tsv` (equal for all 50 lines).

### Model and multiple testing
11. Per gene, OLS of the log value on the indicator and a full set of tissue dummies (equivalent to intercept + tissue fixed effects). Fitted by projecting the tissue dummies out of expression and indicator with one QR decomposition per set and regressing residual on residual; residual df = n - n_tissues - 1. Two-sided p from the t distribution.
12. Test family per dataset: genes that pass the filter, whose chromosome is 1-22 or X, excluding the 8 markers and XIST. BH within that family. Chromosome-Y genes, mitochondrial genes and genes without a chromosome are written to the per-dataset tables (they pass the filter) but have no q.
13. The 8 markers and XIST are fitted in every set regardless of the filter and reported in G3 (with a column saying whether they pass the filter); they are never in a family.

### Gene annotation and matching
14. Chromosome and coordinates from `Homo_sapiens.GRCh38.110.gtf.gz` gene records: first on Ensembl gene id without version, then on symbol if the symbol occurs exactly once in the GTF; otherwise unannotated (not in any family).
15. Arm: gene midpoint (start + end) / 2 against the centromere boundary of GRCh38 taken from the UCSC hg38 `cytoBand.txt.gz` (`references/cytoBand.txt.gz`; the boundary is the end of the p-arm `acen` band = start of the q-arm `acen` band). Midpoint < boundary = p arm.
16. CCLE rows with `ENSGR` ids (46; GENCODE v19 copies of pseudoautosomal genes on Y) do not match a GTF id; their symbol occurs twice in GTF 110 (X and Y copies), so they stay unannotated and are in no family.
17. Matching across datasets (CCLE gene to CMP gene, CCLE gene to Tahoe gene): Ensembl id without version (ids that occur once in the target), then, for genes unmatched on both sides, symbol when the symbol occurs once in each dataset. A discovery gene is "tested" in another dataset when its match exists and passes that dataset's filter.

### Outcomes
18. G1: discovery genes = family genes at q < 0.05. Replicated = matched gene tested in replication A, same sign, two-sided p < 0.05. Chance: 200 within-tissue permutations of the replication A indicator (seed 20261127), counting the same quantity for the same discovery genes; mean and 95th percentile (numpy linear interpolation). An empirical p ((1 + #perm >= observed) / 201) is also given.
19. Permutation scheme (G1, G2): `numpy.random.default_rng(seed)`; for each permutation, for each tissue in sorted order, the indicator values of that tissue's lines are permuted with `rng.permutation`.
20. G2: 200 within-tissue permutations of the discovery indicator (seed 20261128); BH over the same family in each permutation; count q < 0.05. Position of the observed count: empirical p (1 + #perm >= observed) / 201 and the percentage of permutations below it.
21. G3: effects of the 8 markers and XIST in every set (both contrasts).
22. G4: chromosome-Y genes (by GTF 110) that pass the filter, other than the 8 markers, in discovery, replication A and Tahoe; effect, p, share with negative effect.
23. G5: the 8 gametologs are fitted in discovery whether or not they pass the filter; mean of the 8 effects; two-sided permutation p = (1 + #(|mean_perm| >= |mean_obs|)) / 201, using the same 200 permutations as G2. Replication A and Tahoe effects are listed alongside, descriptively.
24. G6: among discovery q < 0.05 genes, number with |effect| > 1 and quartiles of |effect| (numpy linear interpolation).
25. G7: genes (replicated; and all discovery q < 0.05) whose Tahoe match passes the Tahoe filter: share with the same sign as discovery, exact two-sided binomial test against 0.5 (`scipy.stats.binomtest`), Spearman correlation of discovery and Tahoe effects.
26. G8: background = discovery family genes (all have an arm); per arm, hypergeometric upper tail P(X >= k) for the number of replicated genes on the arm, BH over all arms with at least one tested gene; mean (and median) discovery effect of the arm's tested family genes. The counts of replicated genes higher and lower in Y-low lines per arm are listed descriptively; the test uses all replicated genes together, as written.
27. G9: ploidy = `ploidy_wes`, else `ploidy_snp6`, from `model_list_20240110.csv` joined on `model_id`; discovery lines (after the tissue rule) with a value; model = indicator + tissue dummies + ploidy (tissues are not re-filtered). A G1 discovery gene "keeps its sign and at least half its effect" when adjusted effect / original (full-set G1) effect >= 0.5.
28. G10: lists = replicated genes higher and lower in Y-low lines; run only if a list has at least 10 genes. Background = discovery family genes (the genes among which the replicated list could arise). Symbols: GTF 110 gene name when annotated, else the CCLE symbol. Terms kept if they have 10 to 500 background genes; one-sided hypergeometric P(X >= k); BH within library and direction; reported terms: q < 0.05 and at least 5 overlapping genes. Library lines parsed as `term<TAB><TAB>gene<TAB>gene...` (any `,weight` suffix dropped).
29. G11: Spearman correlation of discovery effects with same-lines CMP effects over family genes (discovery family) whose CMP match passes the filter in the same-lines set. The correlation over discovery q < 0.05 genes is added as a descriptive line.
30. G12: same pipeline for the XIST contrast; G1 with seed 20261127 and G2 with seed 20261128 (the plan gives no separate seeds); G6 and G8 as above. G3 rows for the XIST contrast are included in the G3 table as the grouping check.
31. Check against statsmodels: for each of the six analysis sets, 5 family genes drawn with `default_rng(0)` plus RPS4Y1 and XIST, and 3 genes of the G9 ploidy model; fit with `statsmodels.api.OLS` (intercept, indicator, tissue dummies with the first level dropped, plus ploidy for G9); largest absolute differences in `e2_summary.json` and `e2_check_statsmodels.tsv`.

## Section B. What happened in the run

Single full run, 27 November 2026, about 950 s (the CMP CSV load and reshaping took about 15 minutes). Command:

```
cd <workspace>
R=<earlier reproduction folder>
python -I code/e2_analysis.py \
 --labels $R/portable_part_a/results/C/C_cellline_sex_labels.tsv \
 --ccle $R/bulk_RNA/data/C/CCLE_RNAseq_genes_rpkm_20180929.gct.gz \
 --cmp <data>/bulk_cmp/rnaseq_latest.csv.gz \
 --model-list $R/bulk_RNA/data/C/model_list_20240110.csv \
 --tahoe-states <data>/tahoe/partA_local/partA_local_states.tsv \
 --tahoe-pb <data>/tahoe/dmso/pseudobulk_counts.parquet \
 --tahoe-genes <data>/tahoe/dmso/genes.tsv \
 --tahoe-groups <data>/tahoe/dmso/pseudobulk_groups.tsv \
 --gtf $R/part_a/results/downloads/ensembl/Homo_sapiens.GRCh38.110.gtf.gz \
 --cytoband references/cytoBand.txt.gz \
 --go references/enrichr/GO_Biological_Process_2023.txt --kegg references/enrichr/KEGG_2021_Human.txt \
 --plan plan/PLAN_E2_genes_by_Y_expression.md --addendum plan/PLAN_E2_addendum_1.md --out results_e2
```

### Inputs
- All input sizes and sha256 are in `e2_summary.json` (`inputs`) and `e2_run.log`.
- CMP `rnaseq_latest.csv.gz`: 1,168,024,092 bytes, sha256 b160cc09fa6b46ebcdf81daedba60ee7283612851848539a70050704f7c9a48d. Equal to `verification/source_replay/bulk_RNA/sources.json` (same bytes, same hash): the provider's file has not changed. Read only after `DOWNLOAD_COMPLETE` existed.
- CCLE GCT (954c9423...) and `model_list_20240110.csv` (9e4d3cd2...) are equal to the hashes in the same `sources.json`. Tahoe `pseudobulk_counts.parquet`, `genes.tsv` and `pseudobulk_groups.tsv` are equal to `MANIFEST.sha256`; `partA_local_states.tsv` is equal to `partA_local_states.sha256`.
- `references/cytoBand.txt.gz` was already in the workspace (put there by another agent) and was reused, not downloaded again: 12,118 bytes, sha256 e514e48b0a12a516fd5231b44241a20a282f290bdd6131cadcddc6276ee26082 (UCSC hg38 `cytoBand.txt.gz`).
- Enrichr libraries, downloaded 27 November 2026 from `https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=...` into `references/enrichr/`: `GO_Biological_Process_2023.txt` 1,374,880 bytes, sha256 4be7e1b5ed62ab3a8a4837743fa8c9520fc572c5d28dcad8478ed136189908b9 (5,407 terms); `KEGG_2021_Human.txt` 209,631 bytes, sha256 566763b3402ee1f06612cc48b57e2a0f3f92a9a9e7d1871cc2da9f940e2d609a (320 terms).

### Addendum 1 applied
- The CMP file was loaded once for inspection only (composition by `data_source`, `duplicate`, missing TPM), before the addendum arrived; no expression outcome was computed from that load (a temporary parquet copy was kept in the session scratchpad, outside the workspace, and is not used by the pipeline). The analysis applies the addendum rule as written.
- In the file, each model has rows from one source, or Sanger rows plus Broad rows flagged `duplicate = t` (159 label-table models). The Part A rule that defined `cmp_state` (drop `t` rows where an `f` row exists) therefore picks the same source as the addendum for every label-table model, so the grouping and the expression values come from the same rows. No label-table model has repeated rows of a gene within the chosen source (SIDM00096, the one model with repeated rows, is not in the label table).
- Label-table models with CMP rows: 1,078 (Sanger 398, Broad 680).
- Lines by source: replication A (Y) 146 Sanger, 1 Broad (LC-1-sq-SF, SIDM01226, Lung, Y-lost). So replication A is not entirely sequenced by another institute: one of its 147 lines is Broad-sourced. Replication A (XIST) 62 Sanger. Same lines (G11) 17 Sanger (by rule).

### Consequences of choices that were fixed in advance
- Choice 9 (genes with any missing value are not fitted): because of the single Broad-sourced line, 4,728 CMP genes were not fitted in replication A (Y), against 23 in the all-Sanger sets. A side check (matching the discovery family alone) found that only 5 of them match discovery family genes. 13,572 of the 14,488 discovery family genes are tested in replication A (from `e2_plot_data/discovery_vs_replication_Y.tsv`); all 12 G1 discovery genes are tested there.
- Choice 4: only 31 discovery lines (after the discovery tissue rule) have Sanger-sourced CMP rows; the other CMP rows for discovery lines are Broad-sourced. After the tissue rule, the G11 set is 17 lines (10 XY, 7 Y-lost) in 2 tissues (Haematopoietic and Lymphoid, Large Intestine), residual df 14. G11 is therefore small.
- Choice 22 (G4 by GTF chromosome): the discovery list of non-marker Y genes includes three processed pseudogenes (EIF4A1P2, PSMA6P1, CD24P4) with effects near zero; they were kept because the plan says "all chromosome-Y genes that pass the expression filter".
- Choice 23 (G5): NLGN4X does not pass the discovery filter; it is in the mean of the 8 as decided.
- Choice 28 (G10): the higher-in-Y-low replicated list has 0 genes, so it was not run; the lower list has 11 genes and was run.

### Facts about the results that a reader needs (descriptive, from the output tables and the GTF)
- All 12 G1 discovery genes (Y contrast) are annotated to chromosome X by GTF 110 and lie between X:276,322 and X:2,741,309, that is inside pseudoautosomal region 1 (which ends at X:2,781,479 in GRCh38). These genes have copies on Y; in CCLE (GENCODE v19 ids) and in GTF 110 their primary ids are the X ones, so by the plan's definition they count as X-linked. All are lower in Y-low lines.
- In the XIST contrast, 26 discovery genes: 20 on X (10 of them in PAR1 by the same coordinates) and 6 autosomal (4 RPS4X pseudogenes, RPS4XP2, RPS4XP3, RPS4XP6, RPS4XP14, plus MLF2 and LRRC41). All 26 are lower in XIST-lost lines. The 4 pseudogenes were matched to CMP genes but do not pass the CMP filter. The 10 replicated XIST-contrast genes are all on X (8 Xp, 2 Xq): KDM5C, GTPBP6, SLC25A6, JPX, RPS4X, DHRSX, KDM6A, ZBED1, EIF1AX, ASMTL-AS1.
- G2 (Y): 191 of the 200 permutations give 0 genes at q < 0.05, but two give 21 and 76; empirical p of the observed 12 is 3/201 = 0.0149.
- G1 chance (Y): mean 0.215, 95th percentile 1, maximum 8 (one permutation).
- Check against statsmodels: 45 fits (6 sets x 7 genes + 3 genes of the ploidy model); largest absolute difference in t 3.9e-13, in effect 1.5e-14, in p 3.2e-14.

### Not done or not possible
- Nothing in G1 to G12 was skipped, except G10 for the higher-in-Y-low list (0 genes, below the 10-gene minimum, as the plan says).
- The plan's check "a second implementation ... must agree before any number is quoted" has not been done by this implementation; the numbers here should not be quoted until the comparison with `independent_check_e2/` is made.
