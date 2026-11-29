# E2. Which genes differ at baseline between male-labelled cell lines that do and do not express Y genes?

Written 27 November 2026, before any expression outcome of this analysis was computed. The hash of this file is recorded in `PLAN_E2.sha256` before the first run. Exploratory and post hoc. Lines are the unit throughout.

## Why this analysis

Fan et al. (XYcellAtlas, Nucleic Acids Research 2026, doi:10.1093/nar/gkag1065) catalogue genes that differ between cells called LOY and cells called Y-intact, and annotate them with enrichment and network analyses. E1 showed that per-cell calls at low depth are mostly sampling. The line is a unit whose Y status Project 59 can call with support from DNA typing. This analysis asks the reference paper's question at that level: among male-labelled cancer cell lines, which autosomal and X-linked genes differ between lines that express Y genes and lines that do not, and does the answer hold in independent lines and in another assay?

## What was already known when this was written

- The published Part A results, including the per-line calls in `C_cellline_sex_labels.tsv` (states from CCLE and from Cell Model Passports RNA-seq).
- Counts of lines by label, state and tissue in that table (inspected to size the design; listed under Data).
- No genome-wide expression comparison by Y state had been computed in this project for these data. The 8 marker genes and XIST defined the states, so they are not outcomes.

## Data

- **Discovery, CCLE.** `CCLE_RNAseq_genes_rpkm_20180929.gct.gz` (56,202 genes by 1,019 lines; gene RPKM). Lines: annotated sex Male, not in a sex-specific lineage, CCLE state XY or Y-lost, and not one of the 50 Tahoe-100M lines. By the label table this is 368 lines (194 XY, 174 Y-lost).
- **Replication A, Cell Model Passports (CMP), other lines.** `rnaseq_latest.csv.gz` from `https://cog.sanger.ac.uk/cmp/download/`. Lines: annotated sex Male, not sex-specific lineage, CMP state XY or Y-lost, CCLE state `not_measured`, not a Tahoe line. These lines are disjoint from the discovery lines and were sequenced by another institute. Record the downloaded file's size and sha256 and compare them with `verification/source_replay/bulk_RNA/sources.json` in the public repository; if the provider's file has changed, say so and continue with the file obtained.
- **Replication B, Tahoe-100M vehicle cells.** `dmso/pseudobulk_counts.parquet`: counts summed over all vehicle cells of each line (all strata, all samples; no cell removed). Lines: the 33 male-labelled lines, grouped by the Part A line call (Y score at or above its cut-off against below). Another assay (single-cell, pseudobulked) and none of these lines is in the discovery set.
- **Same lines, other laboratory (descriptive).** CMP RNA-seq for the discovery lines that CMP also sequenced, with the CCLE state as the grouping.
- Gene chromosome and arm from `Homo_sapiens.GRCh38.110.gtf.gz` (arm from the centromere positions of GRCh38; state the source used). Genes are matched across datasets on the Ensembl gene ID without version, then on symbol.

## Model

- Expression value: log2(RPKM + 1) in CCLE; log2(TPM + 1) in CMP (FPKM if TPM is absent; state which); log2(CPM + 1) in Tahoe.
- Genes tested in a dataset: value of at least 1 (before the log) in at least 20% of the lines of that analysis set. The 8 marker genes and XIST are left out of every test family and reported only as a check of the grouping.
- Tissue: the `tissue` column of the label table (the organ in Tahoe). A tissue enters an analysis set only if it has at least 2 lines in each group; in Tahoe, at least 1 line in each group, because of its size. Report the lines and tissues kept.
- Per gene: ordinary least squares of the expression value on a Y-low indicator (1 = Y-lost / below the cut-off) and tissue fixed effects. The effect is the coefficient of the indicator (log2 units; positive means higher in Y-low lines). Two-sided p from the classical t statistic.
- Multiple testing: Benjamini-Hochberg within a dataset over the autosomal and X-linked genes tested.

## Outcomes

- **G1 (primary).** Number of autosomal and X-linked genes at q < 0.05 in the discovery set; of those, the number **replicated**: same sign and two-sided p < 0.05 in replication A. Also the share expected by chance: the same count after permuting the Y-low label within tissue in replication A (200 permutations, seed 20261127), reported as the mean and 95th percentile.
- **G2. Calibration of the discovery test.** 200 permutations of the label within tissue in the discovery set (seed 20261128): the distribution of the number of genes at q < 0.05, and where the observed number falls.
- **G3. Check of the grouping.** Effects for the 8 marker genes (expected strongly negative) and XIST.
- **G4. Positive control, non-marker Y genes.** All chromosome-Y genes that pass the expression filter other than the 8 markers: effect, p, and the share with a negative effect. They did not define the groups, so they test whether the grouping captures loss of Y expression beyond the markers.
- **G5. Named hypothesis, X gametologs.** RPS4X, DDX3X, KDM5C, KDM6A, EIF1AX, ZFX, USP9X and NLGN4X: effect and p for each, and the mean effect with a p from the within-tissue permutations of G2 (two-sided). The question is whether the X partners are higher, lower or unchanged in lines without Y expression.
- **G6. Size of effects.** Among discovery genes at q < 0.05: the number with an absolute effect above 1 log2 unit (the reference paper's criterion), and the quartiles of the absolute effect.
- **G7. Agreement with Tahoe.** For the replicated genes (and, separately, for all discovery genes at q < 0.05) that are tested in Tahoe: the share with the same sign (exact binomial against one half) and the Spearman correlation of effects.
- **G8. Position.** The replicated genes by chromosome arm, against the arm's share of tested genes (hypergeometric, Benjamini-Hochberg over arms); and the mean discovery effect of all tested genes per arm. Clustering on arms would point to copy-number differences that travel with Y loss.
- **G9. Ploidy as a covariate (sensitivity).** The discovery model with the line's ploidy added (`ploidy_wes`, else `ploidy_snp6`, from `model_list_20240110.csv`): lines with a value, and the number of G1 discovery genes that keep their sign and at least half their effect.
- **G10. Enrichment.** For the replicated genes, higher and lower in Y-low lines separately, if a list has at least 10 genes: hypergeometric tests against the Enrichr libraries `GO_Biological_Process_2023` and `KEGG_2021_Human` (downloaded as text from `https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=...`; record size and sha256), with the tested genes of the discovery set as the background, terms with 10 to 500 background genes, Benjamini-Hochberg within library and direction. Report terms at q < 0.05 with at least 5 genes, or that there are none.
- **G11. Same lines, other laboratory.** Spearman correlation of the discovery effects with the effects from CMP RNA-seq of the same lines, over the genes tested in both.
- **G12. XIST contrast (secondary).** The same pipeline for female-labelled lines, XIST-lost against XX-like: discovery in CCLE, replication A in CMP lines without a CCLE measurement, and G1, G2, G6 and G8 for it. Tahoe has too few XIST-expressing female-labelled lines for a test and is not used.

## What will and will not be concluded

- These are associations between lines. Lines that have lost Y expression differ from lines that keep it in other ways (aneuploidy, age of the line, selection in culture). No gene is called an effect of Y loss. G8 and G9 show how much of the signal travels with copy number.
- A null or small result is reported as such.
- No drug-response outcome is touched.

## Outputs

Write under `results_e2/` in the workspace: one table per dataset with every tested gene (Ensembl ID, symbol, chromosome, arm, effect, standard error, t, p, q, n lines per group), the replicated list, one table per outcome G2 to G12, `e2_summary.json` with every headline number, the line roster of each analysis set, and the hashes of all inputs. Code under `code/`. Do not draw figures.

## Checks

- Hashes and dimensions of every input; the number of lines in each analysis set against the label table.
- A second implementation, written from this plan without sight of the first one's code or results, recomputes G1 (discovery count, replicated count), G3, G4 and G5 for the Y contrast. The two must agree before any number is quoted.
