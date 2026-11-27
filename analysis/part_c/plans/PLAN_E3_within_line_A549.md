# E3. Within one cell line, do cells without a Y read differ from cells with one?

Written 27 November 2026, before any outcome of this analysis was computed. The hash of this file is recorded in `PLAN_E3.sha256` before the first run. Exploratory and post hoc. Plates are the replicates.

## Why this analysis

Fan et al. (XYcellAtlas, Nucleic Acids Research 2026, doi:10.1093/nar/gkag1065) report genes that differ between cells called LOY and cells called Y-intact within a cell type. In E1 the cells of NCI-H460 and LoVo without a Y read were what sampling gives (their share matched expression-matched autosomal gene sets at every depth), while A549 had more such cells than sampling gives. That makes a clean test bed: the same comparison run in A549, where some Y-zero cells may be a real Y-negative population, and in two lines where they are not. Whatever the two control lines show is what selecting cells on zero reads produces by itself.

## What was already known when this was written

- E1 (`RESULTS_E1.md`): shares of cells with no Y read by depth in the three lines, and the autosomal control.
- Part A (Notes S12 and S13): the unresolved test of marker-negative cells in A549; ATCC's karyotype of the A549 seed stock records loss of Y in 20 of 50 cells.
- No comparison of other genes between Y-zero and Y-positive cells had been computed.

## Data

`dmso/six_lines/plate*.parquet`: every gene for the Tahoe-100M vehicle cells of A549 (60,135 cells), LoVo (67,833) and NCI-H460 (126,345), 14 plates. Columns `genes` (token ids) and `expressions` (counts); tokens 0 to 2 are special and the first entry of each cell is a CLS token with value -2. Token to gene: `dmso/genes.tsv`; chromosome: `partA_local/gene_chrom.tsv`. Depth is the sum of counts over gene tokens and must equal `total_umi` in `dmso/cells_markers.parquet` (join on `plate` and `BARCODE_SUB_LIB_ID`). No treated cell is used.

## Groups and matching

- Marker genes: RPS4Y1, DDX3Y, KDM5D, UTY, EIF1AY, ZFY, USP9Y, NLGN4Y. A cell is **Y-zero** if it has no UMI of any of them and **Y-positive** otherwise.
- Cells with at least 2,000 UMIs only, so that a zero carries information.
- Depth matching within plate: cells are binned on log2(depth) in bins of width 0.25; in each plate and bin, the larger group is sampled down, without replacement, to the size of the smaller (seed 20261127 + plate number). A plate is used for a line if it keeps at least 50 matched cells per group. Report cells and plates kept.
- Pseudobulk: for each line, plate and group, counts are summed over the matched cells and scaled to counts per million (CPM) of the summed depth.

## Test

- Genes tested in a line: CPM of at least 5 in the line's pseudobulk over all its matched cells. The 8 marker genes are left out of the test family and reported apart.
- Per gene and plate: d = log2((CPM in Y-zero + 1) / (CPM in Y-positive + 1)). Effect: the mean of d over plates. Two-sided p from a one-sample t test of d against zero over plates. Benjamini-Hochberg over the tested genes within the line.

## Outcomes

- **W1 (primary). Non-marker Y genes.** All chromosome-Y genes other than the 8 markers that pass the filter in a line: the effect and p for each, and the mean effect over them with a 95% interval from a bootstrap over plates (2,000 draws, seed 20261127). They are not used to form the groups. If the Y-zero cells of a line are sampling zeros, the mean effect should be near zero; if a share of them lack Y expression altogether, it should be clearly negative. Reported for A549 and for both control lines.
- **W2. Number of genes at q < 0.05** among autosomal and X-linked genes, per line, and the number with an absolute effect above 1 and above 0.5 log2 units.
- **W3. Null from matched autosomal sets, within each line.** The whole procedure (groups, matching, test) repeated with 20 expression-matched autosomal 8-gene sets in place of the Y markers: for each Y gene, an autosomal gene whose pseudobulk CPM in that line is within 10% of the Y gene's, drawn with seed 20261127 + set index, the 8 chosen genes left out of the test. Reported: the distribution over sets of the W2 count, and of the mean effect of the non-marker Y genes (which should be near zero), beside the values from the Y-based grouping.
- **W4. Chromosome arms.** For each line and arm with at least 30 tested genes: the mean effect over the arm's tested genes, with a 95% interval from the bootstrap over plates, for the Y-based grouping and for the 20 control groupings. An arm is flagged if its Y-based mean lies outside the range of all 20 control groupings and its interval excludes zero. A cell population that has lost Y may also differ in copy number elsewhere, which would show as arms shifted in one direction.
- **W5. Cell-cycle phase.** The share of matched Y-zero and Y-positive cells in G1, S and G2M (from `cells_markers.parquet`), per line: selection on zero reads may select on phase.
- **W6. Genes shared between lines.** The overlap of the W2 gene lists between A549 and each control line, and the Spearman correlation of effects over genes tested in both. Genes that differ in every line are a signature of the selection, not of Y.
- **W7. Sensitivity.** W1 and W2 with a minimum depth of 4,000 UMIs (where more of A549's Y-zero cells should be real), wherever at least 5 plates keep 30 matched cells per group.

## How the result will be read (fixed here)

- "A549's Y-zero cells include a population with lower Y expression across the chromosome" only if the W1 mean effect in A549 is negative with an interval that excludes zero, lies below the W1 mean of both control lines, and lies outside the range of A549's 20 control groupings.
- Anything in W2 that also appears in the control lines or in the control groupings is described as an effect of selecting on zero reads.
- No statement about chromosome copy number is made from expression. W4 is described as a lead for a DNA assay.

## Outputs

Write under `results_e3/` in the workspace: per line, a table of every tested gene (symbol, Ensembl ID, chromosome, arm, effect, p, q, plates), the W1 table of Y genes, one table per outcome W2 to W7, the roster of cells and plates kept, and `e3_summary.json` with every headline number. Code under `code/`. Do not draw figures.

## Checks

- The depth and the 8-gene Y sum of every cell must equal `cells_markers.parquet`.
- A second implementation, written from this plan without sight of the first one's code or results, recomputes the matched cell counts, W1 and the W2 counts for the three lines. Sampling within bins may differ between implementations, so agreement is judged on the W1 means and intervals and on the W2 counts to within what replicate seeds give; each implementation reports W1 and W2 for 5 further seeds to show that spread.
