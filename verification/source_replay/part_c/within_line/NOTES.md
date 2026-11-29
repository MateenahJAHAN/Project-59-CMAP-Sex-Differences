# E3 notes: choices, deviations and problems

Plan: `plan/PLAN_E3_within_line_A549.md`, sha256 `fefd291c1d0a8194592e534bfa8ee32bac930efd1e642c2510268da0903f8153`. It equals the frozen record in `plan/PLAN_E3.sha256` (frozen 2026-11-27 09:21:08 EST); the script checks this and stops if it does not. Code: `code/e3_within_line.py` (main) and `code/e3_recheck_from_roster.py` (check). Run on 27 November 2026, 51 s on this Mac, Python 3.12.11 with numpy 2.5.4, pandas 3.1.1, scipy 1.18.1, statsmodels 0.15.0 and pyarrow 26.0.1 (run with `python -I`; nothing installed). The full command is in `run_log.txt`.

## Checks that were run

- **Input hashes.** The 14 plate files, `cells_markers.parquet` and `genes.tsv` equal `dmso/MANIFEST.sha256`. The hashes of `gene_chrom.tsv`, the GTF and cytoBand are recorded in `e3_summary.json`.
- **cytoBand download.** Downloaded on 2026-11-27 at 14:36 UTC from `https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cytoBand.txt.gz` to `references/cytoBand.txt.gz`: 12,118 bytes, sha256 `e514e48b0a12a516fd5231b44241a20a282f290bdd6131cadcddc6276ee26082`.
- **Plan check: per-cell values.** Depth (the sum over gene tokens) equals `total_umi`, and the 8-gene Y sum equals `y8`, for all 254,313 cells (A549 60,135, LoVo 67,833, NCI-H460 126,345). Each of the 8 Y gene counts and the `sample` also match. Every cell was read exactly once, and every cell's first entry is the CLS token (token 1, value -2).
- **Entries.** No gene token appears twice in a cell. There are 5 gene entries with value 0; they add nothing to any sum.
- **Pseudobulk sums.** For every line × plate × grouping × group, the summed depth equals the sum of `total_umi` over its cells, and the summed counts equal the summed depth.
- **Determinism.** A second full run into a scratch directory gave byte-identical output files (the run log differs only in timings).
- **Separate recomputation.** `code/e3_recheck_from_roster.py` does not import the main script. It recomputed effect, p and line CPM for 55 gene × line values, straight from the raw plate rows and `roster_cells.tsv.gz`. The largest relative difference is 4e-6, which is the precision the tables are written to (`check_recompute_from_roster.tsv`, `run_log_recheck.txt`).
- **Seeds and matched counts.** The number of matched cells per plate does not depend on the sampling seed, because each bin keeps min(Y-zero, Y-positive) cells; the six Y-based seeds give identical counts. A second implementation that uses the same bins should therefore reproduce the matched counts exactly. Only the identity of the cells drawn from the larger group changes with the seed.

## Points the plan leaves open, and the reading taken

These were fixed before any outcome was computed; they are also listed under `choices` in `e3_summary.json`.

1. **Depth bins.** A cell's bin is floor(log2(depth) / 0.25), so the bin edges sit at multiples of 0.25 on log2(depth), counting from 0. The bins are not anchored at log2(2000), so the first bin above 2,000 UMIs (2,000 to 2,047) is narrower than the others.
2. **Matching random numbers.** Each line and plate gets its own generator, numpy `default_rng(20261127 + plate number)`.
   - Bins are taken in ascending order.
   - In each bin only the larger group is drawn from, with `rng.choice(cells, size=smaller, replace=False)`; cells are listed in `cells_markers.parquet` order.
   - A bin whose groups are the same size, or whose smaller group is empty, makes no draw.
3. **Kept plates and the line pseudobulk.** A plate is kept if it has at least 50 matched cells per group (W7: at least 30). Cells of a dropped plate are not used anywhere. "The line's pseudobulk over all its matched cells" is the sum over kept plates and both groups.
4. **Test family.** It holds the genes with a line CPM of at least 5 over the matched cells, minus that grouping's 8 marker genes.
   - In the Y-based grouping the markers are the 8 Y genes.
   - In a control grouping the markers are its 8 autosomal genes, and the 8 Y genes stay in the family as ordinary genes. They cannot enter W2, which counts autosomal and X genes only, and they enlarge the BH family by at most 8 of about 12,000.
   - The BH family contains every chromosome class (autosome, X, Y, MT, other, unannotated); W2 then counts the autosomal and X genes among them.
5. **Undefined p-values.** A gene whose d has zero variance would be given p = 1. No gene in any grouping needed this.
6. **Bootstrap.** For each line and grouping, `default_rng(20261127).integers(0, n_plates, (2000, n_plates))` is drawn once and used for W1 and for every W4 arm. The interval is the 2.5th to 97.5th percentile.
7. **W2 effect-size counts.** "The number with an absolute effect above 1 and above 0.5" is counted among the genes at q < 0.05 (primary). The count among all tested autosomal and X genes is given as a secondary column (`n_tested_abs_gt1`, `n_tested_abs_gt05`).
8. **W3 control-gene matching.** "Pseudobulk CPM in that line" is read as the CPM over all of the line's vehicle cells, at every depth, as E1 did.
   - Candidates are autosomal genes within ±10% of the Y gene's CPM. The pool sizes are 132 to 711 (`w3_candidate_pools.tsv`), so every set has 8 genes.
   - Set index k runs from 1 to 20, and set k uses seed 20261127 + k.
   - Within a set, one draw is made per Y gene, in the order RPS4Y1, DDX3Y, KDM5D, UTY, EIF1AY, ZFY, USP9Y, NLGN4Y, without reusing a gene.
   - Control groupings use the same matching seed (20261127 + plate) and the same thresholds as the Y-based grouping.
9. **W4 arms.**
   - A gene's arm comes from its midpoint, (start + end) / 2 in the Ensembl 110 GTF, compared with the end of the last p band in UCSC hg38 cytoBand.
   - 62,602 of 62,710 genes have an arm. The 17 unannotated genes have no GTF record, and genes on scaffolds or MT get no arm.
   - An arm is reported for a line if it has at least 30 tested genes in the Y-based grouping; that is 41 arms in every line. The acrocentric short arms, Yp and Yq fall short.
   - Each control grouping uses its own tested genes on the arm. Those counts differ from the Y-based count by at most 12 genes on any arm.
10. **W5 phase.** Phase shares are taken over the matched cells of kept plates, Y-based grouping only.
11. **W6 overlap.** The overlap uses the W2 lists (q < 0.05, autosomal and X). The Spearman correlation runs over all genes in both lines' test families.
12. **W7 sensitivity.** "Wherever at least 5 plates keep 30 matched cells per group" is read as: with a depth of at least 4,000, a plate is kept if it has at least 30 matched cells per group, and W7 is run for a line only if at least 5 plates are kept.
13. **Further seeds.** The five further seed bases are 20261127 + 1000·s for s = 1 to 5, with the plate number added. Only the matching changes; the bootstrap seed stays 20261127.
14. **Reading rule, W2 part.** A W2 gene counts as "also in the controls" if it is at q < 0.05 in either other line's W2 list or in any of the 60 control groupings (20 per line). The count against the line's own 20 control groupings is also given.
15. **Reading rule, "outside the range".** This is read as below the minimum or above the maximum of the 20 control W1 means.

## Additions beyond the plan (no outcome depends on them)

- `markers_y8.tsv`: the 8 markers, "reported apart" as the plan asks. Their effect and t-test p are given without BH.
- `w2_genes.tsv`: the W2 gene list, flagged by presence in the other lines' W2 lists and in the control groupings. `w2_counts.tsv` holds the matching counts plus up and down counts.
- `w6_overlap.tsv`: a LoVo vs NCI-H460 row and a three-line intersection row (`added_beyond_plan` = True).
- `w3_candidate_pools.tsv`; `check_recompute_from_roster.tsv`.

## Things that did not work, or that a reader should know

- **W7 was not run for NCI-H460.** At a depth of at least 4,000, no plate has 30 matched cells per group; the largest is 15 (plate 2). A549 keeps 10 plates (694 matched cells per group) and LoVo 13 (1,060).
- **NCI-H460 drops plates 3 and 7 in the main analysis.** They have 17 and 49 matched cells per group. A549 and LoVo keep all 14 plates.
- **A549's control groupings are smaller than its Y grouping.** Their cells without a UMI of the 8 autosomal genes are fewer than the Y-zero cells. The 20 control groupings match 4,407 to 5,128 cells per group, against 8,539 for the Y-based grouping, and keep 12 to 14 plates. In LoVo the range is 6,453 to 7,391 (Y-based 7,094); in NCI-H460 it is 2,552 to 3,911 (Y-based 3,139). The plan does not adjust for this.
- **The W2 count varies widely across control groupings.** It runs 0 to 1,207 in A549 (median 6), 0 to 1,081 in LoVo (median 15) and 0 to 343 in NCI-H460 (median 71). A few autosomal sets produce large counts. The plan's reading rule uses the gene overlap, not this distribution; both are reported.
- **A549's W1 rests on 4 genes, which are in effect 3 loci.** The genes are PRKY, TXLNGY, LINC00278 and TXLNGY-1. TXLNGY (ENSG00000131002, chrY:19,567,382-19,604,120) and TXLNGY-1 (ENSG00000291033, named TXLNGY in Ensembl 110, chrY:19,567,313-19,606,274) cover the same locus on the same strand, so they are not independent measurements. They were kept because the plan defines W1 genes by chromosome and filter. LoVo has 7 W1 genes and NCI-H460 has 8, and the TXLNGY pair is among them in both.
- **Pseudoautosomal genes count as X.** gene_chrom.tsv and Ensembl place PAR genes on X, although they also have a copy on Y. They therefore count in the "autosomal and X-linked" W2 set and in the Xp arm. This is described here and not acted on:
  - In A549, 22 PAR genes are tested and 9 are at q < 0.05, all with negative effects: CD99, DHRSX, ASMTL, SLC25A6, ENSG00000289007, PLCXD1, CD99P1-1, AKAP17A and CSF2RA.
  - Xp has 176 tested genes in A549, 19 of them PAR genes. Xp is one of the three arms flagged in A549 by W4.
  - In LoVo and NCI-H460 no PAR gene is at q < 0.05.
  - The plan does not mention PAR genes, and no outcome was changed.
  - The count of 22 above was made before the coordinate-based table existed and does not match it. `added_par_genes.tsv`, written afterwards from the GRCh38 coordinates, has 19 PAR genes among the tested genes of A549 (18 in PAR1 and 1 in PAR2), and the manuscript uses that table.
- **NLGN4Y in LoVo is barely expressed** (CPM 1.0 over the matched cells). It is one of the 8 markers by the plan, so it was kept.
- **W4 is a lead only.** By the plan, W4 is described as a lead for a DNA assay; no statement on copy number is made.
