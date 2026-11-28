# Part C: per-cell calls of Y loss (follow-up)

Three analyses that use the Part A measurements. They were made on 27 November 2026, after the fellowship paper was complete, and are reported in a separate [note](../../manuscript/followups/part_c/y_loss_calls.pdf) ([source](note/y_loss_note.tex)), not in the paper. The note covers the per-cell rule and the comparison within a line; the comparison between lines is summarised here. The numbers in this list are read from the [released tables](../../verification/source_replay/part_c/).

- **Per-cell calls of Y loss.** A published per-cell rule, a valley threshold on summed Y-gene expression, was applied to 2,205,786 Tahoe-100M vehicle cells whose line is known. It called a median of 31% of the cells of 15 Y-present lines (high Y score and AMELY in the STR profile) Y-negative (range 18% to 43%). In 28 Y-absent lines it called a median of 3.6% of cells Y-positive. The share follows sequencing depth: among the cells with at least 8,000 UMIs in 9 Y-present lines, the median share called Y-negative was 2% at full depth and 17%, 39%, 62% and 78% after thinning to 4,000, 2,000, 1,000 and 500 UMIs. [Per-line shares](../../verification/source_replay/part_c/percell/e1_lines.tsv) · [Thinning](../../verification/source_replay/part_c/percell/e1_thinning.tsv) · [Summary](../../verification/source_replay/part_c/percell/e1_summary.json)
- **Cells without a Y UMI inside a line.** In A549, 8,539 cells with no UMI of the 8 Y marker genes were matched on depth and plate to as many cells with one. For the 4 other Y genes that passed the expression filter (3 loci), the mean log2 ratio of expression in cells without a Y UMI over cells with one was −2.45 (95% plate-bootstrap interval −2.67 to −2.24), outside the range of 20 groupings by matched autosomal genes (−0.20 to 0.24). All 18 tested genes of pseudoautosomal region 1 were lower, 9 at q < 0.05. In LoVo and NCI-H460 the Y-gene means were −0.16 and −0.19, and no pseudoautosomal gene reached q < 0.05. [Y genes](../../verification/source_replay/part_c/within_line/w1_y_genes.tsv) · [Means and controls](../../verification/source_replay/part_c/within_line/w1_means.tsv) · [Pseudoautosomal genes](../../verification/source_replay/part_c/within_line/added_par_genes.tsv)
- **Genes that differ with Y or XIST expression across lines.** Across 349 male-labelled CCLE lines (180 expressing Y genes, 169 not), 12 of 14,488 tested autosomal and X-linked genes were at q < 0.05. All 12 lie in pseudoautosomal region 1 and are lower in the lines without Y expression; 11 replicated in 147 further Cell Model Passports lines. Across 184 female-labelled lines, the 26 genes at q < 0.05 are all lower in the 83 lines without XIST: 10 in pseudoautosomal region 1, 10 elsewhere on X and 6 autosomal, 4 of them RPS4X pseudogenes. Ten replicated in 62 further lines. [Y genes](../../verification/source_replay/part_c/genes/genes_Y.tsv) · [XIST genes](../../verification/source_replay/part_c/genes/genes_XIST.tsv) · [Counts](../../verification/source_replay/part_c/genes/genes_summary.json)

![Genes that differ between cell lines with and without Y-gene or XIST expression, and their replication in other lines](note/figures/genes_between_lines.png)

These analyses are exploratory. The plan files are numbered E1 (per cell), E2 (between lines) and E3 (within a line); the numbers are unrelated to the Part B estimands E1 to E5 of the paper's supplement. Each plan was written and its SHA-256 recorded before the analysis was first run; the plans were not registered with a third party. E2 has one addendum that fixes which Cell Model Passports rows are used. It was hashed after that file had been inspected for its columns, sources and missing values, and before either implementation had computed a comparison from it. Five additions were made after the planned runs and are descriptive: in E1, the correlation with the EmeraldBay Y score and the AUC averaged over pairs of lines; in E2, the per-gene figure tables with their pseudoautosomal flag ([`e2_plot_tables.py`](genes/e2_plot_tables.py)); in E3, the pseudoautosomal table ([`e3_par_genes.py`](within_line/e3_par_genes.py)) and, on 28 November, the genes specific to each line ([`e3_line_specific_genes.py`](within_line/e3_line_specific_genes.py)), which test whether the cells without a Y UMI could be cells of another line. Each analysis has a second implementation, written from the plan without sight of the first. For E2 it covers the Y contrast. For E3, which draws cells at random, its values lie within the spread of further draws.

## How this was produced

Mateenah Jahan and Marouen Ben Guebila are the authors of the fellowship paper. These analyses were requested by a project coordinator who is not an author of that paper. They were carried out with Claude Code (Anthropic), which wrote the plans and the code, ran the analyses, drew the figures and drafted the note. The note is prepared for the authors' review and carries no author names until they have reviewed it.

## Note and figures

`python3 reproduce.py part-c-note --work ../p59-run` draws the three figures with the [plotting scripts](note/plotting/) and typesets the [note](note/y_loss_note.tex) under `part-c-note/`. It uses the tables of a `part-c` run in that work directory, or the released tables if there is none, and requires uv and Tectonic.

## Run

After `part-a` and `part-b` have finished in the same work directory, run from the repository root:

```sh
python3 reproduce.py part-c --work ../p59-run
```

The launcher installs [the pinned packages](requirements.txt) with Python 3.12.11 and calls [`run.py`](run.py). The runner checks the four plan files against their hash records, runs E1, E2 and E3, and writes them to `results/part_c/percell/`, `genes/` and `within_line/`. It then compares every released table with its regenerated copy byte for byte. It accepts a difference only in the input paths a summary records, or a relative difference of at most 10⁻⁵ in a number, and stops otherwise; `results/part_c/comparison_<analysis>.json` lists the outcome for each file. A run replaces its own folder under `results/part_c/`. To run one analysis, call the runner with the environment's Python and `--only percell`, `--only genes` or `--only within_line`. On a 16-core Mac the three took 34 s, 61 s and 70 s.

| Input | Path under the work directory | Written by |
|---|---|---|
| Vehicle cells: per-cell marker counts, pseudobulk counts and groups, gene list, all genes of six lines | `tahoe/dmso/cells_markers.parquet`, `pseudobulk_counts.parquet`, `pseudobulk_groups.tsv`, `genes.tsv`, `six_lines/plate1.parquet` to `plate14.parquet` | `part-a` |
| Line calls and gene chromosomes | `results/tahoe/latest/partA_local_states.tsv`, `gene_chrom.tsv` | `part-a` |
| STR Amelogenin classes, EmeraldBay line states | `results/str/figure3_supp_table_amelogenin_by_line.tsv`, `results/F1/F1_emerald_states.tsv` | `part-a` |
| Bulk RNA label table | `results/C/C_cellline_sex_labels.tsv` | `part-a` or `part-b` |
| CCLE expression, Cell Model Passports list and RNA-seq (1.17 GB), Ensembl 110 GTF | `sources/CCLE_RNAseq_genes_rpkm_20180929.gct.gz`, `model_list_20240110.csv`, `rnaseq_latest.csv.gz`, `Homo_sapiens.GRCh38.110.gtf.gz` | `part-a` or `part-b` |
| UCSC hg38 cytoBand, Enrichr `GO_Biological_Process_2023` and `KEGG_2021_Human` | `sources/cytoBand.txt.gz`, `GO_Biological_Process_2023.txt`, `KEGG_2021_Human.txt` | `run.py`, which downloads them and stops if the size or SHA-256 differs from the copies used |

Three inputs come from the repository. No stage writes the table of Tahoe against bulk RNA-seq patterns, so E1 reads the [released table](../../verification/source_replay/part_a/tables/patterns_tahoe_bulk.tsv). The line calls of a run differ from the [released calls](../../verification/source_replay/part_a/tables/partA_local_states.tsv) only in the time the Cellosaurus record was read; the runner checks that and then gives the analyses the released file, whose SHA-256 the E1 plan records. E3 checks its vehicle-cell inputs against the hashes in the [Part A reduction receipt](../../verification/source_replay/part_a/receipts/tahoe_aggregate_comparison.json).

## Files

| File | Contents |
|---|---|
| [`note/`](note/) | The follow-up note: its [source](note/y_loss_note.tex), [build script](note/build.py), [plotting scripts](note/plotting/) and [figures](note/figures/) |
| [`plans/`](plans/) | The plans [E1](plans/PLAN_E1_percell_Y_calls.md), [E2](plans/PLAN_E2_genes_by_Y_expression.md) with [addendum 1](plans/PLAN_E2_addendum_1.md), and [E3](plans/PLAN_E3_within_line_A549.md), and their SHA-256 records with the time each was frozen |
| [`percell/e1_percell.py`](percell/e1_percell.py) | E1 outcomes M1 to M8: reference classes, the three rules and the random forest, per-line and per-plate shares, depth bins, thinning and per-cell AUC |
| [`percell/e1_six_lines.py`](percell/e1_six_lines.py) | E1 outcome M9 and the ninth Y gene: TMSB4Y and the expression-matched autosomal control in A549, LoVo and NCI-H460 |
| [`genes/e2_analysis.py`](genes/e2_analysis.py), [`genes/e2_lib.py`](genes/e2_lib.py) | E2 outcomes G1 to G12: line sets, per-gene regression with tissue effects, Benjamini-Hochberg, permutations, replication, ploidy, arms and enrichment |
| [`genes/e2_plot_tables.py`](genes/e2_plot_tables.py) | Added after the planned run: the per-gene tables `genes_Y.tsv` and `genes_XIST.tsv` with a pseudoautosomal flag, and `genes_summary.json` |
| [`within_line/e3_within_line.py`](within_line/e3_within_line.py) | E3 outcomes W1 to W7: depth matching per plate, per-gene tests over plates, control groupings, arms, phase, overlap and the depth sensitivity |
| [`within_line/e3_par_genes.py`](within_line/e3_par_genes.py) | Added after the planned run: the pseudoautosomal genes of the per-line tables |
| [`within_line/e3_line_specific_genes.py`](within_line/e3_line_specific_genes.py) | Added after the planned run: for each line, the tested genes with at least 20 CPM in the line and at least ten times the mean of the other 49 lines, with their differences between cells without and with a Y UMI |
| [`within_line/e3_recheck_from_roster.py`](within_line/e3_recheck_from_roster.py) | Recomputes 55 gene-by-line differences, p-values and CPMs from the raw plate rows and the cell roster |
| [`independent/`](independent/) | The second implementations, their notes and results: [E1](independent/percell/NOTES.md) (classes, score, threshold, shares and AUC), [E2](independent/genes/NOTES_E2.md) (the Y contrast) and [E3](independent/within_line/NOTES_E3.md) (matched cells, W1 and W2) |

The second implementations are records and are not run by `run.py`; each takes its input paths as arguments. E1's gave the same threshold (0.5922864; [its results](independent/percell/independent_results.json)) and per-line shares within 5 × 10⁻⁷ ([comparison](independent/percell/comparison_partial.json)). E2's found the same 12 genes, with differences within 5 × 10⁻⁷ ([comparison](independent/genes/comparison.json)). E3's matched the same number of A549 cells per group (8,539) and found the same 4 Y genes; it draws different cells from the larger group, and its A549 mean was −2.48 ([results](independent/within_line/independent_results_e3.json)).

The notes beside the results name the folders of the workspace where the analyses were first run: `plan/` is now `plans/`, `code/` is split into `percell/`, `genes/` and `within_line/`, `results/`, `results_e2/` and `results_e3/` are the three folders of the [released tables](../../verification/source_replay/part_c/), and `independent_check*/` is `independent/`. The [E2 notes](../../verification/source_replay/part_c/genes/NOTES.md) and [E3 notes](../../verification/source_replay/part_c/within_line/NOTES.md) list every choice the plans left open and every deviation.
