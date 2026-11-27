# Paper and figures

**Sex-chromosome expression and annotated donor sex in drug-perturbation cell lines**

Mateenah Jahan and Marouen Ben Guebila

[Paper](manuscript.pdf) · [Supplement](supplement.pdf) · [Manuscript source](manuscript.tex) · [Supplement source](supplement.tex)

Supplementary Table S1 contains 1,694 line–source records for 1,123 distinct cell lines. The [public atlas subset](../analysis/data/) contains 102 rows. The Part A command in the [reproduction guide](../REPRODUCING.md) writes the complete table to `results/supplement/supplementary_table_S1.tsv` under the work directory, using the original providers’ data.

| Figure | What it shows | Numerical source |
|---|---|---|
| [Graphical abstract](figures/graphical_abstract.pdf) | Data, measurement, findings and the released table at a glance | [Content](plotting/graphical_abstract.json) · [Tahoe line calls](../verification/source_replay/part_a/tables/partA_local_states.tsv) |
| [1. Study design](figures/fig1_design.pdf) | Expression-state measurement and the within-lineage drug comparison | [Schematic source](plotting/fig1_design.py) |
| [2. Donor annotation and expression](figures/fig2_label_vs_pattern.pdf) | Marker expression by cell line and donor label | [Tahoe tables](../verification/source_replay/part_a/tables/) |
| [3. Agreement across datasets](figures/fig3_agreement.pdf) | Independent RNA measurements and donor labels for the same lines | [Per-line comparisons](../verification/source_replay/figures/rebuilt_plot_data/fig3_agreement_plotted.tsv) |
| [4. Drug response](figures/fig4_partB.pdf) | Within-lineage permutations and pooled response-size intervals | [30,000 permutation draws](../verification/source_replay/part_b/figure4_nulls.tsv.gz) · [Intervals](../verification/source_replay/part_b/figure4_intervals.tsv) |
| [5. Per-cell calls of Y loss](figures/fig5_percell.pdf) | A published per-cell rule applied to vehicle cells of known line: threshold, discrimination by depth, share called per line, thinning and an autosomal control | [Per-cell tables](../verification/source_replay/part_c/percell/) |
| [6. Genes by Y or XIST expression](figures/fig6_genes.pdf) | Differences between cell lines with and without Y-gene or XIST expression, and their replication in other lines | [Per-gene tables](../verification/source_replay/part_c/genes/) |
| [7. Cells without a Y UMI in one line](figures/fig7_within_line.pdf) | Other Y genes, pseudoautosomal genes and the number of genes called different in A549 and two control lines | [Within-line tables](../verification/source_replay/part_c/within_line/) |
| [S1. Background RNA](figures/figS1_ambient.pdf) | Plate background and marker detection in individual cells | [Tahoe summary tables](../verification/source_replay/figures/source_data/) |
| [S2. A549](figures/figS2_a549.pdf) | Depth dependence and agreement of marker-negative fractions across cultures | [Depth curve](../verification/source_replay/part_a/tables/partA_local_depth_curve.tsv) · [Paired estimates](../verification/source_replay/part_a/tables/A3_pairs.tsv) |
| [S3. Sensitivity to planted effects](figures/figS3_power.pdf) | Detection rates and intervals under within-lineage relabelling | [Assignment records and recount](../verification/source_replay/power/) |

From the repository root, run `python3 reproduce.py paper --work ../p59-run`. This draws all ten figures and the graphical abstract and typesets both documents under `../p59-run/paper/`. It requires uv and Tectonic. Tectonic downloads its TeX bundle on first use. The release used Tectonic 0.15.0 and Arial for figures. Helvetica and DejaVu Sans are fallbacks on systems without Arial. To preserve the original fonts on such a system, run `python3 manuscript/build.py --use-released-figures --out ../p59-typeset` with Tectonic on your PATH.

With PyMuPDF installed, `python3 manuscript/compare_build.py --build ../p59-run/paper-from-run` compares the text, link targets and rendered pages of both PDFs and every figure against the release. The report identifies each changed page and records PDF byte equality separately. All 27 manuscript pages, 42 supplement pages and 105 link annotations matched at 144 dpi, and all eleven figure PDFs matched byte-for-byte. The release was typeset with `SOURCE_DATE_EPOCH=1795798800`; with that setting the rebuild also reproduces both PDFs byte-for-byte. [Full comparison](../verification/source_replay/manuscript_review/portable_build.json)

The [fellowship phases](../fellowship/README.md) document the analyses that preceded this paper. The [treated-culture follow-up](followups/marker_stability/marker_stability.pdf) has its own study design and authorship.
