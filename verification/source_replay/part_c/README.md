# Part C tables

These are the results of the three Part C analyses and the inputs of the [figure scripts](../../../analysis/part_c/note/plotting/) of the follow-up note. [The analysis guide](../../../analysis/part_c/) gives the plans, the code and the findings.

| Folder | Analysis |
|---|---|
| [`percell/`](percell/) | E1: per-cell calls of Y loss in 2,205,786 Tahoe-100M vehicle cells, with depth bins, thinning, ROC curves and the expression-matched autosomal control in A549, LoVo and NCI-H460 |
| [`genes/`](genes/) | E2: per-gene comparisons by Y and by XIST expression, replication, rosters, tissues and the statsmodels check, with the [run notes](genes/NOTES.md) |
| [`within_line/`](within_line/) | E3: depth-matched cells with and without a Y UMI in A549, LoVo and NCI-H460, with control groupings, arms, the pseudoautosomal table and the [run notes](within_line/NOTES.md) |

[`verify.py`](verify.py) uses the Python standard library and runs offline as part of `python3 reproduce.py verify`. It checks every file against [`SHA256SUMS`](SHA256SUMS) and the plans against their hash records. It then recomputes from the tables the per-line, depth-bin, thinning and ROC summaries of E1, the gene counts, pseudoautosomal split, replication and Benjamini-Hochberg q-values of E2, and the Y-gene means, test counts, q-values and pseudoautosomal summaries of E3, and compares them with the summary files.

The per-dataset tables of every tested gene in E2 and the cell roster of E3 are not released; `python3 reproduce.py part-c` writes them.
