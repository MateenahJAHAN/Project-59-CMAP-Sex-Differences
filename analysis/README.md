# Analysis code

| Study | Question | Code and inputs |
|---|---|---|
| Manuscript Part A | Which cell lines express Y-linked transcripts or XIST? How well do the calls agree across datasets? | [Acquisition and analysis](part_a/) · [Tahoe marker caller](tahoe/) · [Released expression states and attribution](data/) · [Source comparisons](../verification/source_replay/part_a/) |
| Manuscript Part B | Within a cell lineage, does the drug response differ with the measured markers? | [LINCS input preparation and permutation model](lincs/) · [Panel, control and calibration results](../verification/source_replay/part_b/) · [Power simulation](../verification/source_replay/power/) |
| Follow-up on per-cell calls of Y loss (Part C) | How often does a published per-cell rule for Y loss call cells of lines that express Y genes Y-negative? Do cells without a Y UMI in A549 differ from cells with one? Which genes differ with Y or XIST expression across lines? | [Note](../manuscript/followups/part_c/y_loss_calls.pdf) · [Plans, code and figures](part_c/) · [Released tables and checks](../verification/source_replay/part_c/) |
| Later Tahoe study | Do the baseline markers persist in treated cultures, and do responses repeat across plates? | [Marker persistence, COLO 205 assays and repeat-plate analyses](marker_stability/) |

The earlier [CMap–GTEx screens and FAERS comparison](../fellowship/README.md) have their own phase records. The [reproduction guide](../REPRODUCING.md) gives the command for each study.
