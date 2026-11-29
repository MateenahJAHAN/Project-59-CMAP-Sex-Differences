# Sex-chromosome expression and annotated donor sex in drug-perturbation cell lines

Mateenah Jahan and Marouen Ben Guebila · Fatima Fellowship, Project 59

<a id="manuscript-and-figures"></a>
<a id="current-status"></a>

**[Manuscript (PDF)](manuscript/manuscript.pdf) · [Supplement (PDF)](manuscript/supplement.pdf) · [Figures and source data](manuscript/README.md) · [Reproduce the study](REPRODUCING.md)**

[![Verify published results](https://github.com/MateenahJAHAN/Project-59-CMAP-Sex-Differences/actions/workflows/reproduction.yml/badge.svg)](https://github.com/MateenahJAHAN/Project-59-CMAP-Sex-Differences/actions/workflows/reproduction.yml)

Can donor sex tell us which sex-chromosome genes a cultured cancer cell line still expresses? And would measuring those genes help explain the response to a drug? The paper tests these questions in two parts. Two follow-up studies start from the paper's measurements and are reported in their own documents.

## The three documents

```mermaid
flowchart LR
    P["Fellowship phases 1 to 8<br/>CMap and GTEx screens,<br/>FAERS comparison"]
    A["Paper, Part A<br/>Which lines express<br/>Y genes or XIST?"]
    B["Paper, Part B<br/>Do the markers predict<br/>drug response?"]
    M["Follow-up<br/>Do the markers persist<br/>in treated cultures?"]
    C["Follow-up<br/>Can Y loss be called<br/>cell by cell?"]
    P -- "Phase 7: a few lines could<br/>dominate the comparison" --> A
    A -- "the same markers, called<br/>from bulk RNA-seq" --> B
    A -- "treated wells of the<br/>same Tahoe-100M lines" --> M
    A -- "the same vehicle cells,<br/>one cell at a time" --> C
```

| Document | Question | Result |
|---|---|---|
| **The paper**, Parts A and B. [Manuscript](manuscript/manuscript.pdf) · [Supplement](manuscript/supplement.pdf) | Does recorded donor sex describe the Y-gene and XIST expression of a cell line? Do the measured markers predict drug response? | The expressed markers differed from the combination expected from donor sex in 27 of 49 annotated lines. Neither marker resolved a panel-wide difference in drug response, and the intervals allowed substantial effects. |
| **Follow-up: marker persistence.** [Paper and supplement](manuscript/followups/marker_stability/marker_stability.pdf) | Does a line keep its vehicle classification in drug-treated wells? | It did in 98.71% of eligible treated line–wells when each line carried equal weight. COLO 205 accounted for 773 of 792 disagreements. |
| **Follow-up: per-cell calls of Y loss.** [Note](manuscript/followups/part_c/y_loss_calls.pdf) | How often does a published per-cell rule for Y loss, reconstructed from its description, call cells Y-negative in reference lines that express Y genes and carry the Y-linked amelogenin gene? | A median of 31% of the cells in 15 reference lines, and the share followed sequencing depth. |

Each follow-up has its own study design and authorship statement.

## The paper: Parts A and B

| | Data and comparison | Finding |
|---|---|---|
| **A. Measure the markers** | We measured Y-linked transcripts and XIST in Tahoe-100M vehicle cells, then compared each line with its donor annotation and independent RNA measurements. | In 27 of 49 annotated lines, the expressed markers differed from the combination expected from donor sex. Independent bulk RNA agreed with the Tahoe classification in 47 of 49 lines. [Expression calls](analysis/data/tahoe-emeraldbay-expression-states.tsv) · [Analysis](analysis/part_a/) |
| **B. Test drug response** | Within cell lineages, we tested whether Y or XIST expression predicted the transcriptional response to 114 compounds across 41 LINCS2020 lines. | Neither marker resolved a panel-wide difference (Y *p* = 0.7231, XIST *p* = 0.1127). The intervals allowed substantial effects, and the XIST term also reached *p* = 0.0323 in the vehicle control, which limits how that contrast can be read. [Drug and control results](verification/source_replay/part_b/) · [Analysis](analysis/lincs/) |

[![Study design, from measuring expression in vehicle cells to testing drug response within cell lineages.](manuscript/figures/fig1_design.png)](manuscript/figures/fig1_design.pdf)

**Figure 1.** Study design. Part A scores Y genes and XIST in vehicle cells of three atlases and compares the patterns with recorded donor sex, bulk RNA-seq of other cultures and STR typing. Part B joins marker calls from bulk RNA-seq to LINCS2020 drug responses and compares lines within each lineage.

### Part A: the donor label against the measured expression

[![XIST against the Y score, and the scores of the two Y arms, for the 50 Tahoe-100M lines.](manuscript/figures/fig2_label_vs_pattern.png)](manuscript/figures/fig2_label_vs_pattern.pdf)

**Figure 2.** One point per Tahoe-100M line. A: XIST against the Y score, the mean of 8 Y genes, with the cut-offs that define the four patterns. Of 49 labelled lines, 27 lack their label's usual pattern. B: the scores of the two arms of the Y chromosome. Of 33 male-labelled lines, 4 have exactly one arm score high.

[![Agreement of the marker pattern between sources, and of the Y call with STR Amelogenin typing.](manuscript/figures/fig3_agreement.png)](manuscript/figures/fig3_agreement.pdf)

**Figure 3.** Agreement between sources. A: Tahoe-100M against external bulk RNA-seq of other cultures; 47 of 49 lines show the same pattern. B: EmeraldBay against Tahoe-100M; 42 of 47 shared lines, and 40 of 41 with confident calls in both. C: sci-Plex against external RNA-seq; 5 of 6 calls. D: each source's Y call against the Amelogenin result of the line's STR profile; 48 of the 50 Tahoe-100M lines agree.

### Part B: the markers against drug response

[![Panel statistics against their permutation nulls, and pooled response-size differences with intervals.](manuscript/figures/fig4_partB.png)](manuscript/figures/fig4_partB.pdf)

**Figure 4.** A and B: in the primary panel (1.0 µM, 24 h), the observed panel statistic (black line) against 10,000 permutations within lineage, for the Y term and the XIST term. C: the same test with TP53 status as the exposure, a post hoc benchmark. D: the pooled difference in response size for the primary panel and two further panels, each on two scales, with 90% and 95% intervals; the band marks ±20%. Only the primary panel on level 3 carries a decision rule.

The supplement adds three figures, on background RNA, on depth dependence in A549 and on sensitivity to planted effects. The [figure guide](manuscript/README.md) links the source of each of the seven figures.

<a id="marker-persistence-in-drug-treated-cultures"></a>

## Follow-up in treated Tahoe-100M cultures

In the separate marker-persistence study, the vehicle classification persisted in 98.71% of eligible treated line–wells when each cell line carried equal weight. COLO 205 accounted for 773 of 792 disagreements across 58,259 line–wells. In COLO 205, independent RNA and DNA assays showed stronger signal on the measured long arm of chromosome Y than on the short arm. [Follow-up paper and supplement](manuscript/followups/marker_stability/marker_stability.pdf) · [Code, data and authorship](analysis/marker_stability/) · [COLO 205 assays](analysis/marker_stability/independent_colo205/)

![Comparison units, controls and endpoints of the follow-up in the Tahoe-100M screen.](analysis/marker_stability/figures/design.png)

**Design.** A line–well is the set of captured cells from one cell line in one pooled well. Each row is one comparison: what is compared, against which control, and the endpoint.

![Distribution of the COLO 205 Y score across wells, and the shift of each Y gene from vehicle.](analysis/marker_stability/figures/colo205_continuous.png)

**COLO 205.** A: the mean Y-gene score across 1,281 drug wells and 28 vehicle wells; vertical lines mark the two archived Y cut-offs. Under the original rule 508 of the 1,281 treated wells matched the baseline call, and under the alternative rule 1,227 did. B: each Y gene's score in a treated well minus its same-plate vehicle score; points are medians and bars span the middle half of the wells.

<a id="per-cell-calls-of-y-loss"></a>

## Follow-up on per-cell calls of Y loss

A published rule for calling loss of the Y chromosome in single cells was reconstructed from its description and applied to the 2,205,786 Tahoe-100M vehicle cells, whose cell line is known. In the 15 reference lines that express Y genes and carry the Y-linked amelogenin gene, it called a median of 31% of cells Y-negative. The share followed sequencing depth: in 9 of those lines the median was 2% among the cells with at least 8,000 UMIs, and 78% after the same cells were thinned to 500 UMIs (unique molecular identifiers, which count the RNA molecules captured from a cell). In A549, cells with no read of the 8 Y marker genes were more frequent than expression-matched autosomal genes predict. They expressed 4 other Y genes about 5.5-fold lower and were not cells of other lines. These are RNA measurements and do not show whether those cells have lost the chromosome. Every number that the note reports from these analyses is read from released tables. `python3 reproduce.py verify` rechecks those tables offline, and `python3 reproduce.py part-c` regenerates them after a `part-a` and `part-b` run. [Note](manuscript/followups/part_c/y_loss_calls.pdf) · [Plans, code and how the note was produced](analysis/part_c/) · [Result tables](verification/source_replay/part_c/)

[![Per-cell score and threshold, discrimination by depth, share of cells called Y-negative in each line, thinning, and comparison with matched autosomal genes.](analysis/part_c/note/figures/fig1_percell.png)](analysis/part_c/note/figures/fig1_percell.pdf)

**Figure 1 of the note.** A: the per-cell score in 422,176 training cells from 15 Y-present lines, with the valley threshold at 0.59. B: how well the score separates cells of Y-present and Y-absent lines at each sequencing depth. C: the share of vehicle cells called Y-negative in each of the 50 lines. D: cells with at least 8,000 UMIs from 9 Y-present lines, thinned to fewer UMIs. E: the share of cells with no UMI of the 8 Y genes (blue) against 200 expression-matched sets of 8 autosomal genes (grey).

[![Other Y genes, pseudoautosomal genes and the number of genes called different between cells without and with a Y UMI.](analysis/part_c/note/figures/fig2_within_line.png)](analysis/part_c/note/figures/fig2_within_line.pdf)

**Figure 2 of the note.** Cells without a Y UMI against depth-matched cells with one, in three lines. A: Y genes that were not used to form the groups; their mean log2 ratio was −2.45 in A549. B: genes of pseudoautosomal region 1, which have a copy on X and on Y; the mean was −0.61 in A549. C: the number of autosomal and X-linked genes at *q* < 0.05, against 20 control groupings.

<a id="how-the-analysis-developed"></a>
<a id="what-the-exploratory-screen-found"></a>
<a id="the-eight-fellowship-phases"></a>

## How the fellowship reached this question

The first experiment compared vorinostat profiles. Phases 2–6 expanded the screen to 50 compounds and changed how tissue enrichment was tested. In Phase 7, 17 female-donor lines and 18 male-donor lines contributed to the own-tissue category, yet 2,426 of its 2,656 signatures came from the female-donor lines. Repeated measurements of a few lines could dominate the comparison. The manuscript therefore returns to the cell line as the unit of evidence and measures the markers directly.

The [fellowship phase guide](fellowship/README.md) follows each experiment from question to result, including which calls changed on replay. Phase 8 examined adverse-event reporting for 18 drugs in FAERS. That analysis has a separate outcome and denominator.

## How the repository is organised

The paper and Part C follow the same path. A stage of `reproduce.py` downloads the providers' data, the code of that stage writes result tables, and the figures and PDFs are drawn from those tables. The released copies of the tables are stored here. The source data are not, because of their size. The fellowship stage reruns the eight phases from the providers' data and compares them with the archived results.

The marker-persistence follow-up is the exception. Its stage starts from the well-level counts released in `analysis/marker_stability/`, downloads only Tahoe's cell-annotation file to recount the cells, and compares its results with the released ones. Its PDF is stored as released, and no stage rebuilds it.

```mermaid
flowchart LR
    subgraph S["Public data, downloaded by the run"]
        s1["Tahoe-100M<br/>single-cell RNA"]
        s6["EmeraldBay and sci-Plex<br/>single-cell RNA"]
        s3["Cellosaurus<br/>donor sex and STR profiles"]
        s2["CCLE and Cell Model Passports<br/>bulk RNA-seq"]
        s4["LINCS2020 L1000<br/>drug-response profiles"]
        s5["GTEx v8<br/>sex-biased gene sets"]
    end
    subgraph K["Code, run as stages of reproduce.py"]
        k4["follow-up<br/>analysis/marker_stability"]
        k1["part-a<br/>analysis/part_a, analysis/tahoe"]
        k3["part-c<br/>analysis/part_c"]
        k2["part-b<br/>analysis/lincs"]
        k5["fellowship<br/>fellowship/, Phase1 to Phase8"]
    end
    subgraph T["Released result tables"]
        t4["analysis/marker_stability<br/>released counts and results"]
        t1["verification/source_replay/part_a"]
        t3["verification/source_replay/part_c"]
        t2["verification/source_replay/part_b"]
        t5["Phase folders and<br/>verification/source_replay/phases2_5"]
    end
    subgraph D["Documents"]
        d2["Marker-persistence paper<br/>manuscript/followups/marker_stability"]
        d1["Paper and supplement<br/>manuscript/"]
        d3["Y-loss note<br/>manuscript/followups/part_c"]
        d4["Phase guide<br/>fellowship/README.md"]
    end
    s1 -. "cell annotations only" .-> k4
    s1 --> k1
    s6 --> k1
    s3 --> k1
    s2 --> k1
    s3 --> k2
    s2 --> k2
    s4 --> k2
    k1 --> k3
    s2 --> k3
    s4 --> k5
    s5 --> k5
    k4 --> t4 --> d2
    k1 --> t1 --> d1
    k2 --> t2 --> d1
    k3 --> t3 --> d3
    k5 --> t5 --> d4
```

The diagram shows the main inputs of each stage, and an arrow into a document means that the document reports those tables. Part C starts from the cells that Part A leaves in the work directory. It reads the line calls from the released Part A table, after checking that the run reproduced that table. The [reproduction guide](REPRODUCING.md) describes the downloads, and the [source replay record](verification/source_replay/) holds the manifests and receipts of the downloaded files.

| Folder | What it holds |
|---|---|
| [`manuscript/`](manuscript/) | The paper and supplement as TeX and PDF, the seven figures with their plotting scripts, and the two follow-up PDFs under `followups/` |
| [`analysis/`](analysis/) | Code for Part A (`part_a/`, `tahoe/`), Part B (`lincs/`), the follow-up on per-cell calls (`part_c/`) and the marker-persistence follow-up (`marker_stability/`). The released expression states are in `data/` |
| [`verification/`](verification/) | The released result tables, the record of the source-data replay, and the scripts that recompute the reported numbers |
| [`fellowship/`](fellowship/) and `Phase1_Vorinostat/` to `Phase8_SideEffects_FAERS/` | The eight fellowship phases: notebooks, results and their replay |
| [`cmap/`](cmap/) and [`gtex/`](gtex/) | Metadata and source notes for the LINCS2020 and GTEx v8 inputs of the phases |
| [`reproduce.py`](reproduce.py) | One command for every stage |

## How the results are checked

```mermaid
flowchart LR
    raw["Provider data<br/>downloaded by the run"]
    run["Tables regenerated<br/>in a work directory"]
    rel["Released tables<br/>in this repository"]
    doc["Reported numbers and<br/>the seven figures of the paper"]
    ci["GitHub Actions<br/>on every push and pull request"]
    raw -- "reproduce.py all<br/>several hours" --> run
    run -- "compared with" --> rel
    rel -- "reproduce.py verify<br/>offline" --> doc
    ci -. "runs verify" .-> rel
```

- **Offline.** `python3 reproduce.py verify` uses only the files in this repository. It checks file hashes and recomputes reported counts and statistics of the fellowship phases, Parts A and B and Part C from the released tables, including the 66 points of Figure S3. It confirms that the seven figure PDFs of the paper and their plotted records are unchanged, and checks the links between the Markdown guides. GitHub runs this check on every push and pull request. It does not rerun the analyses from source data, and it does not cover the marker-persistence follow-up.
- **From source data.** `python3 reproduce.py all --work ../p59-run` downloads the providers' data and reruns the fellowship phases, both parts of the paper and Part C. It repeats the planted-effect experiment, redraws the paper's figures from those outputs and typesets the paper, the supplement and the note on per-cell calls. The [source replay record](verification/source_replay/) reports what each rerun reproduced.
- **Marker-persistence follow-up.** `python3 reproduce.py follow-up --work ../p59-run` is a separate command and is not part of `all`. It recomputes that study's results from the released count tables, recounts cell recovery from Tahoe's cell annotations, and stops if a result differs from the released one.
- **Where a rerun differed.** Some calls of the earlier phases changed on replay, and the original Phase 8 queries were not archived. [Reading a difference](REPRODUCING.md#reading-a-difference) lists each case.

<a id="data-and-setup"></a>
<a id="reproducing-the-analyses"></a>

## Run the analyses

From a fresh clone, `python3 reproduce.py verify` checks the reported results using the files in this repository. For a source-data run, use `python3 reproduce.py all --work ../p59-run`.

```sh
git clone https://github.com/MateenahJAHAN/Project-59-CMAP-Sex-Differences.git
cd Project-59-CMAP-Sex-Differences
python3 reproduce.py verify
python3 reproduce.py all --work ../p59-run --workers 4
```

Each stage can also be run alone with the same `--work` directory. An arrow means that a stage reads what an earlier stage left there. The dashed arrow marks an optional input: without a `part-c` run, `part-c-note` uses the released tables.

```mermaid
flowchart LR
    pa["part-a<br/>marker calls in three atlases"] --> ab(["Parts A and B<br/>in the work directory"])
    pb["part-b<br/>LINCS2020 drug-response model"] --> ab
    pb --> l1["l1000<br/>inferred Y-score diagnostic"]
    pb --> pw["power<br/>planted-effect simulation"]
    ab --> pc["part-c<br/>per-cell calls of Y loss"]
    pc -.-> pn["part-c-note<br/>note PDF"]
    ab --> tr["transfer<br/>stock comparison, Note S16"]
    ab --> cl["claims<br/>96 reported values rechecked"]
    ab --> pf["paper-from-run<br/>seven figures, both PDFs"]
    pw --> pf
    subgraph alone["Download their own data"]
        fe["fellowship<br/>phases 1 to 8"]
        fu["follow-up<br/>marker persistence"]
    end
    subgraph local["Use the released tables"]
        ve["verify<br/>offline, Python only"]
        pp["paper<br/>needs uv and Tectonic"]
    end
```

The [reproduction guide](REPRODUCING.md) lists installations, data sources, storage, individual stages and the limits of the historical reconstruction. [Code licence](LICENSE) · [Data licences and attribution](analysis/data/README.md)
