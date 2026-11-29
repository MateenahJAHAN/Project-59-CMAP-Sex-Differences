"""Run the three Part C analyses from a Project 59 work directory and compare them with the released tables.

percell (E1) applies a published per-cell loss-of-Y rule to the Tahoe-100M vehicle cells of lines with known Y status.
genes (E2) compares baseline expression of male-labelled lines with and without Y expression, and of
female-labelled lines with and without XIST, in CCLE and Cell Model Passports RNA-seq.
within_line (E3) compares cells with and without a Y read inside A549, LoVo and NCI-H460.
The inputs come from the part-a and part-b stages; three reference files are downloaded with pinned hashes.
"""
import argparse
import csv
from http.client import HTTPException
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import time
from urllib.request import Request, urlopen

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
PLANS = HERE / "plans"
RELEASED = REPO / "verification/source_replay/part_c"
PART_A = REPO / "verification/source_replay/part_a"
ANALYSES = ("percell", "genes", "within_line")

# Files the stages part-a and part-b leave in the work directory, and the analyses that read them.
INPUTS = {
    "cells": ("tahoe/dmso/cells_markers.parquet", "part-a", ("percell", "within_line")),
    "pseudobulk": ("tahoe/dmso/pseudobulk_counts.parquet", "part-a", ANALYSES),
    "groups": ("tahoe/dmso/pseudobulk_groups.tsv", "part-a", ("genes", "within_line")),
    "genes": ("tahoe/dmso/genes.tsv", "part-a", ("percell", "genes", "within_line")),
    "six_lines": ("tahoe/dmso/six_lines", "part-a", ("percell", "within_line")),
    "states": ("results/tahoe/latest/partA_local_states.tsv", "part-a", ANALYSES),
    "gene_chrom": ("results/tahoe/latest/gene_chrom.tsv", "part-a", ("percell", "within_line")),
    "str": ("results/str/figure3_supp_table_amelogenin_by_line.tsv", "part-a", ("percell",)),
    "emerald": ("results/F1/F1_emerald_states.tsv", "part-a", ("percell",)),
    "labels": ("results/C/C_cellline_sex_labels.tsv", "part-a or part-b", ("genes",)),
    "ccle": ("sources/CCLE_RNAseq_genes_rpkm_20180929.gct.gz", "part-a or part-b", ("genes",)),
    "model_list": ("sources/model_list_20240110.csv", "part-a or part-b", ("genes",)),
    "cmp": ("sources/rnaseq_latest.csv.gz", "part-a or part-b", ("genes",)),
    "gtf": ("sources/Homo_sapiens.GRCh38.110.gtf.gz", "part-a or part-b", ("genes", "within_line")),
}
# Reference files no other stage downloads: name, URL, bytes and SHA-256 of the copies the analyses used.
REFERENCES = {
    "cytoBand.txt.gz": ("https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cytoBand.txt.gz", 12118,
                        "e514e48b0a12a516fd5231b44241a20a282f290bdd6131cadcddc6276ee26082"),
    "GO_Biological_Process_2023.txt": (
        "https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=GO_Biological_Process_2023", 1374880,
        "4be7e1b5ed62ab3a8a4837743fa8c9520fc572c5d28dcad8478ed136189908b9"),
    "KEGG_2021_Human.txt": (
        "https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=KEGG_2021_Human", 209631,
        "566763b3402ee1f06612cc48b57e2a0f3f92a9a9e7d1871cc2da9f940e2d609a"),
}
NEEDS_REFERENCES = {"percell": (), "genes": tuple(REFERENCES), "within_line": ("cytoBand.txt.gz",)}
THREADS = ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS", "NUMEXPR_NUM_THREADS")
# The one field of the Part A state table that belongs to the run: when the Cellosaurus record was read.
ACCESSED = re.compile(r"(Cellosaurus entry CVCL_C466, SX line \(api\.cellosaurus\.org, accessed )[^)]+")


def sha256(path):
    with open(path, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def check_plans():
    checked = 0
    for record in sorted(PLANS.glob("*.sha256")):
        for line in record.read_text().splitlines():
            match = re.fullmatch(r"([0-9a-f]{64})  (\S+)", line)
            if match:
                if sha256(PLANS / match[2]) != match[1]:
                    raise SystemExit(f"{match[2]} no longer matches its hash record {record.name}.")
                checked += 1
    if checked != 4:
        raise SystemExit(f"Expected hash records for 4 plan files, found {checked}.")


def locate(work, selected):
    paths, missing = {}, []
    for key, (relative, stage, users) in INPUTS.items():
        if set(users) & set(selected):
            paths[key] = work / relative
            if not paths[key].exists():
                missing.append(f"  {relative} (from {stage})")
    if missing:
        raise SystemExit("Part C reads these files from the work directory, but they are missing:\n" + "\n".join(missing))
    return paths


def line_calls(table):
    """The run's Part A line calls must equal the released table except for the Cellosaurus access time.
    The analyses then read the released bytes, whose SHA-256 the E1 plan records and E1 checks."""
    released = PART_A / "tables/partA_local_states.tsv"
    if ACCESSED.sub(r"\1-", table.read_text()) != ACCESSED.sub(r"\1-", released.read_text()):
        raise SystemExit(f"{table} differs from {released} in more than the Cellosaurus access time.")
    return released


def acquire(work, name):
    url, size, digest = REFERENCES[name]
    target = work / "sources" / name
    if not target.is_file():
        target.parent.mkdir(parents=True, exist_ok=True)
        partial = target.with_name(name + ".partial")
        for attempt in range(4):
            print(f"Downloading {name}", flush=True)
            try:
                request = Request(url, headers={"User-Agent": "Project-59-source-replay/1.0", "Accept-Encoding": "identity"})
                with urlopen(request, timeout=180) as response, partial.open("wb") as out:
                    shutil.copyfileobj(response, out, 1 << 20)
                break
            except (OSError, HTTPException) as exc:
                if attempt == 3:
                    raise
                print(f"{name}: transfer interrupted, retry {attempt + 1}: {exc}", flush=True)
                time.sleep(2 ** attempt)
        if partial.stat().st_size != size or sha256(partial) != digest:
            partial.unlink()
            raise SystemExit(f"The provider's {name} is no longer the version the analyses used ({size:,} bytes, "
                             f"SHA-256 {digest}). Place that version at {target}.")
        partial.replace(target)
    if target.stat().st_size != size or sha256(target) != digest:
        raise SystemExit(f"{target} differs from the version the analyses used ({size:,} bytes, SHA-256 {digest}).")
    return target


def tahoe_manifest(path):
    """E3 checks its vehicle-cell inputs against the hashes that the Part A reduction receipt records."""
    receipt = json.loads((PART_A / "receipts/tahoe_aggregate_comparison.json").read_text())["aggregate_outputs"]
    path.write_text("".join(f"{row['new_sha256']}  {name}\n" for name, row in sorted(receipt.items())))
    return path


def execute(script, *args, log=None):
    print(f"Running {script.name}", flush=True)
    env = {**os.environ, **{name: "1" for name in THREADS}, "PYTHONHASHSEED": "0", "PYTHONDONTWRITEBYTECODE": "1"}
    command = [sys.executable, str(script), *map(str, args)]
    if log is None:
        subprocess.run(command, env=env, check=True)
    else:
        with open(log, "w") as stream:
            subprocess.run(command, env=env, check=True, stdout=stream)


def percell(p, refs, calls, out):
    execute(HERE / "percell/e1_percell.py", "--cells", p["cells"], "--states", calls, "--str-table", p["str"],
            "--bulk-patterns", PART_A / "tables/patterns_tahoe_bulk.tsv", "--emerald", p["emerald"], "--out", out,
            log=out / "e1_run.log")
    execute(HERE / "percell/e1_six_lines.py", "--dmso", p["cells"].parent, "--gene-chrom", p["gene_chrom"], "--out", out,
            log=out / "e1_six_run.log")


def genes(p, refs, calls, out):
    execute(HERE / "genes/e2_analysis.py", "--labels", p["labels"], "--ccle", p["ccle"], "--cmp", p["cmp"],
            "--model-list", p["model_list"], "--tahoe-states", calls, "--tahoe-pb", p["pseudobulk"],
            "--tahoe-genes", p["genes"], "--tahoe-groups", p["groups"], "--gtf", p["gtf"],
            "--cytoband", refs["cytoBand.txt.gz"], "--go", refs["GO_Biological_Process_2023.txt"],
            "--kegg", refs["KEGG_2021_Human.txt"], "--plan", PLANS / "PLAN_E2_genes_by_Y_expression.md",
            "--addendum", PLANS / "PLAN_E2_addendum_1.md", "--out", out)
    execute(HERE / "genes/e2_plot_tables.py", "--results", out, "--gtf", p["gtf"], "--out", out, log=out / "e2_plot_tables.log")


def within_line(p, refs, calls, out):
    manifest = tahoe_manifest(out.parent / "tahoe_dmso.sha256")
    execute(HERE / "within_line/e3_within_line.py", "--six-lines", p["six_lines"], "--cells-markers", p["cells"],
            "--genes", p["genes"], "--gene-chrom", p["gene_chrom"], "--gtf", p["gtf"], "--cytoband", refs["cytoBand.txt.gz"],
            "--plan", PLANS / "PLAN_E3_within_line_A549.md", "--plan-sha", PLANS / "PLAN_E3.sha256",
            "--manifest", manifest, "--out", out)
    execute(HERE / "within_line/e3_par_genes.py", "--results", out, "--gtf", p["gtf"], log=out / "e3_par_genes.log")
    execute(HERE / "within_line/e3_line_specific_genes.py", "--results", out, "--pseudobulk", p["pseudobulk"],
            "--groups", p["groups"], log=out / "e3_line_specific_genes.log")
    execute(HERE / "within_line/e3_recheck_from_roster.py", "--six-lines", p["six_lines"], "--results", out,
            log=out / "run_log_recheck.txt")


STEPS = {"percell": percell, "genes": genes, "within_line": within_line}


def without_paths(value):
    """Drop the recorded input paths, which name the machine's folders rather than the data."""
    if isinstance(value, dict):
        return {k: without_paths(v) for k, v in value.items() if not (k in ("path", "file") and isinstance(v, str))}
    if isinstance(value, list):
        return [without_paths(v) for v in value]
    return value


def near(a, b):
    """Equal, or within a relative 1e-5; the tables are written to six significant figures."""
    if isinstance(a, dict) and isinstance(b, dict):
        return a.keys() == b.keys() and all(near(a[k], b[k]) for k in a)
    if isinstance(a, list) and isinstance(b, list):
        return len(a) == len(b) and all(map(near, a, b))
    if a == b:
        return True
    try:
        x, y = float(a), float(b)
    except (TypeError, ValueError):
        return False
    return math.isclose(x, y, rel_tol=1e-5, abs_tol=1e-12) or (math.isnan(x) and math.isnan(y))


def compare_file(released, regenerated):
    if not regenerated.is_file():
        return "missing"
    if regenerated.read_bytes() == released.read_bytes():
        return "identical"
    if released.suffix == ".json":
        old, new = (without_paths(json.loads(f.read_text())) for f in (released, regenerated))
        if old == new:
            return "identical apart from recorded file paths"
        return "within a relative 1e-5" if near(old, new) else "different"
    with released.open(newline="") as f, regenerated.open(newline="") as g:
        old, new = list(csv.reader(f, delimiter="\t")), list(csv.reader(g, delimiter="\t"))
    return "within a relative 1e-5" if near(old, new) else "different"


def compare(name, out):
    folder = RELEASED / name
    files = {f.name: compare_file(f, out / f.name) for f in sorted(folder.iterdir()) if f.suffix != ".md"}
    report = {"released_files": files, "not_released": sorted(f.name for f in out.iterdir() if not (folder / f.name).exists())}
    (out.parent / f"comparison_{name}.json").write_text(json.dumps(report, indent=1) + "\n")
    counts = {}
    for status in files.values():
        counts[status] = counts.get(status, 0) + 1
    print(f"{name}: {len(files)} released files; " + ", ".join(f"{n} {s}" for s, n in sorted(counts.items())), flush=True)
    return [f"{name}/{file}: {status}" for file, status in files.items() if status in ("missing", "different")]


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--work", type=Path, required=True, help="work directory of the part-a and part-b stages")
    parser.add_argument("--only", choices=ANALYSES, action="append", help="run one analysis (repeatable); default all three")
    args = parser.parse_args()
    work = args.work.expanduser().resolve()
    if work == REPO or REPO in work.parents:
        parser.error("Choose a work directory outside the Git checkout.")
    selected = [name for name in ANALYSES if not args.only or name in args.only]
    check_plans()
    p = locate(work, selected)
    calls = line_calls(p["states"])
    refs = {name: acquire(work, name) for name in REFERENCES if any(name in NEEDS_REFERENCES[s] for s in selected)}
    problems = []
    for name in selected:
        out = work / "results/part_c" / name
        if out.exists():
            shutil.rmtree(out)
        out.mkdir(parents=True)
        STEPS[name](p, refs, calls, out)
        problems += compare(name, out)
    if problems:
        raise SystemExit("Regenerated Part C results differ from the release:\n  " + "\n  ".join(problems))
    print(f"Part C results are in {work / 'results/part_c'} and agree with {RELEASED.relative_to(REPO)}.", flush=True)


if __name__ == "__main__":
    main()
