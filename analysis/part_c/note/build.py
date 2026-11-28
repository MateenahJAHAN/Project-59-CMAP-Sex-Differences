"""Draw the Part C figures and typeset the follow-up note on per-cell calls of Y loss."""
import argparse
from importlib import import_module
from pathlib import Path
import shutil
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
NOTE = "y_loss_note"
# plotting module -> figure file. The first two are Figures 1 and 2 of the note; the third is shown in the folder guide.
FIGURES = {"fig_percell": "fig1_percell", "fig_within_line": "fig2_within_line", "fig_genes": "genes_between_lines"}


def draw(destination, inputs):
    sys.path[:0] = [str(HERE / "plotting"), str(ROOT / "manuscript/plotting")]
    import p59style

    for module, name in FIGURES.items():
        figure, _ = import_module(module).build(inputs)
        p59style.save(figure, str(destination / name))
        print(f"Rendered {name}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True, help="Directory for the figures and the PDF")
    parser.add_argument("--inputs", type=Path, default=ROOT / "verification/source_replay",
                        help="Folder that holds part_c/ with the result tables: the released tables, or results/ of a run")
    choice = parser.add_mutually_exclusive_group()
    choice.add_argument("--figures-only", action="store_true", help="Render the figures and skip typesetting")
    choice.add_argument("--use-released-figures", action="store_true", help="Typeset the note with the supplied figure PDFs")
    args = parser.parse_args()
    target = args.out.resolve()
    if target == ROOT or ROOT in target.parents:
        parser.error("Choose a build directory outside the repository.")
    tectonic = shutil.which("tectonic")
    if not args.figures_only and not tectonic:
        parser.error("Typesetting requires the Tectonic executable on PATH. See manuscript/README.md.")
    figures = target / "figures"
    figures.mkdir(parents=True, exist_ok=True)
    if args.use_released_figures:
        for name in FIGURES.values():
            shutil.copy2(HERE / "figures" / f"{name}.pdf", figures)
    else:
        draw(figures, args.inputs.resolve())
    if not args.figures_only:
        source = target / f"{NOTE}.tex"
        shutil.copy2(HERE / source.name, source)
        subprocess.run([tectonic, "--keep-logs", source.name], cwd=target, check=True)
        print(target / f"{NOTE}.pdf", flush=True)


if __name__ == "__main__":
    main()
