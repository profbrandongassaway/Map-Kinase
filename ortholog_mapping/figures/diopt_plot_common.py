"""Shared loading, styling and saving for the DIOPT ortholog figures."""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # Write files only; never open a window.
import matplotlib.pyplot as plt
import pandas as pd

HERE = Path(__file__).resolve().parent
DEFAULT_INPUT = HERE.parent / "CST_DIOPT_Orthologs.xlsx"
DEFAULT_OUTPUT = HERE / "output"
SHEET = "Best orthologs"

# Each species keeps one color in every figure (validated as a pair for color-vision deficiency).
SPECIES = {"mouse": ("Mouse", "#257de0"), "rat": ("Rat", "#f47230")}
NO_MATCH = "#b4b4b4"
TEXT = "#191919"
TEXT_2 = "#666666"
GRID = "#e6e6e6"
SOURCE_NOTE = "Source: DIOPT v10, AGR sources, “Best” filter · CST_DIOPT_Orthologs.xlsx"
MATCHED = {"mapped", "gene_only"}

INSTALLED_FONTS = {font.name for font in matplotlib.font_manager.fontManager.ttflist}
FONT = next(name for name in ("Segoe UI", "Helvetica Neue", "Arial", "DejaVu Sans") if name in INSTALLED_FONTS)

plt.rcParams.update({
    "font.family": FONT,
    "font.size": 10,
    "text.color": TEXT,
    "axes.labelcolor": TEXT_2,
    "xtick.color": TEXT_2,
    "ytick.color": TEXT_2,
    "axes.edgecolor": GRID,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "svg.fonttype": "none",
})


def parse_args(description: str) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument("--species", choices=("mouse", "rat", "both"), default="both",
                        help="Species to plot. Each species gets its own figure (default: both).")
    parser.add_argument("--input", type=Path, default=DEFAULT_INPUT, help="DIOPT ortholog workbook")
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT,
                        help="Folder for the figures; each species gets a subfolder")
    parser.add_argument("--formats", nargs="+", default=["png", "svg"], choices=("png", "svg", "pdf"),
                        help="File formats to write (default: png svg)")
    return parser.parse_args()


def selected_species(choice: str) -> list[str]:
    return ["mouse", "rat"] if choice == "both" else [choice]


def load(workbook: Path, species: str) -> pd.DataFrame:
    """One row per distinct human UniProt ID for the species."""
    label = SPECIES[species][0]
    table = pd.read_excel(workbook, sheet_name=SHEET)
    rows = table[table["Species"] == label].copy()
    if rows.empty:
        raise ValueError(f"{workbook.name} has no {label} rows.")
    if rows["Human UniProt"].duplicated().any():
        raise ValueError(f"{workbook.name} lists a human ID more than once for {label}.")
    rows["matched"] = rows["Status"].isin(MATCHED)
    return rows


def matched(rows: pd.DataFrame) -> pd.DataFrame:
    return rows[rows["matched"]]


def new_figure(width: float = 8.0, height: float = 4.2):
    fig, ax = plt.subplots(figsize=(width, height))
    # Fixed margins in inches, so titles sit the same way on every figure height.
    fig.subplots_adjust(left=0.26, right=0.95, top=1 - 1.0 / height, bottom=0.78 / height)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color(GRID)
    ax.tick_params(length=0)
    ax.set_axisbelow(True)
    return fig, ax


def titles(fig, title: str, subtitle: str) -> None:
    height = fig.get_figheight()
    fig.text(0.02, 1 - 0.18 / height, title, fontsize=14, fontweight="bold", color=TEXT, va="top")
    fig.text(0.02, 1 - 0.52 / height, subtitle, fontsize=10, color=TEXT_2, va="top")
    fig.text(0.02, 0.12 / height, SOURCE_NOTE, fontsize=8, color=TEXT_2)


def count_label(count: int, total: int) -> str:
    if not total:
        return f"{count:,}"
    share = count / total
    return f"{count:,}  ({'<0.1%' if 0 < share < 0.001 else f'{share:.1%}'})"


def horizontal_bars(ax, labels: list[str], counts: list[int], colors: list[str] | str, total: int) -> None:
    """Bars read top to bottom in the given order, each with its count and share."""
    positions = range(len(labels))[::-1]
    ax.barh(list(positions), counts, height=0.58, color=colors, edgecolor="white", linewidth=2)
    ax.set_yticks(list(positions), labels, fontsize=10, color=TEXT)
    ax.xaxis.grid(True, color=GRID, linewidth=0.8)
    ax.xaxis.set_major_formatter(matplotlib.ticker.StrMethodFormatter("{x:,.0f}"))
    peak = max(counts) if counts else 0
    ax.set_xlim(0, peak * 1.28 if peak else 1)
    for y, count in zip(positions, counts):
        ax.text(count + peak * 0.015, y, count_label(count, total), va="center", fontsize=9.5, color=TEXT)


def save(fig, output_dir: Path, species: str, name: str, formats: list[str]) -> list[Path]:
    folder = output_dir / species
    folder.mkdir(parents=True, exist_ok=True)
    written = []
    for extension in formats:
        path = folder / f"{name}.{extension}"
        fig.savefig(path, dpi=200 if extension == "png" else None)
        written.append(path)
    plt.close(fig)
    return written


def run(description: str, name: str, draw) -> None:
    """Command-line entry: draw(rows, species) returns a figure for each selected species."""
    args = parse_args(description)
    for species in selected_species(args.species):
        fig = draw(load(args.input, species), species)
        for path in save(fig, args.output_dir, species, name, args.formats):
            print(f"Wrote {path}")
