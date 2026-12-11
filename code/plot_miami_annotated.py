#!/usr/bin/env python3
"""Task 4: Miami plot of CAS (GRCh38, top) vs IHD (GRCh38, bottom) with gene labels.

For each study the six lowest-p variants that are at least 1 Mb apart on a chromosome are
ringed, numbered 1-6 and labelled with the nearest protein-coding GENCODE gene
(distance 0 if the variant lies inside the gene). Chromosomes 1-22 only.

Prerequisite: bash task3/run_liftover_CAS.sh  (creates task3/CAS_GRCh38.tsv.gz)
Usage:        python code/plot_miami_annotated.py [--out-dir PATH] [--dpi N]
Writes:       task4/miami_grch38_annotated.png and task4/miami_grch38_annotated_labels.tsv
"""
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.transforms import blended_transform_factory

from gene_labels import (AUTOSOMES, annotate_peaks, label_text, load_protein_coding_genes,
                         select_peaks)
from miami import Style, genome_layout, load_sumstats, neg_log10, plot_miami

REPO = Path(__file__).resolve().parent.parent
DATA = REPO / "OBiWoW-2026-responsible-ai" / "data"
COLUMNS = dict(chrom_col="chromosome", pos_col="base_pair_location", p_col="p_value")
CAS = ("CAS", "CAS: Coronary atherosclerosis (GCST90043957), lifted hg19 to GRCh38",
       REPO / "task3" / "CAS_GRCh38.tsv.gz")
IHD = ("IHD", "IHD: Chronic ischaemic heart disease (GCST90473543), GRCh38",
       DATA / "gwas" / "IHD.tsv.gz")
GTF = DATA / "annotation" / "gencode.v50.primary_assembly.genes.gtf.gz"
OUT_PNG = "miami_grch38_annotated.png"
OUT_TSV = "miami_grch38_annotated_labels.tsv"

N_PEAKS = 6
MIN_SEP = 1_000_000
NOTE = ("Inputs are pre-filtered GWAS Catalog summary statistics (CAS p < 0.05, IHD p < 0.01), both on GRCh38 "
        "(CAS lifted from hg19). Dashed line: p = 5e-8.\n"
        f"Labels: top {N_PEAKS} variants per study, at least 1 Mb apart on a chromosome, each with the nearest "
        "protein-coding gene (GENCODE v50); distance in brackets if the variant is outside the gene.\n"
        "A nearest-gene label is positional, not evidence of the causal gene.")

# Labels sit in one row, as a fraction of axes height (top half; mirrored for the bottom half).
# With YLIM_FACTOR the tallest point is at 1/1.5 = 67 % of the axis, so the row is clear of the
# data and of the study description printed at the top/bottom of each half.
YLIM_FACTOR = 1.5
LABEL_ROW = 0.82
LABEL_FONTSIZE = 8
LABEL_GAP_PX = 14


def place_labels(widths: list[float], peak_px: list[float], left: float, right: float,
                 gap: float = LABEL_GAP_PX) -> list[float]:
    """Centre x (px) of each label in a single row; inputs are ordered left to right by peak.

    Each label starts centred above its peak. Labels are then pushed right (and back left at the
    right edge) until they are at least ``gap`` px apart and inside [left, right]. Label order
    equals peak order, so leader lines from labels to peaks never cross each other.
    Raises ValueError if the labels do not fit in the row.
    """
    if sum(widths) + gap * (len(widths) - 1) > right - left:
        raise ValueError("Labels are wider than the axes; use a smaller font or fewer peaks.")
    c = [min(max(px, left + w / 2), right - w / 2) for w, px in zip(widths, peak_px)]
    for i in range(1, len(c)):
        c[i] = max(c[i], c[i - 1] + (widths[i - 1] + widths[i]) / 2 + gap)
    c[-1] = min(c[-1], right - widths[-1] / 2)
    for i in range(len(c) - 2, -1, -1):
        c[i] = min(c[i], c[i + 1] - (widths[i] + widths[i + 1]) / 2 - gap)
    return c


def annotate_half(fig, ax, table: pd.DataFrame, layout: pd.DataFrame, color: str, text_color: str,
                  upper: bool) -> None:
    """Ring the peaks in ``table`` and add numbered gene labels. ``upper``: top half of the plot."""
    renderer = fig.canvas.get_renderer()
    x = (table["pos"].to_numpy() + table["chrom"].map(layout["offset"]).to_numpy()).astype(float)
    y = neg_log10(table["p"])
    texts = [label_text(int(r.rank), r.gene_name, int(r.distance_bp)) for r in table.itertuples()]

    widths = []
    for t in texts:
        probe = ax.text(0, 0, t, fontsize=LABEL_FONTSIZE)
        widths.append(probe.get_window_extent(renderer).width)
        probe.remove()
    box = ax.get_window_extent(renderer)
    peak_px = [ax.transData.transform((xi, 0))[0] for xi in x]
    order = np.argsort(x)                                    # place left to right
    spots = place_labels([widths[i] for i in order], [peak_px[i] for i in order], box.x0, box.x1)

    ax.scatter(x, y, s=46, facecolors="none", edgecolors=color, linewidths=1.3, zorder=5)
    to_data = ax.transData.inverted()
    trans = blended_transform_factory(ax.transData, ax.transAxes)
    frac = LABEL_ROW if upper else 1 - LABEL_ROW
    for i, centre_px in zip(order, spots):
        label_x = to_data.transform((centre_px, box.y0))[0]
        ax.annotate(
            texts[i], xy=(x[i], y[i]), xycoords="data", xytext=(label_x, frac), textcoords=trans,
            ha="center", va="center", fontsize=LABEL_FONTSIZE, color=text_color, zorder=6,
            bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=color, lw=0.6, alpha=0.95),
            arrowprops=dict(arrowstyle="-", color=color, lw=0.7, shrinkA=0, shrinkB=4,
                            relpos=(0.5, 0.0 if upper else 1.0)),
            annotation_clip=False)
        ax.annotate(str(int(table["rank"].iloc[i])), xy=(x[i], y[i]), xytext=(7, 0),
                    textcoords="offset points", ha="left", va="center", fontsize=7,
                    weight="bold", color=text_color, zorder=6)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out-dir", type=Path, default=REPO / "task4")
    ap.add_argument("--cas", type=Path, default=CAS[2])
    ap.add_argument("--ihd", type=Path, default=IHD[2])
    ap.add_argument("--gtf", type=Path, default=GTF)
    ap.add_argument("--dpi", type=int, default=200)
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    cas = load_sumstats(args.cas, **COLUMNS)
    ihd = load_sumstats(args.ihd, **COLUMNS)
    for name, df in (("CAS", cas), ("IHD", ihd)):
        print(f"{name}: {df.attrs['rows_read']:,} rows read, {df.attrs['dropped']:,} dropped")
    genes = load_protein_coding_genes(args.gtf)
    print(f"{len(genes):,} protein-coding genes on chromosomes 1-22")

    tables = {}
    for short, df in (("CAS", cas), ("IHD", ihd)):
        peaks = select_peaks(df[df["chrom"].isin(AUTOSOMES)], n=N_PEAKS, min_sep=MIN_SEP)
        table = annotate_peaks(peaks, genes)
        table.insert(0, "study", short)
        tables[short] = table
    labels = pd.concat(tables.values(), ignore_index=True)
    tsv = args.out_dir / OUT_TSV
    labels.to_csv(tsv, sep="\t", index=False, float_format="%.3g")
    print(labels.to_string(index=False))
    print(f"Wrote {tsv}")

    style = Style()
    fig = plot_miami(cas, ihd, top_label=CAS[0], bottom_label=IHD[0],
                     top_description=CAS[1], bottom_description=IHD[1],
                     chromosomes=AUTOSOMES, note=NOTE, ylim_factor=YLIM_FACTOR, style=style,
                     title="Miami plot on GRCh38 with nearest protein-coding gene labels, "
                           "CAS (top) vs IHD (bottom), chromosomes 1-22")
    fig.subplots_adjust(bottom=0.16)
    layout = genome_layout([cas, ihd], AUTOSOMES, style.chrom_gap_fraction)
    ax_top, ax_bot = fig.axes[:2]
    annotate_half(fig, ax_top, tables["CAS"], layout, style.top_colors[1], style.text_color, upper=True)
    annotate_half(fig, ax_bot, tables["IHD"], layout, style.bottom_colors[1], style.text_color, upper=False)

    out = args.out_dir / OUT_PNG
    fig.savefig(out, dpi=args.dpi)
    plt.close(fig)
    print(f"Wrote {out}")


if __name__ == "__main__":
    main()

