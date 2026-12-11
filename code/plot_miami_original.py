#!/usr/bin/env python3
"""Task 2.2: Miami plots of CAS (top) vs IHD (bottom) using the original files.

Coordinates are plotted exactly as provided, with no liftover or harmonisation.
Writes task2/miami_original.png (all chromosomes) and
task2/miami_original_chr19.png (chromosome 19 only).

Usage:  python code/plot_miami_original.py [--data-root PATH] [--out-dir PATH]
"""
from __future__ import annotations

import argparse
from pathlib import Path

from miami import chrom_sort_key, load_sumstats, plot_miami

REPO = Path(__file__).resolve().parent.parent
COLUMNS = dict(chrom_col="chromosome", pos_col="base_pair_location", p_col="p_value")
TRAITS = {
    "top": ("CAS", "Coronary atherosclerosis (GCST90043957)", "data/gwas/CAS.tsv.gz"),
    "bottom": ("IHD", "Chronic ischaemic heart disease (GCST90473543)", "data/gwas/IHD.tsv.gz"),
}
NOTE = ("Inputs are pre-filtered GWAS Catalog summary statistics (CAS p < 0.05, IHD p < 0.01), "
        "plotted with their original coordinates: positions are not harmonised between files. "
        "Dashed line: genome-wide significance, p = 5e-8.")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--data-root", type=Path, default=REPO / "OBiWoW-2026-responsible-ai")
    ap.add_argument("--out-dir", type=Path, default=REPO / "task2")
    ap.add_argument("--dpi", type=int, default=200)
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    data = {}
    for half, (short, _, rel) in TRAITS.items():
        df = load_sumstats(args.data_root / rel, **COLUMNS)
        chroms = ", ".join(sorted(df["chrom"].unique(), key=chrom_sort_key))
        print(f"{short}: {df.attrs['rows_read']:,} rows, {df.attrs['dropped']:,} dropped; "
              f"chromosomes: {chroms}")
        data[half] = df

    figures = {
        "miami_original.png": dict(chromosomes=None, scope="all chromosomes"),
        "miami_original_chr19.png": dict(chromosomes=["19"], scope="chromosome 19"),
    }
    for filename, spec in figures.items():
        fig = plot_miami(
            data["top"], data["bottom"],
            top_label=TRAITS["top"][0], bottom_label=TRAITS["bottom"][0],
            top_description=f"{TRAITS['top'][0]}: {TRAITS['top'][1]}",
            bottom_description=f"{TRAITS['bottom'][0]}: {TRAITS['bottom'][1]}",
            chromosomes=spec["chromosomes"],
            title=f"Miami plot, CAS (top) vs IHD (bottom), {spec['scope']}",
            note=NOTE,
        )
        out = args.out_dir / filename
        fig.savefig(out, dpi=args.dpi)
        print(f"Wrote {out}")


if __name__ == "__main__":
    main()
