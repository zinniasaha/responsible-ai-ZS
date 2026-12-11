#!/usr/bin/env python3
"""Task 3.3: Miami plots of CAS (lifted to GRCh38, top) vs IHD (GRCh38, bottom).

Both inputs are on GRCh38, so peaks at the same locus line up. Chromosomes 1-22
only (IHD's chromosome 23/X is left out). Writes task3/miami_grch38.png and miami_GRCh38.pdf
(chromosomes 1-22) and task3/miami_grch38_chr19.png.

Prerequisite: bash task3/run_liftover_CAS.sh  (creates task3/CAS_GRCh38.tsv.gz)
Usage:        python code/plot_miami_GRCh38.py [--out-dir PATH]
"""
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt

from miami import load_sumstats, plot_miami

REPO = Path(__file__).resolve().parent.parent
DATA = REPO / "OBiWoW-2026-responsible-ai" / "data"
COLUMNS = dict(chrom_col="chromosome", pos_col="base_pair_location", p_col="p_value")
AUTOSOMES = [str(c) for c in range(1, 23)]
CAS = ("CAS", "CAS: Coronary atherosclerosis (GCST90043957), lifted hg19 to GRCh38",
       REPO / "task3" / "CAS_GRCh38.tsv.gz")
IHD = ("IHD", "IHD: Chronic ischaemic heart disease (GCST90473543), GRCh38",
       DATA / "gwas" / "IHD.tsv.gz")
NOTE = ("Inputs are pre-filtered GWAS Catalog summary statistics (CAS p < 0.05, IHD p < 0.01). "
        "Both on GRCh38: CAS lifted from hg19 with UCSC liftOver (789,266 of 789,729 variants kept). "
        "Dashed line: p = 5e-8.")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out-dir", type=Path, default=REPO / "task3")
    ap.add_argument("--dpi", type=int, default=200)
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    (cas_short, cas_desc, cas_path), (ihd_short, ihd_desc, ihd_path) = CAS, IHD
    cas = load_sumstats(cas_path, **COLUMNS)
    ihd = load_sumstats(ihd_path, **COLUMNS)
    for name, df in (("CAS", cas), ("IHD", ihd)):
        print(f"{name}: {df.attrs['rows_read']:,} rows read, {df.attrs['dropped']:,} dropped")

    figures = [
        (["miami_grch38.png", "miami_GRCh38.pdf"], AUTOSOMES, "chromosomes 1-22"),
        (["miami_grch38_chr19.png"], ["19"], "chromosome 19"),
    ]
    for filenames, chroms, scope in figures:
        fig = plot_miami(cas, ihd, top_label=cas_short, bottom_label=ihd_short,
                         top_description=cas_desc, bottom_description=ihd_desc,
                         chromosomes=chroms, note=NOTE,
                         title=f"Miami plot on GRCh38, CAS (top) vs IHD (bottom), {scope}")
        for filename in filenames:
            fig.savefig(args.out_dir / filename, dpi=args.dpi)
            print(f"Wrote {args.out_dir / filename}")
        plt.close(fig)


if __name__ == "__main__":
    main()
