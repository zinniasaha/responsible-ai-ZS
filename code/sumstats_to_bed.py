#!/usr/bin/env python3
"""Write GWAS summary statistics positions as BED for UCSC liftOver.

Each variant becomes one BED6 line:  chr<N>  pos-1  pos  <row>  0  +
  - BED is 0-based, half-open, so a 1-based position p is the interval [p-1, p).
  - <row> is the variant's 0-based data-row number, used to join results back.
  - Strand '+' lets liftOver report when a variant lands on an inverted block.

Usage: sumstats_to_bed.py SUMSTATS.tsv.gz OUT.bed [--chrom-col C] [--pos-col P]
"""
import argparse
import sys

import pandas as pd


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("sumstats")
    ap.add_argument("bed")
    ap.add_argument("--chrom-col", default="chromosome")
    ap.add_argument("--pos-col", default="base_pair_location")
    args = ap.parse_args()

    df = pd.read_csv(args.sumstats, sep="\t", dtype=str,
                     usecols=[args.chrom_col, args.pos_col])
    chrom = "chr" + df[args.chrom_col].str.removeprefix("chr")
    pos = pd.to_numeric(df[args.pos_col], errors="coerce")
    ok = pos.notna() & (pos >= 1)
    if not ok.all():
        print(f"Skipping {int((~ok).sum()):,} rows with a missing or invalid position",
              file=sys.stderr)

    pos = pos[ok].astype("int64")
    bed = pd.DataFrame({"chrom": chrom[ok], "start": pos - 1, "end": pos,
                        "name": pos.index, "score": 0, "strand": "+"})
    bed.to_csv(args.bed, sep="\t", header=False, index=False)
    print(f"Wrote {len(bed):,} BED records from {len(df):,} rows", file=sys.stderr)


if __name__ == "__main__":
    main()
