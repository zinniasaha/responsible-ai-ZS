#!/usr/bin/env python3
"""Put liftOver output back into GWAS summary statistics.

Reads the original summary statistics and the lifted BED6 from liftOver (name
column = original 0-based row number). Keeps every original column, replacing
chromosome and base_pair_location with the mapped coordinates.

  - Variants mapped to a different chromosome, or to an alt/random/unplaced
    contig, are dropped and counted.
  - Variants mapped to the '-' strand (an inverted block) have their alleles
    reverse-complemented so they read on the new assembly's + strand.

Usage: apply_liftover.py SUMSTATS.tsv.gz LIFTED.bed UNMAPPED.bed OUT.tsv.gz
           [--chrom-col C] [--pos-col P] [--allele-cols A B]
"""
import argparse

import pandas as pd

COMPLEMENT = str.maketrans("ACGTacgt", "TGCAtgca")
PRIMARY = {str(c) for c in range(1, 23)} | {"X", "Y"}


def reverse_complement(allele: str) -> str:
    return allele.translate(COMPLEMENT)[::-1]


def count_bed_records(path: str) -> int:
    with open(path) as fh:
        return sum(1 for line in fh if line.strip() and not line.startswith("#"))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("sumstats")
    ap.add_argument("lifted_bed")
    ap.add_argument("unmapped_bed")
    ap.add_argument("out")
    ap.add_argument("--chrom-col", default="chromosome")
    ap.add_argument("--pos-col", default="base_pair_location")
    ap.add_argument("--allele-cols", nargs=2, default=["effect_allele", "other_allele"])
    args = ap.parse_args()

    df = pd.read_csv(args.sumstats, sep="\t", dtype=str)
    lifted = pd.read_csv(args.lifted_bed, sep="\t", header=None, dtype={0: str},
                         names=["chrom", "start", "end", "row", "score", "strand"])
    lifted["chrom"] = lifted["chrom"].str.removeprefix("chr")

    old_chrom = df.loc[lifted["row"], args.chrom_col].str.removeprefix("chr").to_numpy()
    on_primary = lifted["chrom"].isin(PRIMARY)
    same_chrom = lifted["chrom"].to_numpy() == old_chrom
    kept = lifted[on_primary & same_chrom]

    out = df.loc[kept["row"]].copy()
    out[args.chrom_col] = kept["chrom"].to_numpy()
    out[args.pos_col] = kept["end"].to_numpy().astype(str)  # BED end = 1-based position
    minus = (kept["strand"] == "-").to_numpy()
    for col in args.allele_cols:
        out.loc[minus, col] = out.loc[minus, col].map(reverse_complement)

    order = out[args.chrom_col].map(lambda c: int(c) if c.isdigit() else 100 + ord(c[0]))
    out = (out.assign(_c=order, _p=out[args.pos_col].astype("int64"))
              .sort_values(["_c", "_p"]).drop(columns=["_c", "_p"]))
    out.to_csv(args.out, sep="\t", index=False)

    n_in, n_unmapped = len(df), count_bed_records(args.unmapped_bed)
    rows = [
        ("Input variants", n_in),
        ("Unmapped by liftOver (in unmapped BED)", n_unmapped),
        ("Mapped by liftOver", len(lifted)),
        ("  dropped: mapped to alt/unplaced contig", int((~on_primary).sum())),
        ("  dropped: mapped to another chromosome", int((on_primary & ~same_chrom).sum())),
        ("  kept", len(out)),
        ("    of which on inverted blocks (alleles reverse-complemented)", int(minus.sum())),
    ]
    width = max(len(k) for k, _ in rows)
    for k, v in rows:
        print(f"{k:<{width}}  {v:>9,}")
    print(f"Wrote {args.out}")


if __name__ == "__main__":
    main()
