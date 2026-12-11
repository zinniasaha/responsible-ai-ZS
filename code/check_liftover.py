#!/usr/bin/env python3
"""Check lifted GWAS summary statistics against the new assembly.

1. Reference check: for single-base variants on the contig(s) in --reference,
   the share where either allele equals the reference base must be >= --min-ref.
2. Strand check: the strand each variant should map to is found independently,
   by running liftOver on its original position (from --original, joined on
   --id-col) with --chain. Variants on '-' must carry exactly the reverse
   complement of their original alleles; variants on '+' the original alleles.
3. Comparison check: at positions shared with --compare (summary statistics
   already on the new assembly), the unordered allele pair must agree for
   >= --min-agree of positions, separately for '+' and '-' variants.

Exits with status 1 if any check fails.

Usage: check_liftover.py LIFTED.tsv.gz --original ORIG.tsv.gz --chain CHAIN.gz \
           --reference REF.fa.gz --compare OTHER.tsv.gz [--id-col variant_id]
"""
import argparse
import subprocess
import sys
import tempfile
from pathlib import Path

import pandas as pd
import pysam

from apply_liftover import reverse_complement

BASES = set("ACGT")
COLS = {"chromosome": "chr", "base_pair_location": "pos",
        "effect_allele": "ea", "other_allele": "oa"}


def read(path, extra=()):
    df = pd.read_csv(path, sep="\t", dtype=str, usecols=[*COLS, *extra]).rename(columns=COLS)
    df["chr"] = df["chr"].str.removeprefix("chr")
    df["pos"] = df["pos"].astype("int64")
    df["ea"], df["oa"] = df["ea"].str.upper(), df["oa"].str.upper()
    return df


def reference_check(df, fasta_path):
    """Share of SNVs where either allele matches the reference, per contig."""
    rows = []
    with pysam.FastaFile(fasta_path) as fa:
        for contig in fa.references:
            snv = df[(df["chr"] == contig.removeprefix("chr"))
                     & df["ea"].isin(BASES) & df["oa"].isin(BASES)
                     & df["pos"].between(1, fa.get_reference_length(contig))]
            ref = pd.Series([fa.fetch(contig, p - 1, p).upper() for p in snv["pos"]],
                            index=snv.index)
            called = ref.isin(BASES)
            match = (ref.eq(snv["ea"]) | ref.eq(snv["oa"]))[called]
            rows.append({"contig": contig, "snvs": int(called.sum()),
                         "allele_matches_ref": match.mean()})
    return pd.DataFrame(rows)


def expected_strand(lifted, original, id_col, chain):
    """Strand each lifted variant maps to, from an independent liftOver run."""
    orig = original.set_index(id_col).loc[lifted[id_col]]
    bed = pd.DataFrame({"chr": "chr" + orig["chr"], "start": orig["pos"] - 1,
                        "end": orig["pos"], "name": orig.index, "score": 0, "strand": "+"})
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        bed.to_csv(tmp / "in.bed", sep="\t", header=False, index=False)
        subprocess.run(["liftOver", tmp / "in.bed", chain, tmp / "out.bed", tmp / "un.bed"],
                       check=True, capture_output=True)
        out = pd.read_csv(tmp / "out.bed", sep="\t", header=None, usecols=[3, 5],
                          names=["id", "strand"], dtype=str)
    return lifted[id_col].map(out.set_index("id")["strand"])


def strand_check(lifted, original, id_col):
    """Share of variants whose alleles are as expected for their strand."""
    orig = original.set_index(id_col).loc[lifted[id_col]]
    minus = (lifted["strand"] == "-").to_numpy()
    exp_ea = orig["ea"].where(~minus, orig["ea"].map(reverse_complement)).to_numpy()
    exp_oa = orig["oa"].where(~minus, orig["oa"].map(reverse_complement)).to_numpy()
    ok = (lifted["ea"].to_numpy() == exp_ea) & (lifted["oa"].to_numpy() == exp_oa)
    return (pd.DataFrame({"strand": lifted["strand"], "ok": ok}).groupby("strand")["ok"]
              .agg(variants="size", alleles_as_expected="mean").reset_index())


def comparison_check(lifted, other):
    """Allele-pair agreement with `other` at shared positions, by strand."""
    pair = lambda d: [frozenset(x) for x in zip(d["ea"], d["oa"])]  # noqa: E731
    m = lifted.assign(pair=pair(lifted)).merge(
        other.assign(pair=pair(other))[["chr", "pos", "pair"]], on=["chr", "pos"])
    m["agree"] = m["pair_x"] == m["pair_y"]
    return (m.groupby("strand")["agree"]
              .agg(shared_positions="size", allele_pair_agree="mean").reset_index())


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("lifted")
    ap.add_argument("--original", required=True)
    ap.add_argument("--chain", required=True)
    ap.add_argument("--reference", required=True)
    ap.add_argument("--compare", required=True)
    ap.add_argument("--id-col", default="variant_id")
    ap.add_argument("--min-ref", type=float, default=0.99)
    ap.add_argument("--min-agree", type=float, default=0.95)
    args = ap.parse_args()

    lifted = read(args.lifted, [args.id_col])
    original = read(args.original, [args.id_col])
    lifted["strand"] = expected_strand(lifted, original, args.id_col, args.chain)
    ref = reference_check(lifted, args.reference)
    strand = strand_check(lifted, original, args.id_col)
    comp = comparison_check(lifted, read(args.compare))

    pd.set_option("display.float_format", "{:.2%}".format)
    print("Reference check (either allele equals the reference base):")
    print(ref.to_string(index=False))
    print("\nStrand check (alleles as expected: original on '+', reverse complement on '-'):")
    print(strand.to_string(index=False))
    print("\nAllele-pair agreement with comparison file at shared positions, by strand:")
    print(comp.to_string(index=False))

    failed = ((ref["allele_matches_ref"] < args.min_ref).any()
              or (strand["alleles_as_expected"] < 1).any()
              or (comp["allele_pair_agree"] < args.min_agree).any())
    print(f"\n{'FAIL' if failed else 'PASS'} (thresholds: reference >= {args.min_ref:.0%}, "
          f"strand check = 100%, agreement >= {args.min_agree:.0%})")
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
