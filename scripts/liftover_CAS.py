#!/usr/bin/env python3
"""Lift CAS summary statistics from hg19 to hg38 (build confirmed by build_check.py).

Uses UCSC liftOver with hg19ToHg38.over.chain.gz. Variants that fail to map,
or that land on a different chromosome or a non-primary contig, are dropped.
All original columns are kept; chromosome and base_pair_location are replaced
by hg38 coordinates and the hg19 position is kept as base_pair_location_hg19.
The lifted chr21 SNVs are then re-checked against the hg38 reference.
"""
from pathlib import Path
import subprocess
import sys
import tempfile

import pandas as pd

from build_check import AUTOSOMES, DATA, RESULTS, check_build, load, resolve_columns

SRC = DATA / "gwas" / "CAS.tsv.gz"
CHAIN = DATA / "liftover" / "hg19ToHg38.over.chain.gz"
OUT = RESULTS / "CAS_hg38.tsv.gz"


def main() -> None:
    RESULTS.mkdir(exist_ok=True)
    cols = {std: src for src, std in resolve_columns(SRC).items()}
    chr_col, pos_col = cols["chr"], cols["pos"]

    df = pd.read_csv(SRC, sep="\t", dtype=str)
    n0 = len(df)
    pos = pd.to_numeric(df[pos_col], errors="coerce")
    ok = df[chr_col].isin(AUTOSOMES) & pos.notna()
    if not ok.all():
        print(f"Skipping {int((~ok).sum()):,} rows with non-autosomal chr or bad position")
    df, pos = df[ok].copy(), pos[ok].astype(int)

    bed = pd.DataFrame({
        "chr": "chr" + df[chr_col],
        "start": pos - 1,
        "end": pos,
        "id": df.index.astype(str),
    })
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        bed.to_csv(tmp / "in.bed", sep="\t", header=False, index=False)
        subprocess.run(
            ["liftOver", tmp / "in.bed", CHAIN, tmp / "out.bed", tmp / "unmapped.bed"],
            check=True, capture_output=True,
        )
        lifted = pd.read_csv(tmp / "out.bed", sep="\t", header=None,
                             names=["chr", "start", "end", "id"], dtype={"id": int})
        n_unmapped = sum(1 for line in open(tmp / "unmapped.bed") if not line.startswith("#"))

    lifted["chr"] = lifted["chr"].str.removeprefix("chr")
    orig_chr = df.loc[lifted["id"], chr_col].to_numpy()
    primary = lifted["chr"].isin(AUTOSOMES)
    same_chr = lifted["chr"].to_numpy() == orig_chr
    keep = primary & same_chr
    n_off_primary = int((~primary).sum())
    n_chr_change = int((primary & ~same_chr).sum())
    lifted = lifted[keep]

    out = df.loc[lifted["id"]].copy()
    out.insert(out.columns.get_loc(pos_col) + 1, f"{pos_col}_hg19", out[pos_col])
    out[pos_col] = lifted["end"].to_numpy().astype(str)
    out["_chr"] = out[chr_col].astype(int)
    out["_pos"] = out[pos_col].astype(int)
    out = out.sort_values(["_chr", "_pos"]).drop(columns=["_chr", "_pos"])
    dup = out.duplicated([chr_col, pos_col, cols["ea"], cols["oa"]], keep=False)
    out.to_csv(OUT, sep="\t", index=False)

    print(f"CAS rows in:                    {n0:,}")
    print(f"  unmapped by liftOver:         {n_unmapped:,}")
    print(f"  mapped to non-primary contig: {n_off_primary:,}")
    print(f"  mapped to other chromosome:   {n_chr_change:,}")
    print(f"  kept (hg38):                  {len(out):,} ({len(out) / n0:.2%})")
    print(f"  rows sharing hg38 chr:pos:alleles with another row (kept, flagged only): {int(dup.sum()):,}")
    print(f"Wrote {OUT}\n")

    # Re-verify: lifted chr21 SNVs should now match hg38, not hg19.
    rows = check_build("CAS_hg38", load("CAS_hg38", OUT))
    with pd.option_context("display.width", 200, "display.float_format", "{:.2%}".format):
        print("\n" + pd.DataFrame(rows).to_string(index=False))
    hg38 = next(r for r in rows if r["build"] == "hg38")
    if hg38["either_allele_match"] < 0.99:
        sys.exit("Lifted CAS does not match hg38 as expected.")


if __name__ == "__main__":
    main()
