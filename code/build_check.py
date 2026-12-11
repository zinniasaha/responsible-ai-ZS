#!/usr/bin/env python3
"""SPEC.md step 1: determine each GWAS file's genome build.

Loads CAS and IHD summary statistics, maps their differing column names to a
common schema, and checks chr21 SNV alleles against the hg19 and hg38 chr21
reference sequences. Prints a report; --out FILE also saves it as TSV.

Usage: python code/build_check.py [--out build_check.tsv]
"""
import argparse
import sys
from pathlib import Path

import pandas as pd
import pysam

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "OBiWoW-2026-responsible-ai" / "data"

GWAS = {
    "CAS": DATA / "gwas" / "CAS.tsv.gz",
    "IHD": DATA / "gwas" / "IHD.tsv.gz",
}
REFERENCES = {
    "hg19": DATA / "reference" / "hg19-chr21.fa.gz",
    "hg38": DATA / "reference" / "hg38-chr21.fa.gz",
}

# Common schema -> candidate source column names (first match wins).
COLUMN_CANDIDATES = {
    "chr": ["chromosome", "chr", "CHR", "#CHROM"],
    "pos": ["base_pair_location", "pos", "POS", "BP"],
    "ea": ["effect_allele", "EA", "A1"],
    "oa": ["other_allele", "OA", "A2"],
    "p": ["p_value", "P", "pval"],
}
AUTOSOMES = [str(c) for c in range(1, 23)]
BASES = set("ACGT")
# Verdict thresholds: winning build must match well and clearly beat the other.
MIN_MATCH = 0.90
MIN_GAP = 0.30


def resolve_columns(path: Path) -> dict:
    header = pd.read_csv(path, sep="\t", nrows=0).columns.tolist()
    mapping = {}
    for std, candidates in COLUMN_CANDIDATES.items():
        hit = next((c for c in candidates if c in header), None)
        if hit is None:
            sys.exit(f"{path.name}: no column for '{std}' (header: {header})")
        mapping[hit] = std
    return mapping


def load(name: str, path: Path) -> pd.DataFrame:
    mapping = resolve_columns(path)
    print(f"[{name}] columns used: " + ", ".join(f"{s}<-{c}" for c, s in mapping.items()))
    df = pd.read_csv(path, sep="\t", usecols=list(mapping), dtype=str).rename(columns=mapping)
    n0 = len(df)
    df["chr"] = df["chr"].str.removeprefix("chr")
    non_auto = df.loc[~df["chr"].isin(AUTOSOMES), "chr"].value_counts()
    df = df[df["chr"].isin(AUTOSOMES)].copy()
    df["chr"] = df["chr"].astype(int)
    df["pos"] = pd.to_numeric(df["pos"], errors="coerce")
    df["p"] = pd.to_numeric(df["p"], errors="coerce")
    bad = df["pos"].isna() | df["p"].isna() | (df["p"] <= 0) | (df["p"] > 1)
    df = df[~bad].copy()
    df["pos"] = df["pos"].astype(int)
    df["ea"] = df["ea"].str.upper()
    df["oa"] = df["oa"].str.upper()
    print(f"[{name}] rows read: {n0:,}; dropped non-autosomal: "
          f"{int(non_auto.sum()):,} {({k: int(v) for k, v in non_auto.items()})}; dropped bad pos/p: {int(bad.sum()):,}; "
          f"kept: {len(df):,}")
    return df


def check_build(name: str, df: pd.DataFrame) -> list[dict]:
    snv = df[(df["chr"] == 21) & df["ea"].isin(BASES) & df["oa"].isin(BASES)]
    snv = snv.drop_duplicates(["pos", "ea", "oa"])
    rows = []
    for build, fa_path in REFERENCES.items():
        with pysam.FastaFile(str(fa_path)) as fa:
            contig = fa.references[0]
            length = fa.get_reference_length(contig)
            in_range = snv[snv["pos"] <= length]
            ref = [fa.fetch(contig, p - 1, p).upper() for p in in_range["pos"]]
        ref = pd.Series(ref, index=in_range.index)
        called = ref.isin(BASES)  # exclude N (gap) positions
        r, ea, oa = ref[called], in_range.loc[called, "ea"], in_range.loc[called, "oa"]
        n = len(r)
        rows.append({
            "file": name,
            "build": build,
            "chr21_snvs_tested": n,
            "outside_contig": len(snv) - len(in_range),
            "ref_is_N": int((~called).sum()),
            "either_allele_match": (r.eq(ea) | r.eq(oa)).sum() / n,
            "other_allele_match": r.eq(oa).sum() / n,
            "effect_allele_match": r.eq(ea).sum() / n,
        })
    return rows


def verdict(rows: list[dict]) -> str:
    best, other = sorted(rows, key=lambda r: r["either_allele_match"], reverse=True)
    gap = best["either_allele_match"] - other["either_allele_match"]
    if best["either_allele_match"] >= MIN_MATCH and gap >= MIN_GAP:
        return best["build"]
    return "UNDETERMINED"


def main() -> None:
    ap = argparse.ArgumentParser(description="Determine each GWAS file's genome build.")
    ap.add_argument("--out", type=Path, help="also save the table as TSV")
    args = ap.parse_args()
    report = []
    for name, path in GWAS.items():
        rows = check_build(name, load(name, path))
        call = verdict(rows)
        for r in rows:
            r["verdict"] = call
        report.extend(rows)
    out = pd.DataFrame(report)
    with pd.option_context("display.width", 200, "display.float_format", "{:.2%}".format):
        print("\n" + out.to_string(index=False))
    if args.out:
        out.to_csv(args.out, sep="\t", index=False, float_format="%.4f")
        print(f"\nWrote {args.out}")
    if (out["verdict"] == "UNDETERMINED").any():
        sys.exit("Build could not be determined for at least one file.")


if __name__ == "__main__":
    main()
