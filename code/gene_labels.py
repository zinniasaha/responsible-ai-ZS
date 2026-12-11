"""Pick top peaks from GWAS summary statistics and label them with the nearest gene.

No plotting here; see plot_miami_annotated.py.

    peaks = select_peaks(df)                      # df has columns chrom, pos, p
    genes = load_protein_coding_genes(gtf_path)
    table = annotate_peaks(peaks, genes)
"""
from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pandas as pd

AUTOSOMES = [str(c) for c in range(1, 23)]
GTF_COLUMNS = ["chrom", "source", "feature", "start", "end", "score", "strand", "frame", "attributes"]


def _chrom_rank(chroms: pd.Series) -> np.ndarray:
    """Numeric chromosome order for sorting; non-numeric names go last."""
    mapping = {c: (int(c) if c.isdigit() else 10_000) for c in chroms.unique()}
    return chroms.map(mapping).to_numpy()


# --------------------------------------------------------------------------- #
# Peak selection
# --------------------------------------------------------------------------- #
def select_peaks(df: pd.DataFrame, n: int = 6, min_sep: int = 1_000_000) -> pd.DataFrame:
    """Up to ``n`` lowest-p variants, at least ``min_sep`` bp apart on a chromosome.

    ``df`` has columns chrom, pos, p. Variants are visited in order of p (ties: chromosome
    number, then position) and kept unless an already kept variant on the same chromosome
    is closer than ``min_sep`` (a distance of exactly ``min_sep`` is allowed).
    Returns columns rank (1 = lowest p), chrom, pos, p.
    """
    chrom_rank = _chrom_rank(df["chrom"])
    order = np.lexsort((df["pos"].to_numpy(), chrom_rank, df["p"].to_numpy()))
    chroms = df["chrom"].to_numpy()[order]
    positions = df["pos"].to_numpy()[order]
    pvals = df["p"].to_numpy()[order]

    kept: list[int] = []
    kept_pos: dict[str, list[int]] = {}
    for i in range(len(order)):
        c, p = chroms[i], int(positions[i])
        if all(abs(p - q) >= min_sep for q in kept_pos.get(c, ())):
            kept.append(i)
            kept_pos.setdefault(c, []).append(p)
            if len(kept) == n:
                break
    out = pd.DataFrame({"rank": np.arange(1, len(kept) + 1), "chrom": chroms[kept],
                        "pos": positions[kept].astype(np.int64), "p": pvals[kept]})
    return out.reset_index(drop=True)


# --------------------------------------------------------------------------- #
# Genes
# --------------------------------------------------------------------------- #
def _attr(attributes: pd.Series, key: str) -> pd.Series:
    return attributes.str.extract(rf'(?:^|;)\s*{key} "([^"]*)"', expand=False)


def load_protein_coding_genes(gtf_path: str | Path, chromosomes: list[str] | None = None) -> pd.DataFrame:
    """Protein-coding ``gene`` records of a (gzipped) GENCODE GTF.

    Returns columns chrom (no ``chr`` prefix), start, end (1-based, inclusive), strand,
    gene_id, gene_name (falls back to gene_id). Only ``chromosomes`` are kept (default 1-22).
    """
    chromosomes = AUTOSOMES if chromosomes is None else [str(c) for c in chromosomes]
    gtf = pd.read_csv(gtf_path, sep="\t", comment="#", header=None, names=GTF_COLUMNS,
                      usecols=["chrom", "feature", "start", "end", "strand", "attributes"],
                      dtype={"chrom": str, "feature": str, "strand": str, "attributes": str})
    gtf = gtf[gtf["feature"] == "gene"].copy()
    gtf["gene_type"] = _attr(gtf["attributes"], "gene_type")
    gtf = gtf[gtf["gene_type"] == "protein_coding"].copy()
    gtf["chrom"] = gtf["chrom"].str.replace(r"^chr", "", regex=True)
    gtf = gtf[gtf["chrom"].isin(chromosomes)].copy()
    gtf["gene_id"] = _attr(gtf["attributes"], "gene_id")
    gtf["gene_name"] = _attr(gtf["attributes"], "gene_name").fillna(gtf["gene_id"])
    genes = gtf[["chrom", "start", "end", "strand", "gene_id", "gene_name"]].reset_index(drop=True)
    if genes.empty:
        raise ValueError(f"{gtf_path}: no protein-coding gene records on chromosomes 1-22")
    return genes


def nearest_gene(chrom: str, pos: int, genes: pd.DataFrame) -> dict:
    """Nearest gene on ``chrom`` to ``pos``; distance 0 if the gene covers ``pos``.

    Ties: closest transcription start (start on +, end on -), then gene name.
    """
    g = genes[genes["chrom"] == chrom]
    if g.empty:
        raise ValueError(f"No protein-coding genes on chromosome {chrom}")
    start, end = g["start"].to_numpy(), g["end"].to_numpy()
    dist = np.maximum(0, np.maximum(start - pos, pos - end))
    tied = np.flatnonzero(dist == dist.min())
    g = g.iloc[tied]
    tss = np.where(g["strand"].to_numpy() == "-", g["end"].to_numpy(), g["start"].to_numpy())
    pick = np.lexsort((g["gene_name"].to_numpy(), np.abs(tss - pos)))[0]
    row = g.iloc[pick]
    return {"gene_name": row["gene_name"], "gene_id": row["gene_id"],
            "distance_bp": int(dist.min()), "overlaps_gene": bool(dist.min() == 0)}


def annotate_peaks(peaks: pd.DataFrame, genes: pd.DataFrame) -> pd.DataFrame:
    """``peaks`` plus gene_name, gene_id, distance_bp and overlaps_gene."""
    found = [nearest_gene(r.chrom, int(r.pos), genes) for r in peaks.itertuples()]
    return pd.concat([peaks.reset_index(drop=True), pd.DataFrame(found)], axis=1)


def format_distance(bp: int) -> str:
    """Short distance text: '640 bp', '84 kb', '1.3 Mb'."""
    if bp < 1_000:
        return f"{bp} bp"
    if bp < 1_000_000:
        return f"{bp / 1e3:.0f} kb"
    return f"{bp / 1e6:.1f} Mb"


def label_text(rank: int, gene_name: str, distance_bp: int) -> str:
    """'3  LPA' for an overlapping gene, '5  CDKN2B (84 kb)' otherwise."""
    suffix = f" ({format_distance(distance_bp)})" if distance_bp > 0 else ""
    return f"{rank}  {gene_name}{suffix}"
