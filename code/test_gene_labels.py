"""Tests for gene_labels.py on synthetic data. Run: python -m pytest code/test_gene_labels.py -q"""
from __future__ import annotations

import gzip
import sys
from pathlib import Path

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
from gene_labels import (annotate_peaks, format_distance, label_text,  # noqa: E402
                         load_protein_coding_genes, nearest_gene, select_peaks)


def variants(rows):
    return pd.DataFrame(rows, columns=["chrom", "pos", "p"])


def gene(chrom, start, end, name, strand="+", gid=None):
    return dict(chrom=chrom, start=start, end=end, strand=strand, gene_id=gid or name, gene_name=name)


# ---- peak selection --------------------------------------------------------
def test_one_mb_boundary():
    # 5,999,999 is 999,999 from 5,000,000: rejected. 6,000,000 and 4,000,000 are exactly
    # 1,000,000 from 5,000,000: kept (and 2 Mb from each other).
    df = variants([("1", 5_000_000, 1e-30), ("1", 5_999_999, 1e-20),
                   ("1", 6_000_000, 1e-10), ("1", 4_000_000, 1e-9)])
    assert select_peaks(df)["pos"].tolist() == [5_000_000, 6_000_000, 4_000_000]


def test_rejects_close_variant_and_keeps_other_chromosome():
    df = variants([("1", 1_000_000, 1e-30), ("1", 1_500_000, 1e-20), ("2", 1_500_000, 1e-10)])
    out = select_peaks(df)
    assert list(zip(out["chrom"], out["pos"])) == [("1", 1_000_000), ("2", 1_500_000)]
    assert out["rank"].tolist() == [1, 2]


def test_exclusion_is_against_kept_variants_only():
    # B is rejected (near A); C is within 1 Mb of B but 1.2 Mb from A, so it is kept.
    df = variants([("1", 10_000_000, 1e-30), ("1", 10_500_000, 1e-20), ("1", 11_200_000, 1e-10)])
    assert select_peaks(df)["pos"].tolist() == [10_000_000, 11_200_000]


def test_cap_at_six_and_order_by_p():
    df = variants([(str(c), 100, 10.0 ** -c) for c in range(1, 11)])
    out = select_peaks(df)
    assert len(out) == 6
    assert out["chrom"].tolist() == ["10", "9", "8", "7", "6", "5"]


def test_fewer_than_six_and_ties():
    df = variants([("2", 5, 1e-8), ("1", 2_000_009, 1e-8), ("1", 3, 1e-8)])
    out = select_peaks(df)
    assert list(zip(out["chrom"], out["pos"])) == [("1", 3), ("1", 2_000_009), ("2", 5)]


def test_p_zero_is_strongest():
    df = variants([("1", 1, 1e-300), ("2", 1, 0.0)])
    assert select_peaks(df)["chrom"].tolist() == ["2", "1"]


# ---- nearest gene ----------------------------------------------------------
GENES = pd.DataFrame([
    gene("1", 1_000, 2_000, "A"),
    gene("1", 5_000, 9_000, "B"),
    gene("1", 1_500, 1_800, "INNER"),
    gene("2", 100, 200, "OTHERCHR"),
])


def test_overlap_distance_zero_inclusive_edges():
    assert nearest_gene("1", 5_000, GENES)["gene_name"] == "B"      # at the first base
    assert nearest_gene("1", 9_000, GENES)["distance_bp"] == 0      # at the last base


def test_distance_is_to_gene_span():
    r = nearest_gene("1", 3_000, GENES)                              # 1,000 from A, 2,000 from B
    assert (r["gene_name"], r["distance_bp"], r["overlaps_gene"]) == ("A", 1_000, False)
    r = nearest_gene("1", 4_000, GENES)                              # 2,000 from A, 1,000 from B
    assert (r["gene_name"], r["distance_bp"]) == ("B", 1_000)


def test_tie_prefers_nearest_tss_then_name():
    # Position 1,600 is inside both A (TSS 1,000) and INNER (TSS 1,500): INNER's TSS is nearer.
    assert nearest_gene("1", 1_600, GENES)["gene_name"] == "INNER"
    same = pd.DataFrame([gene("1", 10, 20, "ZED"), gene("1", 10, 20, "ABC")])
    assert nearest_gene("1", 15, same)["gene_name"] == "ABC"


def test_minus_strand_uses_end_as_tss():
    g = pd.DataFrame([gene("1", 1_000, 2_000, "PLUS", "+"), gene("1", 1_000, 2_000, "MINUS", "-")])
    assert nearest_gene("1", 1_900, g)["gene_name"] == "MINUS"


def test_other_chromosome_never_used_and_missing_chromosome_errors():
    assert nearest_gene("2", 10_000_000, GENES)["gene_name"] == "OTHERCHR"
    assert nearest_gene("1", 150, GENES)["gene_name"] != "OTHERCHR"
    with pytest.raises(ValueError):
        nearest_gene("3", 1, GENES)


def test_annotate_peaks_columns():
    peaks = select_peaks(variants([("1", 3_000, 1e-9), ("2", 150, 1e-8)]))
    out = annotate_peaks(peaks, GENES)
    assert out[["gene_name", "distance_bp", "overlaps_gene"]].values.tolist() == [
        ["A", 1_000, False], ["OTHERCHR", 0, True]]


# ---- GTF parsing -----------------------------------------------------------
def write_gtf(path):
    def line(chrom, feature, start, end, strand, attrs):
        return "\t".join([chrom, "HAVANA", feature, str(start), str(end), ".", strand, ".", attrs])
    lines = [
        "##description: test",
        line("chr1", "gene", 100, 200, "+", 'gene_id "G1.1"; gene_type "protein_coding"; gene_name "ONE";'),
        line("chr1", "transcript", 100, 150, "+", 'gene_id "G1.1"; gene_type "protein_coding"; gene_name "ONE";'),
        line("chr1", "gene", 300, 400, "-", 'gene_id "G2.1"; gene_type "lncRNA"; gene_name "LNC";'),
        line("chr1", "gene", 500, 600, "-", 'gene_id "G3.1"; gene_type "protein_coding";'),
        line("chr2", "gene", 10, 20, "+", 'gene_id "G4.1"; gene_name "TWO"; gene_type "protein_coding";'),
        line("chrX", "gene", 10, 20, "+", 'gene_id "G5.1"; gene_type "protein_coding"; gene_name "XGENE";'),
        line("chr1", "gene", 700, 800, "+",
             'gene_id "G6.1"; gene_type "transcribed_protein_coding_pseudogene"; gene_name "PSEUDO";'),
    ]
    with gzip.open(path, "wt") as fh:
        fh.write("\n".join(lines) + "\n")


def test_load_protein_coding_genes(tmp_path):
    gtf = tmp_path / "test.gtf.gz"
    write_gtf(gtf)
    genes = load_protein_coding_genes(gtf)
    assert genes[["chrom", "start", "end", "strand", "gene_name"]].values.tolist() == [
        ["1", 100, 200, "+", "ONE"], ["1", 500, 600, "-", "G3.1"], ["2", 10, 20, "+", "TWO"]]


def test_no_genes_raises(tmp_path):
    gtf = tmp_path / "empty.gtf.gz"
    with gzip.open(gtf, "wt") as fh:
        fh.write('chr1\tx\texon\t1\t2\t.\t+\t.\tgene_type "protein_coding";\n')
    with pytest.raises(ValueError):
        load_protein_coding_genes(gtf)


# ---- label text ------------------------------------------------------------
def test_label_text():
    assert label_text(3, "LPA", 0) == "3  LPA"
    assert label_text(5, "CDKN2B", 84_300) == "5  CDKN2B (84 kb)"
    assert format_distance(640) == "640 bp"
    assert format_distance(1_300_000) == "1.3 Mb"



# ---- label placement (plot_miami_annotated.place_labels) --------------------
def test_place_labels_no_overlap_and_inside_axes():
    from plot_miami_annotated import place_labels
    widths = [100.0] * 6
    peaks = [20.0, 30.0, 40.0, 500.0, 990.0, 995.0]       # clustered at both edges and in the middle
    centres = place_labels(widths, peaks, left=0.0, right=1000.0, gap=10.0)
    assert all(50.0 <= c <= 950.0 for c in centres)
    assert all(b - a >= 110.0 - 1e-9 for a, b in zip(centres, centres[1:]))
    assert centres == sorted(centres)


def test_place_labels_unmoved_when_room():
    from plot_miami_annotated import place_labels
    assert place_labels([100.0, 100.0], [300.0, 700.0], 0.0, 1000.0) == [300.0, 700.0]


def test_place_labels_too_wide_raises():
    from plot_miami_annotated import place_labels
    with pytest.raises(ValueError):
        place_labels([600.0, 600.0], [100.0, 900.0], 0.0, 1000.0)
