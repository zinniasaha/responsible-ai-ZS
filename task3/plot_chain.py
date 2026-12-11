#!/usr/bin/env python3
"""Task 3.1: visualise the hg19 -> hg38 liftOver chain for chromosomes 9 and 19.

A chain file lists alignments between two assemblies. Each chain has a header

    chain score tName tSize tStrand tStart tEnd qName qSize qStrand qStart qEnd id

(t = source/target = hg19, q = query = hg38), followed by lines `size dt dq`:
an ungapped block of `size` bases, then a gap of `dt` bases in hg19 and `dq`
bases in hg38 before the next block. The last line holds only `size`.

Each ungapped block is drawn as a segment from (hg19 start, hg38 start) to
(hg19 end, hg38 end). Blocks mapping to another chromosome or contig are not
drawable on this chromosome's axes; they are counted and noted on the figure.

Usage:  python task3/plot_chain.py
"""
from __future__ import annotations

import gzip
from collections import defaultdict
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D

REPO = Path(__file__).resolve().parent.parent
CHAIN = REPO / "OBiWoW-2026-responsible-ai" / "data" / "liftover" / "hg19ToHg38.over.chain.gz"
OUT = REPO / "task3" / "chain_chr9_chr19.png"
CHROMS = ["chr9", "chr19"]
COLORS = {"+": "#257de0", "-": "#f47230"}  # same orientation / inverted
TEXT, MUTED = "#191919", "#666666"


def read_blocks(path: Path, chroms: list[str]):
    """Return {chrom: list of (t0, t1, q0, q1, strand)} for same-chromosome blocks
    (hg38 coordinates on the + strand), plus {chrom: {target: bases}} for blocks
    that map elsewhere."""
    blocks = defaultdict(list)
    elsewhere = defaultdict(lambda: defaultdict(int))
    keep = False
    with gzip.open(path, "rt") as fh:
        for line in fh:
            f = line.split()
            if not f:
                continue
            if f[0] == "chain":
                t_name, t_start = f[2], int(f[5])
                q_name, q_size, q_strand, q_start = f[7], int(f[8]), f[9], int(f[10])
                keep = t_name in chroms
                t, q = t_start, q_start
                continue
            if not keep:
                continue
            size = int(f[0])
            if q_name == t_name:
                if q_strand == "+":
                    blocks[t_name].append((t, t + size, q, q + size, "+"))
                else:  # q coords count from the end of the minus strand
                    blocks[t_name].append((t, t + size, q_size - q, q_size - q - size, "-"))
            else:
                elsewhere[t_name][q_name] += size
            if len(f) == 3:
                t += size + int(f[1])
                q += size + int(f[2])
    return blocks, elsewhere


def fmt_bp(n: int) -> str:
    """Human-readable length: bp, kb or Mb."""
    if n >= 1e6:
        return f"{n / 1e6:,.1f} Mb"
    return f"{n / 1e3:,.0f} kb" if n >= 1e3 else f"{n:,} bp"


def draw_panel(ax, chrom, blocks, elsewhere):
    arr = np.array([b[:4] for b in blocks], dtype=float) / 1e6
    strands = np.array([b[4] for b in blocks])
    segs = np.stack([arr[:, [0, 2]], arr[:, [1, 3]]], axis=1)  # (n, 2 points, xy)
    lim = max(arr[:, :2].max(), arr[:, 2:].max()) * 1.02
    ax.plot([0, lim], [0, lim], ls="--", lw=1, color=MUTED, zorder=1)
    for s in ("+", "-"):
        m = strands == s
        ax.add_collection(LineCollection(segs[m], colors=COLORS[s], linewidths=2.2,
                                         capstyle="round", zorder=2 if s == "+" else 3))
    ax.set_xlim(0, lim)
    ax.set_ylim(0, lim)
    ax.set_aspect("equal")
    ax.set_title(chrom.replace("chr", "Chromosome "), color=TEXT, loc="left")
    ax.set_xlabel("hg19 position (Mb)", color=TEXT)
    ax.set_ylabel("hg38 position (Mb)", color=TEXT)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(colors=MUTED, labelcolor=TEXT)
    ax.grid(color="#e6e6e6", lw=0.6, zorder=0)

    n_bp = {s: int(sum(b[1] - b[0] for b in blocks if b[4] == s)) for s in "+-"}
    other = sum(elsewhere.values())
    top_other = sorted(elsewhere.items(), key=lambda kv: -kv[1])[:3]
    lines = [f"Same orientation: {fmt_bp(n_bp['+'])}",
             f"Inverted: {fmt_bp(n_bp['-'])}",
             f"Maps to other sequences: {fmt_bp(other)}"]
    if top_other:
        lines.append("  (" + ", ".join(f"{k} {fmt_bp(v)}" for k, v in top_other) + ")")
    ax.text(0.03, 0.97, "\n".join(lines), transform=ax.transAxes, va="top",
            fontsize=8, color=MUTED, family="monospace")
    return n_bp, other


def main() -> None:
    blocks, elsewhere = read_blocks(CHAIN, CHROMS)
    fig, axes = plt.subplots(1, 2, figsize=(12, 6.4))
    for ax, chrom in zip(axes, CHROMS):
        n_bp, other = draw_panel(ax, chrom, blocks[chrom], elsewhere[chrom])
        print(f"{chrom}: {len(blocks[chrom]):,} same-chromosome blocks; "
              f"+ {n_bp['+']:,} bp, - {n_bp['-']:,} bp; elsewhere {other:,} bp "
              f"{dict(sorted(elsewhere[chrom].items(), key=lambda kv: -kv[1])[:5])}")
    handles = [Line2D([], [], color=COLORS["+"], lw=2.2, label="Aligned block, same orientation"),
               Line2D([], [], color=COLORS["-"], lw=2.2, label="Aligned block, inverted in hg38"),
               Line2D([], [], color=MUTED, lw=1, ls="--", label="y = x (coordinate unchanged)")]
    fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False, fontsize=9)
    fig.suptitle("hg19 to hg38 liftOver chain: aligned blocks on chromosomes 9 and 19",
                 x=0.06, ha="left", color=TEXT, fontsize=13)
    fig.text(0.06, 0.905, "Source: UCSC hg19ToHg38.over.chain.gz. Each segment is one "
             "ungapped aligned block; gaps are regions with no 1:1 match.",
             fontsize=8.5, color=MUTED)
    fig.subplots_adjust(left=0.07, right=0.98, top=0.86, bottom=0.14, wspace=0.22)
    OUT.parent.mkdir(exist_ok=True)
    fig.savefig(OUT, dpi=200)
    plt.close(fig)
    print(f"Wrote {OUT}")


if __name__ == "__main__":
    main()
