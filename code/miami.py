"""Reusable helpers for loading GWAS summary statistics and drawing Miami plots.

A Miami plot is two Manhattan plots sharing one genomic x-axis: one trait's
-log10(p) points upwards, the other's points downwards.

Typical use:

    from miami import load_sumstats, plot_miami
    top = load_sumstats("CAS.tsv.gz")
    bottom = load_sumstats("IHD.tsv.gz")
    fig = plot_miami(top, bottom, top_label="CAS", bottom_label="IHD")
    fig.savefig("miami.png", dpi=200)
"""
from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Sequence

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

GENOME_WIDE_P = 5e-8

# Numeric chromosome codes that some tools use for the sex/mito chromosomes.
DEFAULT_CHROM_ALIASES = {"23": "X", "24": "Y", "25": "XY", "26": "MT", "M": "MT"}


@dataclass(frozen=True)
class Style:
    """Visual settings for a Miami plot. Colours alternate between chromosomes."""

    top_colors: tuple[str, str] = ("#257de0", "#174f8f")     # blue, light/dark
    bottom_colors: tuple[str, str] = ("#f47230", "#a8461a")  # orange, light/dark
    point_size: float = 2.0
    threshold_color: str = "#444444"
    text_color: str = "#191919"
    muted_text: str = "#666666"
    figsize: tuple[float, float] = (14, 7)
    chrom_gap_fraction: float = 0.008  # gap between chromosomes, share of genome span


# --------------------------------------------------------------------------- #
# Loading
# --------------------------------------------------------------------------- #
def load_sumstats(
    path: str | Path,
    chrom_col: str = "chromosome",
    pos_col: str = "base_pair_location",
    p_col: str = "p_value",
    chrom_aliases: dict[str, str] | None = None,
) -> pd.DataFrame:
    """Read a (gzipped) TSV of summary statistics into columns chrom, pos, p.

    Column names are checked against the file header before reading. Rows with a
    missing or out-of-range position or p-value are dropped, and the number dropped
    is reported in ``df.attrs["dropped"]``.
    """
    path = Path(path)
    header = pd.read_csv(path, sep="\t", nrows=0).columns.tolist()
    missing = [c for c in (chrom_col, pos_col, p_col) if c not in header]
    if missing:
        raise KeyError(f"{path.name}: column(s) {missing} not in header {header}")

    aliases = DEFAULT_CHROM_ALIASES if chrom_aliases is None else chrom_aliases
    df = pd.read_csv(
        path, sep="\t", usecols=[chrom_col, pos_col, p_col],
        dtype={chrom_col: str}, low_memory=False,
    ).rename(columns={chrom_col: "chrom", pos_col: "pos", p_col: "p"})

    n_in = len(df)
    df["chrom"] = df["chrom"].str.strip().str.replace(r"^chr", "", regex=True, flags=re.I)
    df["chrom"] = df["chrom"].replace(aliases)
    df["pos"] = pd.to_numeric(df["pos"], errors="coerce")
    df["p"] = pd.to_numeric(df["p"], errors="coerce")
    bad = df["pos"].isna() | df["p"].isna() | (df["p"] < 0) | (df["p"] > 1) | df["chrom"].isna()
    df = df.loc[~bad].copy()
    df["pos"] = df["pos"].astype(np.int64)
    df.attrs.update(source=str(path), rows_read=n_in, dropped=int(bad.sum()))
    return df.reset_index(drop=True)


def neg_log10(p: pd.Series) -> np.ndarray:
    """-log10(p), with p == 0 (numeric underflow) capped at the smallest float."""
    return -np.log10(np.clip(p.to_numpy(dtype=float), np.finfo(float).tiny, 1.0))


# --------------------------------------------------------------------------- #
# Genome layout
# --------------------------------------------------------------------------- #
def chrom_sort_key(chrom: str) -> tuple[int, str]:
    """Numeric chromosomes first in numeric order, then X, Y, XY, MT, then others."""
    if chrom.isdigit():
        return (int(chrom), "")
    order = {"X": 1000, "Y": 1001, "XY": 1002, "MT": 1003}
    return (order.get(chrom, 2000), chrom)


def genome_layout(
    frames: Iterable[pd.DataFrame],
    chromosomes: Sequence[str] | None = None,
    gap_fraction: float = 0.008,
) -> pd.DataFrame:
    """Offsets placing every chromosome side by side on one x-axis.

    Chromosome length is taken as the largest position seen in any input frame,
    so all frames share the same offsets. Returns a frame indexed by chromosome
    with columns length, offset, mid.
    """
    combined = pd.concat([f[["chrom", "pos"]] for f in frames], ignore_index=True)
    lengths = combined.groupby("chrom")["pos"].max()
    if chromosomes is not None:
        lengths = lengths.reindex([str(c) for c in chromosomes]).dropna()
    lengths = lengths.loc[sorted(lengths.index, key=chrom_sort_key)]
    gap = lengths.sum() * gap_fraction if len(lengths) > 1 else 0
    offsets = (lengths + gap).cumsum().shift(fill_value=0)
    return pd.DataFrame({"length": lengths, "offset": offsets, "mid": offsets + lengths / 2})


# --------------------------------------------------------------------------- #
# Plotting
# --------------------------------------------------------------------------- #
def _draw_half(ax, df, layout, colors, style, single_chrom):
    df = df[df["chrom"].isin(layout.index)]
    if single_chrom:
        x = df["pos"].to_numpy() / 1e6
        rank = np.zeros(len(df), dtype=int)
    else:
        x = df["pos"].to_numpy() + df["chrom"].map(layout["offset"]).to_numpy()
        rank = df["chrom"].map(pd.Series(np.arange(len(layout)), index=layout.index)).to_numpy()
    y = neg_log10(df["p"])
    for parity in (0, 1):
        m = (rank % 2) == parity
        ax.scatter(x[m], y[m], s=style.point_size, c=colors[parity],
                   linewidths=0, rasterized=True)
    return len(df), (float(y.max()) if len(y) else 0.0)


def plot_miami(
    top: pd.DataFrame,
    bottom: pd.DataFrame,
    top_label: str,
    bottom_label: str,
    top_description: str | None = None,
    bottom_description: str | None = None,
    chromosomes: Sequence[str] | None = None,
    title: str | None = None,
    note: str | None = None,
    threshold: float = GENOME_WIDE_P,
    shared_ylim: bool = True,
    style: Style = Style(),
    ylim_factor: float = 1.05,
) -> plt.Figure:
    """Draw a Miami plot: ``top`` with -log10(p) upwards, ``bottom`` downwards.

    top_label/bottom_label: short trait names, used on the y-axes.
    top_description/bottom_description: optional longer names shown inside each half.

    chromosomes: restrict to these (e.g. ["19"]). With exactly one chromosome the
    x-axis shows its position in Mb; otherwise chromosomes are laid end to end.
    shared_ylim: use the same y-range on both halves so peak heights compare directly.
    ylim_factor: y-axis limit as a multiple of the largest -log10(p) (or of the
    significance line, if higher). Raise it to leave room for annotations.
    """
    single = chromosomes is not None and len(chromosomes) == 1
    layout = genome_layout([top, bottom], chromosomes, style.chrom_gap_fraction)
    if layout.empty:
        raise ValueError(f"No data on the requested chromosomes: {chromosomes}")

    fig, (ax_top, ax_bot) = plt.subplots(
        2, 1, sharex=True, figsize=style.figsize, gridspec_kw={"hspace": 0})
    n_top, max_top = _draw_half(ax_top, top, layout, style.top_colors, style, single)
    n_bot, max_bot = _draw_half(ax_bot, bottom, layout, style.bottom_colors, style, single)

    thr = -np.log10(threshold)
    ymax_top = max(max_top, thr) * ylim_factor
    ymax_bot = max(max_bot, thr) * ylim_factor
    if shared_ylim:
        ymax_top = ymax_bot = max(ymax_top, ymax_bot)
    ax_top.set_ylim(0, ymax_top)
    ax_bot.set_ylim(ymax_bot, 0)  # inverted: -log10(p) grows downwards

    halves = ((ax_top, top_label, top_description, n_top),
              (ax_bot, bottom_label, bottom_description, n_bot))
    for ax, label, desc, n in halves:
        ax.axhline(thr, color=style.threshold_color, ls="--", lw=0.9, zorder=3)
        ax.set_ylabel(f"{label}  $-\\log_{{10}}(p)$", color=style.text_color)
        ax.spines[["right"]].set_visible(False)
        ax.tick_params(colors=style.muted_text, labelcolor=style.text_color)
        ax.text(0.005, 0.96 if ax is ax_top else 0.04, f"{desc or label}  (n = {n:,} variants)",
                transform=ax.transAxes, va="top" if ax is ax_top else "bottom",
                fontsize=10, color=style.text_color, weight="bold")
    ax_top.spines[["top"]].set_visible(False)
    ax_bot.spines[["top"]].set_color(style.muted_text)
    ax_bot.spines[["bottom"]].set_visible(False)
    ax_bot.text(1.0, 1.0 - thr / ymax_bot, f" p = {threshold:g}", transform=ax_bot.transAxes,
                va="center", ha="left", fontsize=8, color=style.muted_text)
    ax_top.text(1.0, thr / ymax_top, f" p = {threshold:g}", transform=ax_top.transAxes,
                va="center", ha="left", fontsize=8, color=style.muted_text)

    if single:
        chrom = layout.index[0]
        ax_bot.set_xlabel(f"Chromosome {chrom} position (Mb)", color=style.text_color)
        ax_top.margins(x=0.01)
    else:
        ax_bot.set_xticks(layout["mid"].to_numpy())
        ax_bot.set_xticklabels(layout.index, fontsize=8)
        ax_bot.set_xlabel("Chromosome", color=style.text_color)
        ax_top.set_xlim(-layout["length"].iloc[0] * 0.02,
                        layout["offset"].iloc[-1] + layout["length"].iloc[-1] * 1.02)
    ax_top.tick_params(axis="x", bottom=False)

    if title:
        fig.suptitle(title, x=0.06, ha="left", fontsize=13, color=style.text_color)
    if note:
        fig.text(0.06, 0.005, note, ha="left", va="bottom", fontsize=8, color=style.muted_text)
    fig.subplots_adjust(left=0.06, right=0.94, top=0.93, bottom=0.11 if note else 0.08)
    return fig
