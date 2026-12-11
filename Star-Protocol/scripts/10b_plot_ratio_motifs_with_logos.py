#!/usr/bin/env python3
"""Plot SEA ratio-ranked motifs with raw counts, p-values, and JASPAR logos (step 53, Figure 4)."""

from pathlib import Path
import re

import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.gridspec import GridSpec
from matplotlib.patches import Patch, PathPatch
from matplotlib.textpath import TextPath
from matplotlib.transforms import Affine2D
import numpy as np
import pandas as pd

import project_config


CONFIG = project_config.load()
TREAT_NAME = CONFIG["TREAT_NAME"]
CTRL_NAME = CONFIG["CTRL_NAME"]

SEA_FILE = Path(
    "results/05b_dht_specific_shared_maxvalley/"
    "sea_dht_specific_vs_shared/sea.tsv"
)
MOTIF_FILE = Path(CONFIG["JASPAR_MEME"])
OUTPUT_DIR = Path("results/05b_dht_specific_shared_maxvalley/plots")

TOP_N = 10
INITIAL_MIN_COUNT = 100
ROBUST_MIN_COUNT = 500
AR_FAMILY = {"Ar", "AR", "NR3C1", "NR3C2"}

BASES = ("A", "C", "G", "T")
BASE_COLORS = {
    "A": "#2CA02C",
    "C": "#2166AC",
    "G": "#F39C12",
    "T": "#D73027",
}
AR_HIGHLIGHT = "#FFF2CC"
AR_TEXT = "#B2182B"


def parse_meme(path):
    """Return {motif_id: probability_matrix} from a MEME motif database."""
    lines = path.read_text().splitlines()
    motifs = {}
    i = 0
    while i < len(lines):
        if not lines[i].startswith("MOTIF "):
            i += 1
            continue

        parts = lines[i].split(maxsplit=2)
        motif_id = parts[1]
        i += 1
        while i < len(lines) and "letter-probability matrix" not in lines[i]:
            if lines[i].startswith("MOTIF "):
                break
            i += 1
        if i >= len(lines) or "letter-probability matrix" not in lines[i]:
            continue

        width_match = re.search(r"\bw=\s*(\d+)", lines[i])
        if width_match is None:
            raise ValueError(f"Cannot read motif width for {motif_id}")
        width = int(width_match.group(1))
        matrix = []
        for row in lines[i + 1 : i + 1 + width]:
            values = [float(value) for value in row.split()[:4]]
            if len(values) != 4:
                raise ValueError(f"Invalid probability row for {motif_id}: {row}")
            matrix.append(values)
        motifs[motif_id] = np.asarray(matrix, dtype=float)
        i += width + 1
    return motifs


def information_heights(probabilities):
    """Convert a position probability matrix into DNA logo heights in bits."""
    probabilities = np.clip(probabilities, 1e-12, 1.0)
    entropy = -(probabilities * np.log2(probabilities)).sum(axis=1)
    information = np.maximum(0.0, 2.0 - entropy)
    return probabilities * information[:, None]


def draw_logo(ax, probability_matrix):
    heights = information_heights(probability_matrix)
    font = FontProperties(family="DejaVu Sans", weight="bold")

    for position, row in enumerate(heights):
        y_offset = 0.0
        for base_index in np.argsort(row):
            height = float(row[base_index])
            if height <= 1e-5:
                continue
            base = BASES[base_index]
            glyph = TextPath((0, 0), base, size=1, prop=font)
            bounds = glyph.get_extents()
            scale_x = 0.88 / bounds.width
            scale_y = height / bounds.height
            transform = (
                Affine2D()
                .scale(scale_x, scale_y)
                .translate(
                    position + 0.06 - bounds.xmin * scale_x,
                    y_offset - bounds.ymin * scale_y,
                )
                + ax.transData
            )
            ax.add_patch(
                PathPatch(
                    glyph,
                    transform=transform,
                    facecolor=BASE_COLORS[base],
                    edgecolor="none",
                )
            )
            y_offset += height

    ax.set_xlim(0, len(probability_matrix))
    ax.set_ylim(0, 2)
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_visible(False)


def prepare_data():
    motifs = pd.read_csv(SEA_FILE, sep="\t", comment="#")
    motifs["motif"] = motifs["ALT_ID"].fillna("")
    motifs.loc[motifs["motif"].eq(""), "motif"] = motifs["ID"]
    motifs = motifs.loc[
        (motifs["ENR_RATIO"] > 1)
        & (motifs["QVALUE"] <= 0.05)
    ].copy()
    motifs["neg_log10_p"] = -np.log10(motifs["PVALUE"])
    return motifs


def top_by_ratio(motifs, minimum_count):
    selected = motifs.loc[
        (motifs["TP"] >= minimum_count)
        & (motifs["FP"] >= minimum_count)
    ].copy()
    selected = selected.sort_values(
        ["ENR_RATIO", "PVALUE", "TP"],
        ascending=[False, True, False],
    )
    selected = selected.drop_duplicates("motif", keep="first")
    return selected.head(TOP_N).reset_index(drop=True)


def add_row_highlights(ax, names):
    for y, name in enumerate(names):
        if name in AR_FAMILY:
            ax.axhspan(y - 0.45, y + 0.45, color=AR_HIGHLIGHT, zorder=-20)


def style_motif_axis(ax, names):
    ax.set_yticks(np.arange(len(names)))
    ax.set_yticklabels(names, fontsize=11)
    ax.invert_yaxis()
    for tick, name in zip(ax.get_yticklabels(), names):
        if name in AR_FAMILY:
            tick.set_color(AR_TEXT)
            tick.set_fontweight("bold")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="x", color="#E6E6E6", linewidth=0.8, zorder=-30)


def add_logo_column(fig, outer_spec, data, matrices):
    logo_grid = outer_spec.subgridspec(len(data), 1, hspace=0.12)
    for row_index, row in data.iterrows():
        logo_ax = fig.add_subplot(logo_grid[row_index, 0])
        if row["motif"] in AR_FAMILY:
            logo_ax.set_facecolor(AR_HIGHLIGHT)
        draw_logo(logo_ax, matrices[row["ID"]])
        logo_ax.text(
            1.01,
            0.5,
            row["ID"],
            transform=logo_ax.transAxes,
            va="center",
            ha="left",
            fontsize=7,
            color="#555555",
        )


def finish_figure(fig, main_ax, logo_x, stem):
    fig.text(logo_x, 0.865, "JASPAR motif logo", ha="center", fontsize=11,
             fontweight="bold")
    fig.savefig(OUTPUT_DIR / f"{stem}.png", dpi=300, bbox_inches="tight")
    fig.savefig(OUTPUT_DIR / f"{stem}.pdf", bbox_inches="tight")
    plt.close(fig)


def plot_counts(data, matrices):
    fig = plt.figure(figsize=(12.5, 7.6))
    grid = GridSpec(
        1, 2, figure=fig, width_ratios=(2.6, 1.15), wspace=0.08,
        left=0.13, right=0.94, top=0.81, bottom=0.13,
    )
    ax = fig.add_subplot(grid[0, 0])
    names = data["motif"].tolist()
    y = np.arange(len(data))
    height = 0.34

    add_row_highlights(ax, names)
    dht_bars = ax.barh(
        y - height / 2, data["TP"], height,
        color="#B2182B", label=f"{TREAT_NAME}-specific NFRs", zorder=2,
    )
    shared_bars = ax.barh(
        y + height / 2, data["FP"], height,
        color="#777777", label=f"{TREAT_NAME}/{CTRL_NAME.lower()}-shared NFRs",
        zorder=2,
    )
    ax.bar_label(dht_bars, labels=[f"{value:,}" for value in data["TP"]],
                 padding=3, fontsize=8)
    ax.bar_label(shared_bars, labels=[f"{value:,}" for value in data["FP"]],
                 padding=3, fontsize=8)
    ax.set_xlim(0, max(data["TP"].max(), data["FP"].max()) * 1.22)
    ax.set_xlabel("NFR sequences containing motif", fontweight="bold")
    fig.suptitle(
        "Raw motif counts for the ratio-ranked top 10",
        x=0.13, y=0.965, ha="left", fontsize=15, fontweight="bold",
    )
    style_motif_axis(ax, names)
    handles, labels = ax.get_legend_handles_labels()
    handles.append(Patch(facecolor=AR_HIGHLIGHT, edgecolor="#D6B656"))
    labels.append("AR-related steroid receptor motif")
    fig.legend(handles, labels, loc="upper left", bbox_to_anchor=(0.13, 0.915),
               ncol=3, frameon=False, fontsize=9)
    ax.text(
        0, -0.12,
        "Motifs are ordered by enrichment ratio. Raw counts are not adjusted "
        "for the different sizes of the two NFR sets.",
        transform=ax.transAxes, fontsize=8.5, color="#555555",
    )
    add_logo_column(fig, grid[0, 1], data, matrices)
    finish_figure(fig, ax, 0.79, "sea_ratio_top10_raw_counts_with_logos")


def plot_pvalues(data, matrices):
    fig = plt.figure(figsize=(12.5, 7.6))
    grid = GridSpec(
        1, 2, figure=fig, width_ratios=(2.6, 1.15), wspace=0.08,
        left=0.13, right=0.94, top=0.81, bottom=0.13,
    )
    ax = fig.add_subplot(grid[0, 0])
    names = data["motif"].tolist()
    y = np.arange(len(data))
    values = data["neg_log10_p"].to_numpy()

    add_row_highlights(ax, names)
    ax.hlines(y, 0, values, color="#C7C7C7", linewidth=2, zorder=1)
    ax.scatter(values, y, s=68, color="#4C78A8", zorder=3)
    for yi, value, pvalue in zip(y, values, data["PVALUE"]):
        ax.text(value + values.max() * 0.018, yi, f"P={pvalue:.1e}",
                va="center", fontsize=8.5)
    ax.set_xlim(0, values.max() * 1.30)
    ax.set_xlabel(r"$-\log_{10}(P)$", fontweight="bold")
    fig.suptitle(
        "SEA p-values for the ratio-ranked top 10",
        x=0.13, y=0.965, ha="left", fontsize=15, fontweight="bold",
    )
    style_motif_axis(ax, names)
    fig.legend(
        handles=[Patch(facecolor=AR_HIGHLIGHT, edgecolor="#D6B656",
                       label="AR-related steroid receptor motif")],
        loc="upper left", bbox_to_anchor=(0.13, 0.915),
        frameon=False, fontsize=9,
    )
    ax.text(
        0, -0.12,
        "The motifs and row order are identical to the original "
        "enrichment-ratio plot.",
        transform=ax.transAxes, fontsize=8.5, color="#555555",
    )
    add_logo_column(fig, grid[0, 1], data, matrices)
    finish_figure(fig, ax, 0.79, "sea_ratio_top10_pvalues_with_logos")


def plot_ratios(data, matrices, title, note, stem):
    fig = plt.figure(figsize=(12.5, 7.6))
    grid = GridSpec(
        1, 2, figure=fig, width_ratios=(2.6, 1.15), wspace=0.08,
        left=0.13, right=0.94, top=0.81, bottom=0.13,
    )
    ax = fig.add_subplot(grid[0, 0])
    names = data["motif"].tolist()
    y = np.arange(len(data))
    values = data["ENR_RATIO"].to_numpy()

    add_row_highlights(ax, names)
    ax.hlines(y, 1, values, color="#C7C7C7", linewidth=2, zorder=1)
    ax.scatter(values, y, s=68, color="#4C78A8", zorder=3)
    ax.axvline(1, color="#666666", linestyle="--", linewidth=1)
    for yi, value, tp, fp in zip(y, values, data["TP"], data["FP"]):
        ax.text(value + 0.025, yi, f"{value:.2f}x  ({tp:,}/{fp:,})",
                va="center", fontsize=8.5)
    ax.set_xlim(0.95, values.max() * 1.25)
    ax.set_xlabel("SEA enrichment ratio", fontweight="bold")
    fig.suptitle(
        title,
        x=0.13, y=0.965, ha="left", fontsize=15, fontweight="bold",
    )
    style_motif_axis(ax, names)
    fig.legend(
        handles=[Patch(facecolor=AR_HIGHLIGHT, edgecolor="#D6B656",
                       label="AR-related steroid receptor motif")],
        loc="upper left", bbox_to_anchor=(0.13, 0.915),
        frameon=False, fontsize=9,
    )
    ax.text(
        0, -0.12,
        note,
        transform=ax.transAxes, fontsize=8.5, color="#555555",
    )
    add_logo_column(fig, grid[0, 1], data, matrices)
    finish_figure(fig, ax, 0.79, stem)


def plot_ar_family_logos(data, matrices):
    family = data.loc[data["motif"].isin(AR_FAMILY)].copy()
    if family.empty:
        print("No AR_FAMILY motif passed the filters; logo comparison skipped")
        return
    order = ["Ar", "AR", "NR3C1", "NR3C2"]
    family["order"] = (
        family["motif"].map({name: i for i, name in enumerate(order)})
        .fillna(len(order))
    )
    family = family.sort_values(["order", "motif"])

    fig, axes = plt.subplots(len(family), 1, figsize=(8.0, 4.6))
    for ax, (_, row) in zip(np.atleast_1d(axes), family.iterrows()):
        ax.set_facecolor(AR_HIGHLIGHT)
        draw_logo(ax, matrices[row["ID"]])
        ax.text(
            -0.02, 0.5,
            f"{row['motif']}\n{row['ID']}",
            transform=ax.transAxes, ha="right", va="center",
            fontsize=11, fontweight="bold", color=AR_TEXT,
        )
    fig.suptitle(
        "AR-related steroid receptor JASPAR motifs",
        fontsize=15, fontweight="bold", y=0.98,
    )
    fig.text(0.5, 0.02, "Letter height represents information content (bits)",
             ha="center", fontsize=9, color="#555555")
    fig.subplots_adjust(left=0.19, right=0.97, top=0.88, bottom=0.10, hspace=0.22)
    fig.savefig(OUTPUT_DIR / "ar_nr3c1_nr3c2_motif_logos.png", dpi=300,
                bbox_inches="tight")
    fig.savefig(OUTPUT_DIR / "ar_nr3c1_nr3c2_motif_logos.pdf",
                bbox_inches="tight")
    plt.close(fig)


def main():
    if not SEA_FILE.exists():
        raise FileNotFoundError(f"Missing SEA results: {SEA_FILE}")
    if not MOTIF_FILE.exists():
        raise FileNotFoundError(f"Missing JASPAR MEME database: {MOTIF_FILE}")

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    matrices = parse_meme(MOTIF_FILE)
    motifs = prepare_data()
    original_ratio_top10 = top_by_ratio(motifs, INITIAL_MIN_COUNT)
    robust_ratio_top10 = top_by_ratio(motifs, ROBUST_MIN_COUNT)

    missing = set(original_ratio_top10["ID"]) | set(robust_ratio_top10["ID"])
    missing -= set(matrices)
    if missing:
        raise ValueError(f"Missing motif matrices: {sorted(missing)}")

    original_ratio_top10[
        ["ID", "motif", "TP", "FP", "ENR_RATIO", "PVALUE", "QVALUE"]
    ].to_csv(OUTPUT_DIR / "ratio_top10_raw_counts_and_statistics.tsv",
             sep="\t", index=False)
    robust_ratio_top10[
        ["ID", "motif", "TP", "FP", "ENR_RATIO", "PVALUE", "QVALUE"]
    ].to_csv(OUTPUT_DIR / "ratio_top10_min500.tsv", sep="\t", index=False)

    plot_counts(original_ratio_top10, matrices)
    plot_pvalues(original_ratio_top10, matrices)
    plot_ratios(
        original_ratio_top10,
        matrices,
        "Top 10 SEA motifs after removing motifs with <100 counts",
        "Motifs have at least 100 occurrences in each NFR set; the 500-count "
        f"filter is not applied. Parentheses show {TREAT_NAME}/shared counts.",
        "sea_top10_ratio_without_500_filter_with_logos",
    )
    plot_ratios(
        robust_ratio_top10,
        matrices,
        "Top 10 SEA motifs after the ≥500-count filter",
        f"Only motifs present in at least 500 {TREAT_NAME}-specific and 500 shared "
        f"NFR sequences are eligible. Parentheses show {TREAT_NAME}/shared counts.",
        "sea_top10_ratio_min500_with_logos",
    )
    plot_ar_family_logos(motifs, matrices)

    print("Created motif count, p-value, filtered-ratio, and logo figures in")
    print(OUTPUT_DIR)
    print("\nOriginal ratio-ranked motifs:")
    print(original_ratio_top10[
        ["motif", "TP", "FP", "ENR_RATIO", "PVALUE"]
    ].to_string(index=False))
    print("\nRatio-ranked motifs after the >=500 count filter:")
    print(robust_ratio_top10[
        ["motif", "TP", "FP", "ENR_RATIO", "PVALUE"]
    ].to_string(index=False))


if __name__ == "__main__":
    main()
