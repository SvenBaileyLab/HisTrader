#!/usr/bin/env python3
"""Plot matched histone-mark and ATAC-seq profiles/heatmaps at HisTrader NFRs (step 44, Figure 3)."""

import gzip
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
import numpy as np

import project_config


CONFIG = project_config.load()
ANTIBODY = CONFIG["ANTIBODY"]

OUTPUT_DIR = Path("results/06b_atac_validation")
MATRIX_FILE = OUTPUT_DIR / "nfr_k27_vs_atac.matrix.gz"
PDF_FILE = OUTPUT_DIR / "fig_nfr_k27_vs_atac_profile_heatmap.pdf"
PNG_FILE = OUTPUT_DIR / "fig_nfr_k27_vs_atac_profile_heatmap.png"
# A shared 0-0.8 range makes the weaker gained-NFR patterns visible. The same
# cap is retained across gained and stable panels so their colors remain
# directly comparable; stronger stable-NFR values are saturated at the cap.
H3_HEATMAP_MAX = 0.8
ATAC_HEATMAP_MAX = 0.8

H3_COLOR = "#1F3A93"
ATAC_COLOR = "#8E3B9E"
H3_CMAP = LinearSegmentedColormap.from_list("h3k27ac", ["#FFFFFF", H3_COLOR])
ATAC_CMAP = LinearSegmentedColormap.from_list("atac", ["#FFFFFF", ATAC_COLOR])

GROUP_NAMES = [f"{CONFIG['TREAT_NAME']}-gained NFRs", "Stable NFRs"]
ASSAY_NAMES = [ANTIBODY, "ATAC-seq"]
ASSAY_COLORS = [H3_COLOR, ATAC_COLOR]
ASSAY_COLOR_MAPS = [H3_CMAP, ATAC_CMAP]


def compress_rows(values, maximum_rows=1800):
    """Average neighboring sorted rows so every region contributes."""
    if values.shape[0] <= maximum_rows:
        return values
    edges = np.linspace(0, values.shape[0], maximum_rows + 1, dtype=int)
    return np.vstack([
        np.nanmean(values[edges[i]:edges[i + 1]], axis=0)
        for i in range(maximum_rows)
    ])


def read_matrix(path):
    with gzip.open(path, "rt") as handle:
        header = json.loads(handle.readline().lstrip("@"))

    value_count = header["sample_boundaries"][-1]
    matrix = np.loadtxt(
        path,
        dtype=np.float32,
        skiprows=1,
        usecols=range(6, 6 + value_count),
    )

    sample_bounds = header["sample_boundaries"]
    groups = []
    for start, end in zip(
        header["group_boundaries"][:-1], header["group_boundaries"][1:]
    ):
        group = matrix[start:end]
        row_order = np.argsort(np.nanmean(group, axis=1))[::-1]
        group = group[row_order]

        groups.append({
            "profiles": [
                np.nanmean(group[:, left:right], axis=0)
                for left, right in zip(sample_bounds[:-1], sample_bounds[1:])
            ],
            "heatmaps": [
                compress_rows(group[:, left:right])
                for left, right in zip(sample_bounds[:-1], sample_bounds[1:])
            ],
        })

    return header, groups


def percentile_max(groups, sample_index):
    values = np.concatenate([
        group["heatmaps"][sample_index].ravel() for group in groups
    ])
    values = values[np.isfinite(values)]
    return float(np.percentile(values, 98))


# 1. Load and prepare the deepTools matrix
header, groups = read_matrix(MATRIX_FILE)
sample_bounds = header["sample_boundaries"]

bins = sample_bounds[1] - sample_bounds[0]
upstream_kb = header["upstream"][0] / 1000
downstream_kb = header["downstream"][0] / 1000
x = np.linspace(-upstream_kb, downstream_kb, bins)


# 2. Calculate shared profile and assay-specific heatmap scales
profile_max = max(
    float(np.nanmax(profile))
    for group in groups
    for profile in group["profiles"]
) * 1.06

heatmap_maxes = [
    H3_HEATMAP_MAX or percentile_max(groups, 0),
    ATAC_HEATMAP_MAX or percentile_max(groups, 1),
]


# 3. Create the figure layout
fig = plt.figure(figsize=(10.2, 9.0))
grid = fig.add_gridspec(
    3,
    3,
    width_ratios=[1, 1, 0.035],
    height_ratios=[1.15, 2.0, 2.0],
    hspace=0.07,
    wspace=0.14,
)


# 4. Plot the average histone-mark and ATAC profiles
for column, (group, group_name) in enumerate(zip(groups, GROUP_NAMES)):
    axis = fig.add_subplot(grid[0, column])
    for profile, color in zip(group["profiles"], ASSAY_COLORS):
        axis.plot(x, profile, color=color, linewidth=2.3)

    axis.axvline(0, color="#888888", linewidth=0.7, linestyle=":")
    axis.set_title(group_name, fontsize=13, pad=5)
    axis.set_xlim(-upstream_kb, downstream_kb)
    axis.set_ylim(0, profile_max)
    axis.set_xticks([])
    axis.spines[["top", "right"]].set_visible(False)

    if column == 0:
        axis.set_ylabel("Mean normalized signal")
    else:
        axis.tick_params(labelleft=False)


# 5. Plot the assay heatmaps and colorbars
for assay_index, (assay_name, color_map, heatmap_max) in enumerate(
    zip(ASSAY_NAMES, ASSAY_COLOR_MAPS, heatmap_maxes)
):
    image = None
    for column, group in enumerate(groups):
        axis = fig.add_subplot(grid[assay_index + 1, column])
        heatmap = group["heatmaps"][assay_index]
        image = axis.imshow(
            heatmap,
            aspect="auto",
            interpolation="nearest",
            cmap=color_map,
            vmin=0,
            vmax=heatmap_max,
            extent=[-upstream_kb, downstream_kb, len(heatmap), 0],
        )
        axis.axvline(0, color="black", linewidth=0.5, alpha=0.35)
        axis.set_yticks([])

        if column == 0:
            axis.set_ylabel(assay_name, fontsize=11, labelpad=10)

        if assay_index == 1:
            axis.set_xticks([-upstream_kb, 0, downstream_kb])
            axis.set_xticklabels(
                [f"-{upstream_kb:g}", "0", f"+{downstream_kb:g}"]
            )
            axis.set_xlabel("Distance from NFR centre (kb)")
        else:
            axis.set_xticks([])

    colorbar_axis = fig.add_subplot(grid[assay_index + 1, 2])
    colorbar = fig.colorbar(image, cax=colorbar_axis)
    colorbar.set_label(f"{assay_name} signal", fontsize=9)


# 6. Add the legend and title, then save the figure
legend_handles = [
    Line2D([0], [0], color=H3_COLOR, linewidth=2.5, label=ANTIBODY),
    Line2D([0], [0], color=ATAC_COLOR, linewidth=2.5, label="ATAC-seq"),
]
fig.legend(
    handles=legend_handles,
    loc="upper center",
    bbox_to_anchor=(0.5, 0.94),
    ncol=2,
    frameon=False,
)
fig.suptitle(
    f"{ANTIBODY} depletion and ATAC-seq enrichment at HisTrader NFRs",
    fontsize=15,
    y=0.985,
)
fig.subplots_adjust(left=0.12, right=0.91, top=0.86, bottom=0.08)

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
fig.savefig(PDF_FILE, bbox_inches="tight")
fig.savefig(PNG_FILE, dpi=300, bbox_inches="tight")
plt.close(fig)
