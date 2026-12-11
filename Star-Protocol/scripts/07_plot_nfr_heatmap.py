#!/usr/bin/env python3
"""Plot gained, stable, and lost NFR heatmaps for both conditions (step 37, Figure 2)."""

import gzip
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import project_config


CONFIG = project_config.load()
ANTIBODY = CONFIG["ANTIBODY"]
TREAT_NAME = CONFIG["TREAT_NAME"]
CTRL_NAME = CONFIG["CTRL_NAME"]

OUTPUT_DIR = Path("results/05_nfr_sets")
MATRIX_FILE = OUTPUT_DIR / "nfr_centred.matrix.gz"
PDF_FILE = OUTPUT_DIR / "fig_nfr_centred_heatmap.pdf"
PNG_FILE = OUTPUT_DIR / "fig_nfr_centred_heatmap.png"
HEATMAP_MAX = 0.75

GROUP_NAMES = [
    f"{TREAT_NAME}-gained peak NFRs",
    "Stable peak NFRs",
    f"{TREAT_NAME}-lost peak NFRs",
]
SAMPLE_ORDER = [1, 0]
SAMPLE_NAMES = [f"{CTRL_NAME} {ANTIBODY}", f"{TREAT_NAME} {ANTIBODY}"]
GROUP_COLORS = ["#1f3a93", "#20c5e8", "#f2c500"]


def read_matrix(path):
    with gzip.open(path, "rt") as handle:
        header = json.loads(handle.readline().lstrip("@"))

    value_count = header["sample_boundaries"][-1]
    values = np.loadtxt(
        path,
        dtype=np.float32,
        skiprows=1,
        usecols=range(6, 6 + value_count),
    )
    return header, values


# 1. Load the deepTools matrix
header, matrix = read_matrix(MATRIX_FILE)
group_bounds = header["group_boundaries"]
sample_bounds = header["sample_boundaries"]

bins = sample_bounds[1] - sample_bounds[0]
upstream_kb = header["upstream"][0] / 1000
downstream_kb = header["downstream"][0] / 1000
x = np.linspace(-upstream_kb, downstream_kb, bins)


# 2. Sort every group by its mean signal across both samples
groups = []
for start, end in zip(group_bounds[:-1], group_bounds[1:]):
    group = matrix[start:end]
    row_order = np.argsort(np.nanmean(group, axis=1))[::-1]
    groups.append(group[row_order])


# 3. Calculate the shared profile scale and displayed group heights
profiles = []
for sample_index in range(2):
    left, right = sample_bounds[sample_index:sample_index + 2]
    profiles.extend(np.nanmean(group[:, left:right], axis=0) for group in groups)
profile_max = max(float(np.nanmax(profile)) for profile in profiles) * 1.08

# Square-root scaling keeps the smallest group visible. Exact counts are
# printed in the panel labels.
group_counts = np.array([len(group) for group in groups], dtype=float)
group_heights = 4.0 * np.sqrt(group_counts / group_counts.max())


# 4. Create the figure layout
fig = plt.figure(figsize=(12.5, 14))
# The fifth row is an empty spacer that keeps the x-axis label of the last
# heatmap clear of the colorbar.
grid = fig.add_gridspec(
    6,
    3,
    width_ratios=[1, 1, 0.045],
    height_ratios=[1.7, *group_heights, 0.5, 0.16],
    hspace=0.10,
    wspace=0.18,
)


# 5. Plot the average profiles
legend_handles = None
legend_labels = None
for panel_index, (sample_index, sample_name) in enumerate(
    zip(SAMPLE_ORDER, SAMPLE_NAMES)
):
    axis = fig.add_subplot(grid[0, panel_index])
    left, right = sample_bounds[sample_index:sample_index + 2]

    for group, name, color in zip(groups, GROUP_NAMES, GROUP_COLORS):
        profile = np.nanmean(group[:, left:right], axis=0)
        axis.plot(x, profile, color=color, linewidth=2, label=name)

    axis.set_title(sample_name, fontsize=14)
    axis.set_xlim(-upstream_kb, downstream_kb)
    axis.set_ylim(0, profile_max)
    axis.set_xticks([-upstream_kb, 0, downstream_kb])
    axis.set_xticklabels([f"-{upstream_kb:g}", "0", f"+{downstream_kb:g}"])
    axis.spines[["top", "right"]].set_visible(False)

    if panel_index == 0:
        axis.set_ylabel("Mean normalized signal")
        legend_handles, legend_labels = axis.get_legend_handles_labels()
    else:
        axis.tick_params(labelleft=False)


# 6. Plot the heatmaps
image = None
for group_index, (group, group_name) in enumerate(zip(groups, GROUP_NAMES)):
    for panel_index, sample_index in enumerate(SAMPLE_ORDER):
        axis = fig.add_subplot(grid[group_index + 1, panel_index])
        left, right = sample_bounds[sample_index:sample_index + 2]
        image = axis.imshow(
            group[:, left:right],
            aspect="auto",
            interpolation="nearest",
            cmap="Blues",
            vmin=0,
            vmax=HEATMAP_MAX,
            extent=[-upstream_kb, downstream_kb, len(group), 0],
        )
        axis.axvline(0, color="black", linewidth=0.5, alpha=0.35)
        axis.set_yticks([])

        if panel_index == 0:
            axis.set_ylabel(
                f"{group_name}\n(n={len(group):,})",
                fontsize=10,
                labelpad=12,
            )

        if group_index == len(groups) - 1:
            axis.set_xticks([-upstream_kb, 0, downstream_kb])
            axis.set_xticklabels(
                [f"-{upstream_kb:g}", "0", f"+{downstream_kb:g}"]
            )
            axis.set_xlabel("Distance from NFR centre (kb)")
        else:
            axis.set_xticks([])


# 7. Add the colorbar and legend, then save the figure
colorbar_axis = fig.add_subplot(grid[5, :2])
colorbar = fig.colorbar(image, cax=colorbar_axis, orientation="horizontal")
colorbar.set_label(f"SPMR-normalized {ANTIBODY} signal")

fig.legend(
    legend_handles,
    legend_labels,
    loc="upper center",
    bbox_to_anchor=(0.5, 0.965),
    ncol=3,
    frameon=False,
    fontsize=10,
)
fig.subplots_adjust(left=0.13, right=0.94, top=0.90, bottom=0.07)

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
fig.savefig(PDF_FILE, bbox_inches="tight")
fig.savefig(PNG_FILE, dpi=300, bbox_inches="tight")
plt.close(fig)
