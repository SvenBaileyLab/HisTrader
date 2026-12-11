#!/usr/bin/env python3
"""Plot histone-mark profiles and heatmaps centred on peaks and on their max-valley NFRs
(step 25, Figure 1).

Both region groups contain the same peaks (one max-valley NFR per peak), in the
same order, so row i of the peak heatmap and row i of the NFR heatmap are the
same regulatory element. Rows are ordered by the mean signal around the peak
centre, and both heatmaps have the same height.

Usage: python scripts/05b_combine_peak_vs_nfr.py [ANTIBODY TREAT_LABEL CTRL_LABEL]
Without arguments, the labels are read from resources/project.cfg.
"""

import gzip
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
import numpy as np  # noqa: E402

import project_config  # noqa: E402


CONFIG = project_config.load()
if len(sys.argv) >= 4:
    ANTIBODY, TREAT, CTRL = sys.argv[1:4]
else:
    ANTIBODY, TREAT, CTRL = (
        CONFIG["ANTIBODY"], CONFIG["TREAT_LABEL"], CONFIG["CTRL_LABEL"]
    )
TREAT_TITLE = CONFIG["TREAT_NAME"] if TREAT == CONFIG["TREAT_LABEL"] else TREAT
if CTRL == CONFIG["CTRL_LABEL"]:
    CTRL_TITLE = CONFIG["CTRL_NAME"]
else:
    CTRL_TITLE = "Vehicle" if CTRL == "veh" else CTRL

TREAT_COLOR = "#1F3A93"
CTRL_COLOR = "#20C5E8"
GROUP_LABELS = [f"{ANTIBODY} peaks", "Max-valley NFRs"]

OUTPUT_DIR = Path("results/03b_peak_vs_nfr_heatmaps")
TREAT_MATRIX = OUTPUT_DIR / f"{ANTIBODY}_{TREAT}.peak_vs_NFR.matrix.gz"
CTRL_MATRIX = OUTPUT_DIR / f"{ANTIBODY}_{CTRL}.peak_vs_NFR.matrix.gz"
PDF_FILE = OUTPUT_DIR / f"{ANTIBODY}_{TREAT}_{CTRL_TITLE.lower()}.peak_vs_NFR.combined.pdf"
PNG_FILE = OUTPUT_DIR / f"{ANTIBODY}_{TREAT}_{CTRL_TITLE.lower()}.peak_vs_NFR.combined.png"
HEATMAP_MAX = 4.0


def compress_rows(matrix, maximum_rows=1800):
    """Reduce a large heatmap by averaging neighboring rows."""
    if len(matrix) <= maximum_rows:
        return matrix
    row_edges = np.linspace(0, len(matrix), maximum_rows + 1, dtype=int)
    return np.vstack([np.nanmean(matrix[s:e], axis=0)
                      for s, e in zip(row_edges[:-1], row_edges[1:])])


def read_matrix(path):
    """Read a deepTools matrix with two region groups (peak centres, NFR midpoints)."""
    with gzip.open(path, "rt") as handle:
        header = json.loads(handle.readline().lstrip("@"))

    number_of_bins = header["sample_boundaries"][-1]
    matrix = np.loadtxt(path, dtype=np.float32, skiprows=1,
                        usecols=range(6, 6 + number_of_bins))

    boundaries = header["group_boundaries"]
    peaks = matrix[boundaries[0]:boundaries[1]]
    nfrs = matrix[boundaries[1]:boundaries[2]]
    if len(peaks) != len(nfrs):
        sys.exit(f"ERROR: {path} has {len(peaks)} peaks but {len(nfrs)} NFRs; "
                 "use the peaks that contain a max-valley NFR and --missingDataAsZero.")

    # Same row order in both heatmaps: strongest peaks at the top.
    row_order = np.argsort(np.nanmean(peaks, axis=1))[::-1]
    groups = []
    for rows in (peaks[row_order], nfrs[row_order]):
        groups.append({"profile": np.nanmean(rows, axis=0),
                       "heatmap": compress_rows(rows)})
    print(f"{path.name}: {len(peaks)} peaks and {len(nfrs)} max-valley NFRs")
    return header, groups


def find_shared_limits(all_groups, requested_zmax):
    """Use the same profile and heatmap scales for both conditions."""
    profiles = [g["profile"] for groups in all_groups for g in groups]
    profile_max = max(float(np.nanmax(p)) for p in profiles) * 1.06
    if requested_zmax is not None:
        return profile_max, requested_zmax
    values = np.concatenate([g["heatmap"].ravel() for groups in all_groups for g in groups])
    return profile_max, float(np.percentile(values[np.isfinite(values)], 98))


def plot_condition(fig, grid, column, title, color, header, groups,
                   profile_max, heatmap_max):
    """Draw one profile panel and its two heatmaps."""
    number_of_bins = header["sample_boundaries"][-1]
    upstream = header["upstream"][0]
    downstream = header["downstream"][0]
    positions = np.linspace(-upstream, downstream, number_of_bins)

    profile_ax = fig.add_subplot(grid[0, column])
    profile_ax.plot(positions, groups[0]["profile"], color=color, linewidth=1.9,
                    linestyle="--", alpha=0.80)
    profile_ax.plot(positions, groups[1]["profile"], color=color, linewidth=2.4,
                    linestyle="-")
    profile_ax.axvline(0, color="#888888", linewidth=0.7, linestyle=":")
    profile_ax.set_title(title, color=color, fontsize=14, pad=3)
    profile_ax.set_xlim(-upstream, downstream)
    profile_ax.set_ylim(0, profile_max)
    profile_ax.set_xticks([])
    profile_ax.spines[["top", "right"]].set_visible(False)
    if column == 0:
        profile_ax.set_ylabel(f"Mean {ANTIBODY} signal")
    else:
        profile_ax.tick_params(labelleft=False)

    image = None
    for group_index, (group, label) in enumerate(zip(groups, GROUP_LABELS)):
        grid_row = group_index + 1
        heatmap_ax = fig.add_subplot(grid[grid_row, column])
        image = heatmap_ax.imshow(
            group["heatmap"], aspect="auto", interpolation="nearest", cmap="Blues",
            vmin=0, vmax=heatmap_max,
            extent=[-upstream, downstream, len(group["heatmap"]), 0])
        heatmap_ax.axvline(0, color="black", linewidth=0.5, alpha=0.35)
        heatmap_ax.set_yticks([])
        if column == 0:
            heatmap_ax.set_ylabel(label, fontsize=10, labelpad=9)
        if grid_row == 2:
            heatmap_ax.set_xticks([-upstream, 0, downstream])
            heatmap_ax.set_xticklabels(["-1", "0", "+1"])
            heatmap_ax.set_xlabel("Distance from region center (kb)")
        else:
            heatmap_ax.set_xticks([])
    return image


treat_header, treat_groups = read_matrix(TREAT_MATRIX)
ctrl_header, ctrl_groups = read_matrix(CTRL_MATRIX)
profile_max, heatmap_max = find_shared_limits([treat_groups, ctrl_groups], HEATMAP_MAX)

fig = plt.figure(figsize=(8.4, 8.0))
# Equal heights: both heatmaps show the same number of peaks.
grid = fig.add_gridspec(3, 3, width_ratios=[1, 1, 0.035],
                        height_ratios=[1.15, 1.7, 1.7], hspace=0.035, wspace=0.12)

plot_condition(fig, grid, 0, TREAT_TITLE, TREAT_COLOR, treat_header, treat_groups,
               profile_max, heatmap_max)
image = plot_condition(fig, grid, 1, CTRL_TITLE, CTRL_COLOR, ctrl_header, ctrl_groups,
                       profile_max, heatmap_max)

colorbar = fig.colorbar(image, cax=fig.add_subplot(grid[1:, 2]))
colorbar.set_label("SPMR-normalized signal", fontsize=9)

fig.legend(
    handles=[Line2D([0], [0], color="#444444", linewidth=2.2, linestyle="--",
                    label=f"{ANTIBODY} peak centres"),
             Line2D([0], [0], color="#444444", linewidth=2.5, linestyle="-",
                    label="Max-valley NFR centres")],
    loc="lower center", bbox_to_anchor=(0.5, 0.005), ncol=2, frameon=False)
fig.suptitle(f"{ANTIBODY} signal centered on peaks and their max-valley NFRs",
             fontsize=15, y=0.99)
fig.subplots_adjust(left=0.15, right=0.91, top=0.90, bottom=0.11)

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
fig.savefig(PDF_FILE, bbox_inches="tight")
fig.savefig(PNG_FILE, dpi=300, bbox_inches="tight")
plt.close(fig)
