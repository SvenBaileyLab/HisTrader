#!/usr/bin/env python3
"""Plot treatment and control replicate correlations in one figure (step 11)."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns

import project_config


CONFIG = project_config.load()
OUT = Path("results/01b_replicate_correlation")
CONDITIONS = [
    (CONFIG["TREAT_LABEL"], CONFIG["TREAT_NAME"], "Blues"),
    (CONFIG["CTRL_LABEL"], CONFIG["CTRL_NAME"], "Purples"),
]


def correlation_matrix(condition):
    path = OUT / f"{condition}.replicate_bin_counts.tsv"
    table = pd.read_csv(path, sep="\t")

    # multiBamSummary writes chromosome, start and end in the first 3 columns.
    signals = table.iloc[:, 3:].apply(pd.to_numeric, errors="coerce").fillna(0)
    signals = signals.loc[signals.sum(axis=1) > 0]

    # Short labels keep the combined figure readable.
    signals.columns = [name.split("_REP")[-1].replace("'", "") for name in signals.columns]
    signals.columns = [f"REP{name}" if name.isdigit() else name for name in signals.columns]
    return signals.corr(method="spearman")


def main():
    sns.set_theme(style="white", font_scale=1.05)
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.6), constrained_layout=True)

    for axis, (condition, title, palette) in zip(axes, CONDITIONS):
        correlation = correlation_matrix(condition)
        sns.heatmap(
            correlation,
            ax=axis,
            cmap=palette,
            vmin=0,
            vmax=1,
            square=True,
            annot=True,
            fmt=".3f",
            linewidths=1,
            linecolor="white",
            cbar_kws={"label": "Spearman correlation", "shrink": 0.75},
        )
        axis.set_title(title, fontweight="bold")
        axis.set_xlabel("Replicate")
        axis.set_ylabel("Replicate")
        axis.tick_params(axis="x", rotation=0)
        axis.tick_params(axis="y", rotation=0)

    fig.suptitle(f"{CONFIG['ANTIBODY']} replicate correlation by condition",
                 fontweight="bold")
    fig.savefig(OUT / "replicate_correlation_by_condition.png", dpi=300)
    fig.savefig(OUT / "replicate_correlation_by_condition.pdf")
    plt.close(fig)


if __name__ == "__main__":
    main()
