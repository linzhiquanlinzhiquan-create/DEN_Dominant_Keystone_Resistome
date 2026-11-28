from pathlib import Path

import matplotlib
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgba


# The archived plotting table uses the earlier panel number, Fig2E.
INPUT = Path("Fig2E_B5_vs_OtherLCC_MGE_count_data.csv")
OUTPUT = Path("Fig2G_MGE_count")
GROUPS = ("Keystone B5", "Other LCC")
COLORS = ("#2E86AB", "#78A96B")
EDGES = ("#075E87", "#4A873E")


def main():
    data = pd.read_csv(INPUT)
    groups = [data.loc[data["Group"].eq(name)] for name in GROUPS]
    values = [group["MGE_count"].to_numpy() for group in groups]

    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "axes.labelsize": 10.5,
        "xtick.labelsize": 9.5,
        "ytick.labelsize": 9.5,
        "axes.linewidth": 0.75,
        "xtick.major.width": 0.75,
        "ytick.major.width": 0.75,
        "pdf.fonttype": 42,
    })

    fig, ax = plt.subplots(figsize=(4.05, 3.15), facecolor="white")
    violin = ax.violinplot(
        values, positions=[0, 1], widths=0.62, points=240, bw_method=0.35,
        showmeans=False, showmedians=False, showextrema=False,
    )
    for body, edge in zip(violin["bodies"], EDGES):
        body.set_facecolor("none")
        body.set_edgecolor(edge)
        body.set_linewidth(2.6)
        body.set_alpha(1.0)

    for i, (group, counts, color, edge) in enumerate(zip(groups, values, COLORS, EDGES)):
        ax.boxplot(
            [counts], positions=[i], widths=0.28, whis=1.5, patch_artist=True,
            showfliers=False, manage_ticks=False, zorder=4,
            boxprops={"facecolor": to_rgba(color, 0.52), "edgecolor": edge, "linewidth": 1.9},
            medianprops={"color": "#222222", "linewidth": 2.1},
            whiskerprops={"color": edge, "linewidth": 1.7},
            capprops={"color": edge, "linewidth": 1.7},
        )
        large_group = len(group) > 500
        ax.scatter(
            group["plot_x"], group["plot_y"], s=7 if large_group else 23,
            facecolors=to_rgba(color, 0.08 if large_group else 0.24),
            edgecolors=to_rgba(edge, 0.18 if large_group else 0.48),
            linewidths=0.30 if large_group else 0.75, zorder=3,
        )

    # Use the archived effect size and BH-adjusted P value from the full test family.
    stats = data.iloc[0]
    label = f"$r_{{rb}}$ = {stats['r_rb']:.3f}\n$P_{{BH}}$ = {stats['Wilcoxon_BH_P']:.5f}"
    ax.plot([0, 0, 1, 1], [222, 228, 228, 222], color="#333333", linewidth=1.35, clip_on=False)
    ax.text(0.5, 230, label, ha="center", va="bottom", fontsize=9.5, linespacing=1.12)

    ax.set(xlim=(-0.58, 1.58), ylim=(-5, 259), yticks=range(0, 251, 50))
    ax.set_xticks([0, 1], [f"{name}\n(n = {len(group):,})" for name, group in zip(GROUPS, groups)])
    ax.tick_params(axis="x", pad=5)
    ax.set_ylabel("MGE count", labelpad=8)
    ax.spines[["top", "right"]].set_visible(False)
    fig.subplots_adjust(left=0.23, right=0.97, bottom=0.245, top=0.94)
    fig.savefig(OUTPUT.with_suffix(".pdf"))
    fig.savefig(OUTPUT.with_suffix(".png"), dpi=600)
    plt.close(fig)


if __name__ == "__main__":
    main()
