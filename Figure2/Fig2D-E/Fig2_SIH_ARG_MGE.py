from __future__ import annotations

import argparse
import os
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", str(Path(os.getenv("TEMP", ".")) / "fig2_sih_mplconfig"))

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.ticker import FuncFormatter
from scipy.stats import mannwhitneyu


DEFAULT_SOURCE_DIR = Path(".")

GROUPS = ["Potential_keystone_ARG", "Other_ARG"]
GROUP_LABELS = {
    "Potential_keystone_ARG": "Potential keystone associated ARGs",
    "Other_ARG": "Other taxa associated ARGs",
}
GROUP_TICK_LABELS = {
    "Potential_keystone_ARG": "Potential keystone\nassociated ARGs",
    "Other_ARG": "Other taxa\nassociated ARGs",
}
COLORS = {
    "Potential_keystone_ARG": "#7F91BD",
    "Other_ARG": "#78CBBB",
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Plot Figure 2D-E from the supplied CSV tables."
    )
    parser.add_argument("--source-dir", type=Path, default=DEFAULT_SOURCE_DIR)
    parser.add_argument("--output-dir", type=Path, default=Path("."))
    return parser.parse_args()


def set_style() -> None:
    mpl.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 9.5,
            "axes.labelsize": 10.5,
            "xtick.labelsize": 9.5,
            "ytick.labelsize": 9.5,
            "legend.fontsize": 8.5,
            "axes.linewidth": 0.75,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "savefig.facecolor": "white",
        }
    )


def require_columns(frame: pd.DataFrame, required: set[str], name: str) -> None:
    missing = sorted(required.difference(frame.columns))
    if missing:
        raise ValueError(f"{name} is missing required columns: {missing}")


def load_panel_a(source_dir: Path) -> pd.DataFrame:
    path = source_dir / "keystone_distance.csv"
    if not path.is_file():
        path = source_dir / "Fig2_SIH_panelA_data.csv"
    data = pd.read_csv(path, encoding="utf-8-sig")
    required = {
        "analysis",
        "distance_bp",
        "group",
        "group_label",
        "n_ARG_with_MGE_within_distance",
        "fraction",
        "fraction_percent",
    }
    require_columns(data, required, path.name)
    data = data.loc[data["group"].isin(GROUPS), sorted(required)].copy()
    for column in [
        "distance_bp",
        "n_ARG_with_MGE_within_distance",
        "fraction",
        "fraction_percent",
    ]:
        data[column] = pd.to_numeric(data[column], errors="raise")
    data["distance_kb"] = data["distance_bp"] / 1000.0
    data["group_label"] = data["group"].map(GROUP_LABELS)
    data["series_order"] = data["group"].map({group: i + 1 for i, group in enumerate(GROUPS)})
    data = data.sort_values(["series_order", "distance_bp"], kind="stable").reset_index(drop=True)

    if data.groupby("group").size().to_dict() != {
        "Potential_keystone_ARG": 12,
        "Other_ARG": 12,
    }:
        raise ValueError("Panel A must contain 12 thresholds for each group.")
    for group in GROUPS:
        subset = data.loc[data["group"].eq(group)].sort_values("distance_bp")
        if not subset["distance_bp"].is_monotonic_increasing:
            raise ValueError(f"Panel A thresholds are not increasing for {group}.")
        if not subset["fraction_percent"].is_monotonic_increasing:
            raise ValueError(f"Panel A encounter fractions are not cumulative for {group}.")
    return data


def load_panel_b(source_dir: Path) -> tuple[pd.DataFrame, float]:
    path = source_dir / "keystone_ARG.csv"
    if not path.is_file():
        path = source_dir / "Fig2_SIH_panelB_data.csv"
    data = pd.read_csv(path, encoding="utf-8-sig")
    required = {"ARG_geneid", "group", "group_label", "sample", "contig_id", "minimum_distance_bp"}
    require_columns(data, required, path.name)
    data = data.loc[data["group"].isin(GROUPS), list(required)].copy()
    data["minimum_distance_bp"] = pd.to_numeric(data["minimum_distance_bp"], errors="raise")
    data["group_label"] = data["group"].map(GROUP_LABELS)
    data["group_order"] = data["group"].map({group: i + 1 for i, group in enumerate(GROUPS)})
    data = data.sort_values(["group_order", "ARG_geneid"], kind="stable").reset_index(drop=True)

    if data["minimum_distance_bp"].isna().any() or data["minimum_distance_bp"].lt(0).any():
        raise ValueError("Panel B distances must be finite, non-negative values.")
    counts = data.groupby("group", sort=False).size().to_dict()
    expected = {"Potential_keystone_ARG": 161, "Other_ARG": 612}
    if counts != expected:
        raise ValueError(f"Unexpected Panel B group counts: {counts}; expected {expected}.")

    potential = data.loc[data["group"].eq(GROUPS[0]), "minimum_distance_bp"].to_numpy()
    other = data.loc[data["group"].eq(GROUPS[1]), "minimum_distance_bp"].to_numpy()
    test = mannwhitneyu(potential, other, alternative="two-sided", method="asymptotic")
    return data, float(test.pvalue)


def draw_panel_a(axis: plt.Axes, data: pd.DataFrame) -> None:
    for group in GROUPS:
        subset = data.loc[data["group"].eq(group)].sort_values("distance_bp")
        x = subset["distance_kb"].to_numpy(dtype=float)
        y = subset["fraction_percent"].to_numpy(dtype=float)
        color = COLORS[group]
        axis.fill_between(x, 0, y, color=color, alpha=0.22, linewidth=0)
        axis.plot(x, y, color=color, linewidth=1.0, label=GROUP_LABELS[group])

    axis.set_xlim(0, 10.25)
    axis.set_ylim(0, 1.06)
    axis.set_xticks([0, 0.5, 1, 2, 3, 5, 7, 10])
    axis.xaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{value:g}"))
    axis.yaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{value:.1f}"))
    axis.set_xlabel("Distance threshold (kb)")
    axis.set_ylabel("Encounter fraction (%)")
    axis.legend(frameon=False, loc="upper left", handlelength=1.8, borderaxespad=0.4, labelspacing=0.25)

    for group, y_offset in zip(GROUPS, [0.025, -0.055]):
        endpoint = data.loc[data["group"].eq(group)].sort_values("distance_bp").iloc[-1]
        axis.text(
            9.9,
            float(endpoint["fraction_percent"]) + y_offset,
            f"{float(endpoint['fraction_percent']):.2f}%",
            color=COLORS[group],
            fontsize=8.8,
            ha="right",
            va="center",
        )


def draw_panel_b(axis: plt.Axes, data: pd.DataFrame, p_value: float) -> None:
    arrays = [
        data.loc[data["group"].eq(group), "minimum_distance_bp"].to_numpy(dtype=float)
        for group in GROUPS
    ]
    positions = [1, 2]

    violins = axis.violinplot(
        arrays,
        positions=positions,
        widths=0.78,
        showmeans=False,
        showmedians=False,
        showextrema=False,
        bw_method="scott",
    )
    for body, group in zip(violins["bodies"], GROUPS):
        body.set_facecolor("#FFFFFF")
        body.set_edgecolor(COLORS[group])
        body.set_alpha(1.0)
        body.set_linewidth(0.9)

    boxes = axis.boxplot(
        arrays,
        positions=positions,
        widths=0.23,
        patch_artist=True,
        showfliers=False,
        whis=1.5,
        medianprops={"linewidth": 1.0},
        whiskerprops={"linewidth": 0.75},
        capprops={"linewidth": 0.75},
        boxprops={"linewidth": 0.8},
    )
    for i, (patch, group) in enumerate(zip(boxes["boxes"], GROUPS)):
        color = COLORS[group]
        patch.set_facecolor("#FFFFFF")
        patch.set_edgecolor(color)
        boxes["medians"][i].set_color(color)
        boxes["whiskers"][2 * i].set_color(color)
        boxes["whiskers"][2 * i + 1].set_color(color)
        boxes["caps"][2 * i].set_color(color)
        boxes["caps"][2 * i + 1].set_color(color)

    counts = [len(values) for values in arrays]
    axis.set_xticks(positions)
    axis.set_xticklabels(
        [f"{GROUP_TICK_LABELS[group]}\n(n = {n:,})" for group, n in zip(GROUPS, counts)]
    )
    axis.set_ylabel("Nearest ARG-MGE distance (bp)")
    axis.yaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{value:,.0f}"))

    data_max = max(float(values.max()) for values in arrays)
    bracket_y = data_max * 1.055
    cap_height = data_max * 0.012
    axis.plot(
        [positions[0], positions[0], positions[1], positions[1]],
        [bracket_y - cap_height, bracket_y, bracket_y, bracket_y - cap_height],
        color="#222222",
        linewidth=0.75,
        clip_on=False,
    )
    axis.text(
        1.5,
        bracket_y + data_max * 0.008,
        rf"$p = {p_value / 10 ** np.floor(np.log10(p_value)):.2f} \times 10^{{{int(np.floor(np.log10(p_value)))}}}$",
        ha="center",
        va="bottom",
        fontsize=9.5,
    )
    axis.set_ylim(0, data_max * 1.14)


def create_figure(panel_a: pd.DataFrame, panel_b: pd.DataFrame, p_value: float, output_dir: Path) -> None:
    figure, axes = plt.subplots(
        2,
        1,
        figsize=(4.05, 6.30),
    )
    draw_panel_a(axes[0], panel_a)
    draw_panel_b(axes[1], panel_b, p_value)

    for label, axis in zip(["a", "b"], axes):
        axis.text(
            -0.16,
            1.045,
            label,
            transform=axis.transAxes,
            fontsize=12.0,
            fontweight="bold",
            ha="left",
            va="top",
        )

    figure.subplots_adjust(left=0.23, right=0.97, bottom=0.10, top=0.97, hspace=0.50)
    stem = output_dir / "Fig2_SIH_ARG_MGE_proximity"
    figure.savefig(stem.with_suffix(".png"), dpi=600)
    figure.savefig(stem.with_suffix(".pdf"))
    plt.close(figure)


def main() -> None:
    args = parse_args()
    source_dir = args.source_dir.resolve()
    output_dir = args.output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    set_style()
    panel_a = load_panel_a(source_dir)
    panel_b, p_value = load_panel_b(source_dir)

    if source_dir != output_dir:
        panel_a.to_csv(output_dir / "Fig2_SIH_panelA_data.csv", index=False, encoding="utf-8-sig")
        panel_b.to_csv(output_dir / "Fig2_SIH_panelB_data.csv", index=False, encoding="utf-8-sig")
    create_figure(panel_a, panel_b, p_value, output_dir)

    print(f"panel_a_rows={len(panel_a)}")
    print(f"panel_b_rows={len(panel_b)}")
    print(f"panel_b_counts={panel_b.groupby('group', sort=False).size().to_dict()}")
    print(f"wilcoxon_p={p_value:.15g}")
    print(f"output_dir={output_dir}")


if __name__ == "__main__":
    main()
