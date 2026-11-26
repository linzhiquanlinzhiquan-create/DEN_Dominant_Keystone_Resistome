#!/usr/bin/env python3
"""Create the Fig. 1E ARG-count box/jitter plot and audit-ready data."""

from __future__ import annotations

import argparse
import os
import shutil
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", str(Path(".mplconfig").resolve()))

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats


DEFAULT_INPUT = Path("source_data/Dominant_MAG_ARG_RGI_Wilcoxon_reclassified_summary.xlsx")
DEFAULT_OUTPUT = Path(".")

GROUP_ORDER = ["Dom_P", "Dom_N"]
GROUP_LABELS = {"Dom_P": "Dom_P\n(n = 23)", "Dom_N": "Dom_N\n(n = 139)"}
GROUP_COLORS = {"Dom_P": "#2E86AB", "Dom_N": "#78A96B"}
GROUP_EDGES = {"Dom_P": "#075E87", "Dom_N": "#4A873E"}
JITTER_SEED = 20260911


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=DEFAULT_INPUT, help="Source XLSX workbook")
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT, help="Output directory")
    return parser.parse_args()


def load_data(input_path: Path) -> tuple[pd.DataFrame, pd.Series]:
    raw = pd.read_excel(input_path, sheet_name="逐bin数据")
    required = {"bin", "type", "Denitrifier_type", "ARG_count"}
    missing = required.difference(raw.columns)
    if missing:
        raise ValueError(f"Missing columns in 逐bin数据: {sorted(missing)}")

    plot_data = raw.loc[
        raw["type"].isin(GROUP_ORDER), ["bin", "type", "Denitrifier_type", "ARG_count"]
    ].copy()
    if plot_data["ARG_count"].isna().any():
        raise ValueError("ARG_count contains missing values")
    if (plot_data["ARG_count"] < 0).any():
        raise ValueError("ARG_count contains negative values")
    if plot_data.duplicated("bin").any():
        raise ValueError("Duplicate bin identifiers detected")

    summary_raw = pd.read_excel(input_path, sheet_name="统计汇总", header=None)
    header_hits = summary_raw.index[summary_raw.iloc[:, 0].astype(str).str.strip().eq("指标")]
    if len(header_hits) != 1:
        raise ValueError("Could not identify the statistics header row")
    header_row = int(header_hits[0])
    summary = summary_raw.iloc[header_row + 1 :].copy()
    summary.columns = summary_raw.iloc[header_row].tolist()
    stat_rows = summary.loc[summary["指标"].astype(str).str.strip().eq("ARG_count")]
    if len(stat_rows) != 1:
        raise ValueError("Expected one ARG_count statistics row")
    return plot_data, stat_rows.iloc[0]


def validate_and_prepare(plot_data: pd.DataFrame, stat_row: pd.Series) -> tuple[pd.DataFrame, dict]:
    counts = plot_data.groupby("type")["ARG_count"].size().to_dict()
    expected_counts = {"Dom_P": 23, "Dom_N": 139}
    if counts != expected_counts:
        raise ValueError(f"Unexpected group sizes: {counts}")

    medians = plot_data.groupby("type")["ARG_count"].median().to_dict()
    if medians != {"Dom_P": 7.0, "Dom_N": 6.0}:
        raise ValueError(f"Unexpected medians: {medians}")

    p_values = plot_data.loc[plot_data["type"].eq("Dom_P"), "ARG_count"].to_numpy()
    n_values = plot_data.loc[plot_data["type"].eq("Dom_N"), "ARG_count"].to_numpy()
    test = stats.mannwhitneyu(
        p_values,
        n_values,
        alternative="two-sided",
        method="asymptotic",
        use_continuity=True,
    )
    r_rb = 2 * float(test.statistic) / (len(p_values) * len(n_values)) - 1

    source_stats = {
        "W": float(stat_row["W"]),
        "P_raw": float(stat_row["P_raw"]),
        "P_BH": float(stat_row["P_BH"]),
        "r_rb": float(stat_row["r_rb"]),
    }
    if abs(float(test.statistic) - source_stats["W"]) > 1e-12:
        raise ValueError("Recomputed W does not match the workbook")
    if abs(float(test.pvalue) - source_stats["P_raw"]) > 1e-6:
        raise ValueError("Recomputed P_raw does not match the workbook")
    if abs(r_rb - source_stats["r_rb"]) > 1e-6:
        raise ValueError("Recomputed r_rb does not match the workbook")

    prepared = plot_data.copy()
    prepared["group_order"] = prepared["type"].map({"Dom_P": 1, "Dom_N": 2})
    prepared["group_n"] = prepared["type"].map(expected_counts)
    prepared["group_color"] = prepared["type"].map(GROUP_COLORS)

    rng = np.random.default_rng(JITTER_SEED)
    jitter_x = np.empty(len(prepared), dtype=float)
    for position, group in enumerate(GROUP_ORDER):
        idx = np.flatnonzero(prepared["type"].to_numpy() == group)
        offsets = np.clip(rng.normal(loc=0.0, scale=0.105, size=len(idx)), -0.24, 0.24)
        jitter_x[idx] = position + offsets
    prepared["plot_x"] = prepared["type"].map({"Dom_P": 0.0, "Dom_N": 1.0})
    prepared["jitter_x"] = jitter_x
    prepared["jitter_y"] = prepared["ARG_count"] + rng.uniform(-0.14, 0.14, size=len(prepared))
    prepared = prepared.sort_values(["group_order", "bin"], kind="stable").reset_index(drop=True)

    stats_out = {
        "metric": "ARG_count",
        "Dom_P_n": expected_counts["Dom_P"],
        "Dom_N_n": expected_counts["Dom_N"],
        "Dom_P_median": medians["Dom_P"],
        "Dom_N_median": medians["Dom_N"],
        **source_stats,
        "test": "two-sided Wilcoxon rank-sum; asymptotic; continuity correction",
        "multiple_testing": "Benjamini-Hochberg correction across 6 metrics",
        "jitter_seed": JITTER_SEED,
    }
    return prepared, stats_out


def make_plot(prepared: pd.DataFrame, stats_out: dict, output_dir: Path) -> None:
    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
            "axes.unicode_minus": False,
        }
    )

    # Square final page; the axes height matches the B/C plotting panels.
    fig, ax = plt.subplots(figsize=(170 / 25.4, 170 / 25.4), facecolor="white")
    positions = [0, 1]
    datasets = [
        prepared.loc[prepared["type"].eq(group), "ARG_count"].to_numpy()
        for group in GROUP_ORDER
    ]

    for position, group, values in zip(positions, GROUP_ORDER, datasets):
        box = ax.boxplot(
            [values],
            positions=[position],
            widths=0.42,
            patch_artist=True,
            showfliers=False,
            whis=1.5,
            manage_ticks=False,
            zorder=4,
            boxprops={"facecolor": mpl.colors.to_rgba(GROUP_COLORS[group], 0.52), "edgecolor": GROUP_EDGES[group], "linewidth": 1.9},
            medianprops={"color": "#222222", "linewidth": 2.1},
            whiskerprops={"color": GROUP_EDGES[group], "linewidth": 1.7},
            capprops={"color": GROUP_EDGES[group], "linewidth": 1.7},
        )
        for patch in box["boxes"]:
            patch.set_zorder(4)

        # Keep every sample-level node; only the violin outline is omitted.
        subset = prepared.loc[prepared["type"].eq(group)]
        ax.scatter(
            subset["jitter_x"],
            subset["jitter_y"],
            s=23,
            facecolors=mpl.colors.to_rgba(GROUP_COLORS[group], 0.24),
            edgecolors=mpl.colors.to_rgba(GROUP_EDGES[group], 0.48),
            linewidths=0.75,
            zorder=3,
        )

    bracket_y = 27.0
    bracket_h = 0.65
    ax.plot(
        [0, 0, 1, 1],
        [bracket_y, bracket_y + bracket_h, bracket_y + bracket_h, bracket_y],
        color="#333333",
        linewidth=1.35,
        clip_on=False,
    )
    annotation = f"$r_{{rb}}$ = {stats_out['r_rb']:.3f}\n$P_{{BH}}$ = {stats_out['P_BH']:.3f}"
    ax.text(0.5, bracket_y + bracket_h + 0.35, annotation, ha="center", va="bottom", fontsize=14, linespacing=1.15)

    ax.set_xlim(-0.58, 1.58)
    ax.set_ylim(-0.7, 31.0)
    ax.set_yticks(np.arange(0, 26, 5))
    ax.set_ylabel("ARG count", fontsize=18, labelpad=14)
    ax.set_xlabel("")
    ax.set_xticks(positions)
    ax.set_xticklabels([GROUP_LABELS[group] for group in GROUP_ORDER], fontsize=15)
    ax.tick_params(axis="y", labelsize=15, width=1.2, length=5)
    ax.tick_params(axis="x", width=1.2, length=5, pad=7)

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(1.8)
    ax.spines["bottom"].set_linewidth(1.8)
    ax.spines["left"].set_color("black")
    ax.spines["bottom"].set_color("black")
    ax.grid(False)
    ax.set_facecolor("white")

    ax.text(-0.16, 1.02, "e", transform=ax.transAxes, fontsize=22, fontweight="bold", ha="left", va="top")
    fig.subplots_adjust(left=0.20, right=0.965, bottom=0.20, top=0.84)

    pdf_path = output_dir / "Fig1E_ARG_count_violin_box.pdf"
    fig.savefig(pdf_path, facecolor="white")
    plt.close(fig)


def main() -> None:
    args = parse_args()
    input_path = args.input.resolve()
    output_dir = args.output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    plot_data, stat_row = load_data(input_path)
    prepared, stats_out = validate_and_prepare(plot_data, stat_row)

    prepared.to_csv(output_dir / "Fig1E_ARG_count_plot_data.csv", index=False, encoding="utf-8-sig")
    pd.DataFrame([stats_out]).to_csv(
        output_dir / "Fig1E_ARG_count_statistics.csv", index=False, encoding="utf-8-sig"
    )
    make_plot(prepared, stats_out, output_dir)

    script_target = output_dir / "plot_Fig1E_ARG_count.py"
    source_script = Path(__file__).resolve()
    if source_script != script_target.resolve():
        shutil.copy2(source_script, script_target)

    print(f"OUTPUT_DIR\t{output_dir}")
    print(f"GROUP_COUNTS\tDom_P={stats_out['Dom_P_n']}; Dom_N={stats_out['Dom_N_n']}")
    print(f"MEDIANS\tDom_P={stats_out['Dom_P_median']}; Dom_N={stats_out['Dom_N_median']}")
    print(f"STATISTICS\tW={stats_out['W']}; P_raw={stats_out['P_raw']}; P_BH={stats_out['P_BH']}; r_rb={stats_out['r_rb']}")


if __name__ == "__main__":
    main()
