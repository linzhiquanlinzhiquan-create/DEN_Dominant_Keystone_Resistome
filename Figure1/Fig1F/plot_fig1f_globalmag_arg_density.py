#!/usr/bin/env python3
"""Plot two global-MAG ARG-density comparisons in the Fig. 1E style."""

from __future__ import annotations

import argparse
import math
import os
import shutil
from pathlib import Path

import numpy as np
import pandas as pd


SOURCE_DIR = Path("source_data")
DEFAULT_OUTPUT = Path(".")

RAW_FILE = SOURCE_DIR / "Dom_global.csv"
STATS_OTHERS = SOURCE_DIR / "Dominant_2_Dom_DNB_vs_Others_Wilcoxon.csv"
STATS_NONDOM = SOURCE_DIR / "Dominant_2_DNBvsNonDNB_Wilcoxon.csv"

BLUE = "#2E86AB"
BLUE_EDGE = "#075E87"
GREEN = "#78A96B"
GREEN_EDGE = "#4A873E"
JITTER_SEED = 20260927


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
    return parser.parse_args()


def configure_matplotlib(output_dir: Path) -> None:
    cache = output_dir / ".mplconfig"
    cache.mkdir(parents=True, exist_ok=True)
    os.environ.setdefault("MPLCONFIGDIR", str(cache))
    import matplotlib as mpl

    mpl.use("Agg")
    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
            "font.size": 13,
            "axes.labelsize": 18,
            "xtick.labelsize": 15,
            "ytick.labelsize": 15,
            "axes.linewidth": 1.8,
            "axes.unicode_minus": False,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
        }
    )


def load_sources() -> tuple[pd.DataFrame, pd.Series, pd.Series]:
    raw = pd.read_csv(RAW_FILE)
    required = {"Genome", "Dom", "Denitrifier_type", "ARG_count", "Genome_size"}
    missing = required.difference(raw.columns)
    if missing:
        raise ValueError(f"Missing columns in Dom_global.csv: {sorted(missing)}")
    if raw["Genome"].duplicated().any():
        raise ValueError("Duplicated Genome identifiers in Dom_global.csv")
    if len(raw) != 6332:
        raise ValueError(f"Expected 6332 MAGs, found {len(raw)}")

    raw = raw.copy()
    raw["Dom"] = raw["Dom"].astype(str).str.strip()
    raw["Denitrifier_type"] = raw["Denitrifier_type"].astype(str).str.strip().str.lower()
    raw["ARG_count"] = pd.to_numeric(raw["ARG_count"], errors="raise")
    raw["Genome_size"] = pd.to_numeric(raw["Genome_size"], errors="raise")
    if (raw["Genome_size"] <= 0).any() or (raw["ARG_count"] < 0).any():
        raise ValueError("ARG_count or Genome_size contains invalid values")
    raw["ARG_density"] = raw["ARG_count"] / (raw["Genome_size"] / 1_000_000.0)
    raw["is_DNB"] = raw["Denitrifier_type"].ne("non") & raw["Denitrifier_type"].ne("")
    raw["is_Dom_DNB"] = raw["Dom"].eq("Dom_P") & raw["is_DNB"]
    raw["is_NonDom_DNB"] = raw["Dom"].eq("Dom_N") & raw["is_DNB"]

    s_others = pd.read_csv(STATS_OTHERS)
    s_nondom = pd.read_csv(STATS_NONDOM)
    s_others = s_others.loc[s_others["Variable"].eq("ARG_density")]
    s_nondom = s_nondom.loc[s_nondom["Variable"].eq("ARG_density")]
    if len(s_others) != 1 or len(s_nondom) != 1:
        raise ValueError("Expected one ARG_density row in each statistics file")
    return raw, s_others.iloc[0], s_nondom.iloc[0]


def recompute_and_validate(
    values_left: np.ndarray,
    values_right: np.ndarray,
    source: pd.Series,
    expected_n: tuple[int, int],
) -> dict[str, object]:
    from scipy import stats

    if (len(values_left), len(values_right)) != expected_n:
        raise ValueError(
            f"Unexpected sample sizes {(len(values_left), len(values_right))}; expected {expected_n}"
        )
    test = stats.mannwhitneyu(
        values_left,
        values_right,
        alternative="two-sided",
        method="asymptotic",
        use_continuity=True,
    )
    u = float(test.statistic)
    r_rb = 2.0 * u / (len(values_left) * len(values_right)) - 1.0
    source_u = float(source["Wilcoxon_W"])
    source_p = float(source["P_raw"])
    source_rrb = float(source["r_rb"])
    if not math.isclose(u, source_u, rel_tol=0, abs_tol=1e-9):
        raise ValueError(f"Recomputed U={u} differs from source W={source_u}")
    if not math.isclose(float(test.pvalue), source_p, rel_tol=1e-8, abs_tol=1e-14):
        raise ValueError(f"Recomputed P={test.pvalue} differs from source P={source_p}")
    if not math.isclose(r_rb, source_rrb, rel_tol=0, abs_tol=1e-12):
        raise ValueError(f"Recomputed r_rb={r_rb} differs from source r_rb={source_rrb}")
    return {
        "n_left": len(values_left),
        "n_right": len(values_right),
        "median_left": float(np.median(values_left)),
        "median_right": float(np.median(values_right)),
        "W": source_u,
        "P_raw": source_p,
        "P_BH": float(source["P_BH"]),
        "r_rb": source_rrb,
        "test": "two-sided Mann-Whitney-Wilcoxon rank-sum; asymptotic; continuity and tie correction",
        "multiple_testing": "Benjamini-Hochberg correction across ARG_count and ARG_density within comparison",
    }


def prepare_comparisons(raw: pd.DataFrame, s_others: pd.Series, s_nondom: pd.Series):
    dom = raw.loc[raw["is_Dom_DNB"]].copy()
    others = raw.loc[~raw["is_Dom_DNB"]].copy()
    nondom = raw.loc[raw["is_NonDom_DNB"]].copy()

    comparison_specs = [
        {
            "comparison": "Dom_DNB vs Other taxa",
            "left": dom,
            "right": others,
            "left_name": "Dom_DNB",
            "right_name": "Other taxa",
            "source": s_others,
            "expected_n": (23, 6309),
            "stem": "Fig1F_ARG_density_Dom_DNB_vs_Other_taxa",
        },
        {
            "comparison": "Dom_DNB vs NonDom_DNB",
            "left": dom,
            "right": nondom,
            "left_name": "Dom_DNB",
            "right_name": "NonDom_DNB",
            "source": s_nondom,
            "expected_n": (23, 2628),
            "stem": "Fig1F_ARG_density_Dom_DNB_vs_NonDom_DNB",
        },
    ]

    results = []
    for index, spec in enumerate(comparison_specs):
        left_values = spec["left"]["ARG_density"].to_numpy(dtype=float)
        right_values = spec["right"]["ARG_density"].to_numpy(dtype=float)
        stats_out = recompute_and_validate(
            left_values, right_values, spec["source"], spec["expected_n"]
        )
        stats_out["comparison"] = spec["comparison"]
        stats_out["metric"] = "ARG_density"

        rng = np.random.default_rng(JITTER_SEED + index)
        frames = []
        for position, (frame, name, color) in enumerate(
            [
                (spec["left"], spec["left_name"], BLUE),
                (spec["right"], spec["right_name"], GREEN),
            ]
        ):
            out = frame[["Genome", "Dom", "Denitrifier_type", "ARG_count", "Genome_size", "ARG_density"]].copy()
            offsets = np.clip(rng.normal(0.0, 0.105, len(out)), -0.24, 0.24)
            out["Comparison"] = spec["comparison"]
            out["Group"] = name
            out["group_order"] = position + 1
            out["group_n"] = len(out)
            out["group_color"] = color
            out["plot_x"] = position + offsets
            out["jitter_x"] = offsets
            out["plot_y"] = out["ARG_density"]
            frames.append(out)
        prepared = pd.concat(frames, ignore_index=True)
        prepared = prepared.sort_values(["group_order", "Genome"], kind="stable").reset_index(drop=True)

        results.append({**spec, "prepared": prepared, "stats": stats_out})
    return results


def make_plot(item: dict[str, object], output_dir: Path) -> None:
    import matplotlib as mpl
    import matplotlib.pyplot as plt

    prepared: pd.DataFrame = item["prepared"]
    stats_out: dict[str, object] = item["stats"]
    left_name = str(item["left_name"])
    right_name = str(item["right_name"])
    group_names = [left_name, right_name]
    colors = [BLUE, GREEN]
    edges = [BLUE_EDGE, GREEN_EDGE]
    positions = [0, 1]
    arrays = [
        prepared.loc[prepared["Group"].eq(group), "ARG_density"].to_numpy(dtype=float)
        for group in group_names
    ]

    # Square final page; the axes height matches the B/C plotting panels.
    fig, ax = plt.subplots(figsize=(170 / 25.4, 170 / 25.4), facecolor="white")
    violin = ax.violinplot(
        arrays,
        positions=positions,
        widths=0.62,
        showmeans=False,
        showmedians=False,
        showextrema=False,
        bw_method=0.35,
        points=240,
    )
    for body, color, edge in zip(violin["bodies"], colors, edges):
        # Keep the violin interior completely white/transparent.  Color is
        # reserved for the outer distribution contour and the box itself.
        body.set_facecolor("none")
        body.set_edgecolor(edge)
        body.set_linewidth(2.6)
        body.set_alpha(1.0)

    for position, group, color, edge, values in zip(positions, group_names, colors, edges, arrays):
        box = ax.boxplot(
            [values],
            positions=[position],
            widths=0.28,
            patch_artist=True,
            showfliers=False,
            whis=1.5,
            manage_ticks=False,
            zorder=4,
            boxprops={
                "facecolor": mpl.colors.to_rgba(color, 0.52),
                "edgecolor": edge,
                "linewidth": 1.9,
            },
            medianprops={"color": "#222222", "linewidth": 2.1},
            whiskerprops={"color": edge, "linewidth": 1.7},
            capprops={"color": edge, "linewidth": 1.7},
        )
        for patch in box["boxes"]:
            patch.set_zorder(4)

        subset = prepared.loc[prepared["Group"].eq(group)]
        large_group = len(subset) > 500
        ax.scatter(
            subset["plot_x"],
            subset["plot_y"],
            s=7 if large_group else 23,
            facecolors=mpl.colors.to_rgba(color, 0.08 if large_group else 0.24),
            edgecolors=mpl.colors.to_rgba(edge, 0.18 if large_group else 0.48),
            linewidths=0.30 if large_group else 0.75,
            zorder=3,
        )

    data_max = max(float(np.max(arrays[0])), float(np.max(arrays[1])))
    bracket_y = data_max + 0.60
    bracket_h = 0.36
    ax.plot(
        [0, 0, 1, 1],
        [bracket_y, bracket_y + bracket_h, bracket_y + bracket_h, bracket_y],
        color="#333333",
        linewidth=1.35,
        clip_on=False,
    )
    annotation = (
        f"$r_{{rb}}$ = {float(stats_out['r_rb']):.3f}\n"
        f"$P_{{BH}}$ = {float(stats_out['P_BH']):.5e}"
    )
    ax.text(
        0.5,
        bracket_y + bracket_h + 0.18,
        annotation,
        ha="center",
        va="bottom",
        fontsize=14,
        linespacing=1.15,
    )

    top = data_max + 2.35
    ax.set_xlim(-0.58, 1.58)
    ax.set_ylim(-0.55, top)
    ax.set_yticks(np.arange(0, data_max + 0.001, 5))
    ax.set_ylabel(r"ARG density (ARGs Mb$^{-1}$)", labelpad=12)
    ax.set_xlabel("")
    labels = [
        f"{left_name}\n(n = {int(stats_out['n_left'])})",
        f"{right_name}\n(n = {int(stats_out['n_right'])})",
    ]
    ax.set_xticks(positions, labels)
    ax.tick_params(axis="y", width=1.2, length=4)
    ax.tick_params(axis="x", width=1.2, length=4, pad=5)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(1.8)
    ax.spines["bottom"].set_linewidth(1.8)
    ax.grid(False)
    ax.set_facecolor("white")
    ax.text(-0.16, 1.02, "f", transform=ax.transAxes, fontsize=22, fontweight="bold", ha="left", va="top")
    fig.subplots_adjust(left=0.22, right=0.965, bottom=0.20, top=0.84)

    stem = str(item["stem"])
    fig.savefig(output_dir / f"{stem}.pdf", facecolor="white")
    plt.close(fig)
    prepared.to_csv(output_dir / f"{stem}_plot_data.csv", index=False, encoding="utf-8-sig")


def main() -> None:
    args = parse_args()
    output_dir = args.output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    configure_matplotlib(output_dir)

    raw, s_others, s_nondom = load_sources()
    comparisons = prepare_comparisons(raw, s_others, s_nondom)
    statistics = []
    for item in comparisons:
        make_plot(item, output_dir)
        statistics.append(item["stats"])
    pd.DataFrame(statistics).to_csv(
        output_dir / "Fig1F_globalMAG_ARG_density_statistics.csv",
        index=False,
        encoding="utf-8-sig",
    )

    readme = (
        "Fig. 1F global-MAG ARG-density comparisons\n"
        "=============================================\n"
        f"Raw MAG data: {RAW_FILE}\n"
        f"Dom_DNB vs Other taxa statistics: {STATS_OTHERS}\n"
        f"Dom_DNB vs NonDom_DNB statistics: {STATS_NONDOM}\n"
        "Dom_DNB = Dom == Dom_P and Denitrifier_type != non.\n"
        "NonDom_DNB = Dom == Dom_N and Denitrifier_type != non.\n"
        "Other taxa = every MAG not classified as Dom_DNB.\n"
        "ARG_density = ARG_count / (Genome_size / 1e6).\n"
        "All observations are plotted. Jitter is display-only and reproducible.\n"
        "Style: unfilled violin interior; colored box fill and group-colored outlines.\n"
        f"Jitter seed: {JITTER_SEED}.\n"
    )
    (output_dir / "README.txt").write_text(readme, encoding="utf-8")
    source_script = Path(__file__).resolve()
    script_target = (output_dir / "plot_fig1f_globalmag_arg_density.py").resolve()
    if source_script != script_target:
        shutil.copy2(source_script, script_target)

    print(pd.DataFrame(statistics).to_string(index=False))
    print(f"\nOutputs written to: {output_dir}")


if __name__ == "__main__":
    main()
