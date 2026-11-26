#!/usr/bin/env python3
"""Create the portrait Fig. 1G PGLS effect-size panel for ARG density."""

from __future__ import annotations

import argparse
import os
import shutil
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", str(Path(".mplconfig").resolve()))

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd


DEFAULT_INPUT = Path("source_data/03_PGLS_DomStatus_key_results.csv")
DEFAULT_OUTPUT = Path(".")

MODEL_ORDER = ["ARG_density_primary", "ARG_density_genome_size_sensitivity"]
MODEL_LABELS = {
    "ARG_density_primary": "PL+CP",
    "ARG_density_genome_size_sensitivity": "PL+CP+GS",
}

PURPLE = "#8A007A"
PURPLE_LIGHT = "#B54AA7"
ZERO_LINE = "#B247A1"
HEADER_FILL = "#E8E8E8"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=DEFAULT_INPUT, help="PGLS key-results CSV")
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT, help="Output directory")
    return parser.parse_args()


def format_p(value: float) -> str:
    """Report a concrete P value rather than an inequality."""
    return f"P = {value:.5f}"


def load_and_prepare(input_path: Path) -> pd.DataFrame:
    raw = pd.read_csv(input_path)
    required = {
        "Estimate",
        "StdErr",
        "p.value",
        "Term",
        "CI95_low",
        "CI95_high",
        "Model",
        "N",
        "Lambda",
        "AIC",
        "R2",
        "Adj_R2",
    }
    missing = required.difference(raw.columns)
    if missing:
        raise ValueError(f"Missing required columns: {sorted(missing)}")

    selected = raw.loc[
        raw["Model"].isin(MODEL_ORDER) & raw["Term"].eq("DomStatusDom_DNB")
    ].copy()
    if len(selected) != 2 or set(selected["Model"]) != set(MODEL_ORDER):
        raise ValueError("Expected exactly one DomStatusDom_DNB row for each ARG-density model")

    selected["model_order"] = selected["Model"].map({name: i + 1 for i, name in enumerate(MODEL_ORDER)})
    selected["model_label"] = selected["Model"].map(MODEL_LABELS)
    selected["outcome_label"] = "ARG density"
    selected["effect_label"] = "Effect size"
    selected["effect_scale"] = "Dom_DNB coefficient on log1p(ARG density) scale"
    selected["p_label"] = selected["p.value"].map(format_p)
    selected["source_file"] = input_path.name
    selected = selected.sort_values("model_order", kind="stable").reset_index(drop=True)

    numeric_cols = ["Estimate", "StdErr", "p.value", "CI95_low", "CI95_high", "N", "Lambda"]
    if selected[numeric_cols].isna().any().any():
        raise ValueError("Selected PGLS results contain missing numeric values")
    if not ((selected["CI95_low"] < selected["Estimate"]) & (selected["Estimate"] < selected["CI95_high"])).all():
        raise ValueError("Estimate is not contained within its reported 95% CI")
    if not (selected["N"].astype(int) == 2650).all():
        raise ValueError("Unexpected model sample size")

    return selected[
        [
            "model_order",
            "model_label",
            "Model",
            "outcome_label",
            "effect_label",
            "effect_scale",
            "Term",
            "Estimate",
            "StdErr",
            "CI95_low",
            "CI95_high",
            "p.value",
            "p_label",
            "N",
            "Lambda",
            "AIC",
            "R2",
            "Adj_R2",
            "source_file",
        ]
    ]


def make_plot(data: pd.DataFrame, output_dir: Path) -> None:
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

    # Match the delivered height of the neighboring Fig. 1 panels while
    # keeping this two-estimate panel substantially narrower.
    fig, ax = plt.subplots(figsize=(2.95, 4.80), facecolor="white")
    x = np.arange(len(data), dtype=float)
    estimate = data["Estimate"].to_numpy(dtype=float)
    ci_low = data["CI95_low"].to_numpy(dtype=float)
    ci_high = data["CI95_high"].to_numpy(dtype=float)
    yerr = np.vstack([estimate - ci_low, ci_high - estimate])
    colors = [PURPLE, PURPLE_LIGHT]

    ax.axhline(0.0, color=ZERO_LINE, linewidth=1.25, linestyle=(0, (3, 3)), alpha=0.85, zorder=1)

    for i, color in enumerate(colors):
        ax.errorbar(
            x[i],
            estimate[i],
            yerr=yerr[:, i : i + 1],
            fmt="o",
            markersize=8.2,
            markerfacecolor="white",
            markeredgecolor=color,
            markeredgewidth=2.2,
            ecolor=color,
            elinewidth=2.0,
            capsize=5.0,
            capthick=1.8,
            zorder=3,
        )
        ax.text(
            x[i],
            ci_high[i] + 0.020,
            data.loc[i, "p_label"],
            ha="center",
            va="bottom",
            fontsize=9.4,
            color="#222222",
        )

    ax.set_xlim(-0.58, 1.58)
    ax.set_ylim(-0.055, 0.285)
    ax.set_yticks([0.0, 0.1, 0.2])
    ax.set_yticklabels(["0.0", "0.1", "0.2"])
    ax.set_xticks(x)
    ax.set_xticklabels(data["model_label"].tolist(), fontsize=10.8)
    ax.set_ylabel("Effect size", fontsize=13.0, labelpad=8)
    ax.set_xlabel("")
    ax.tick_params(axis="y", labelsize=10.5, width=1.15, length=4)
    ax.tick_params(axis="x", width=1.15, length=4, pad=6)

    for side in ["left", "bottom", "right", "top"]:
        ax.spines[side].set_color("#222222")
        ax.spines[side].set_linewidth(1.25)
    ax.grid(False)
    ax.set_facecolor("white")

    header = Rectangle(
        (0.0, 1.015),
        1.0,
        0.095,
        transform=ax.transAxes,
        facecolor=HEADER_FILL,
        edgecolor="none",
        clip_on=False,
        zorder=0,
    )
    ax.add_patch(header)
    ax.text(
        0.5,
        1.062,
        "ARG density",
        transform=ax.transAxes,
        ha="center",
        va="center",
        fontsize=12.8,
        fontweight="bold",
        color="#202020",
        clip_on=False,
    )
    ax.text(
        -0.23,
        1.105,
        "g",
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=20,
        fontweight="bold",
        color="black",
        clip_on=False,
    )

    fig.subplots_adjust(left=0.27, right=0.97, bottom=0.19, top=0.84)

    stem = "Fig1G_ARG_density_PGLS_effect"
    fig.savefig(output_dir / f"{stem}.png", dpi=600, facecolor="white", bbox_inches="tight", pad_inches=0.04)
    fig.savefig(output_dir / f"{stem}.pdf", facecolor="white", bbox_inches="tight", pad_inches=0.04)
    fig.savefig(output_dir / f"{stem}.svg", facecolor="white", bbox_inches="tight", pad_inches=0.04)
    plt.close(fig)


def main() -> None:
    args = parse_args()
    input_path = args.input.resolve()
    output_dir = args.output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    data = load_and_prepare(input_path)
    data.to_csv(output_dir / "Fig1G_ARG_density_PGLS_plot_data.csv", index=False, encoding="utf-8-sig")
    make_plot(data, output_dir)

    source_script = Path(__file__).resolve()
    script_target = output_dir / "plot_Fig1G_ARG_density_effect_final.py"
    if source_script != script_target.resolve():
        shutil.copy2(source_script, script_target)

    for row in data.itertuples(index=False):
        print(
            f"{row.model_label}\tEstimate={row.Estimate:.12g}\t"
            f"CI95=[{row.CI95_low:.12g}, {row.CI95_high:.12g}]\t"
            f"P={row.p_label.split(' = ')[1]}\t"
            f"Lambda={row.Lambda:.12g}\tN={int(row.N)}"
        )
    print(f"OUTPUT_DIR\t{output_dir}")


if __name__ == "__main__":
    main()
