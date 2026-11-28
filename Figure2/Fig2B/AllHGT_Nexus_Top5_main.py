from __future__ import annotations

import argparse
from pathlib import Path
import xml.etree.ElementTree as ET

import numpy as np
import pandas as pd
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import FormatStrFormatter, MaxNLocator
from scipy.interpolate import PchipInterpolator


SEED = 20260830
N_RANDOM = 1_000
N_CONTROL = 1_000
REMOVAL_FRACTIONS = (0.0, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50)
SCRIPT_DIR = Path(__file__).resolve().parent
DEFAULT_GEXF = SCRIPT_DIR / "ALL_HGT_directed_ARG_colored_labeled_modified.gexf"
DATA_NAMES = {
    "07A": "07A_global_efficiency_attack_data.csv",
    "07B": "07B_LWCC_attack_data.csv",
    "08A": "08A_degree_betweenness_nexus_data.csv",
    "08B": "08B_nexus_efficiency_loss_data.csv",
}
FIGURE_STEMS = {
    "07A": "07A_global_efficiency_attack",
    "07B": "07B_LWCC_attack",
    "08A": "08A_degree_betweenness_nexus",
    "08B": "08B_nexus_efficiency_loss",
}

NS = {"g": "http://www.gexf.net/1.2draft"}
INK = "#2F3038"
GRID = "#E8EBF1"
RANDOM = "#44464F"
RANDOM_BAND = "#8792A6"
BLUE = "#6684E5"
BLUE_LIGHT = "#A9B9E8"
CORAL = "#E27C67"
CORAL_DARK = "#9A493B"


def bool_value(value: str) -> bool:
    return str(value).strip().lower() == "true"


def taxonomy_fields(classification: str) -> dict[str, str]:
    mapping = {"d": "Domain", "p": "Phylum", "c": "Class", "o": "Order", "f": "Family", "g": "Genus", "s": "Species"}
    values = {name: "" for name in mapping.values()}
    for item in classification.split(";"):
        if "__" in item:
            prefix, text = item.split("__", 1)
            if prefix in mapping:
                values[mapping[prefix]] = text
    return values


def load_gexf(path: Path) -> tuple[pd.DataFrame, pd.DataFrame, tuple[list[int], list[int]], list[str]]:
    root = ET.parse(path).getroot()
    graph = root.find("g:graph", NS)
    node_titles: dict[str, str] = {}
    edge_titles: dict[str, str] = {}
    for block in graph.findall("g:attributes", NS):
        titles = {item.get("id"): item.get("title") for item in block.findall("g:attribute", NS)}
        if block.get("class") == "node":
            node_titles = titles
        elif block.get("class") == "edge":
            edge_titles = titles

    node_rows = []
    for element in graph.find("g:nodes", NS).findall("g:node", NS):
        values = {
            node_titles[item.get("for")]: item.get("value", "")
            for item in element.findall("g:attvalues/g:attvalue", NS)
        }
        classification = values["Classification"]
        taxonomy = taxonomy_fields(classification)
        node_rows.append({
            "MAG": element.get("id"),
            "Label": element.get("id"),
            "Display_label": values.get("Display_label", element.get("label", "")),
            "Classification": classification,
            **taxonomy,
            "Degree": int(values["Degree"]),
            "In_degree": int(values["In_degree"]),
            "Out_degree": int(values["Out_degree"]),
            "Strength": float(values["Strength"]),
            "Betweenness": float(values["Betweenness"]),
            "Degree_minmax": float(values["Degree_minmax"]),
            "BC_minmax": float(values["Betweenness_minmax"]),
            "Nexus_score": float(values["HGT_network_nexus_rankB_score"]),
            "Nexus_rank": int(values["HGT_network_nexus_rankB"]),
            "Nexus_top5": bool_value(values["HGT_network_nexus_rankB_top5pct"]),
            "Target_21_MAG": bool_value(values["Target_21_MAG"]),
            "ARG_HGT_incident": bool_value(values["ARG_HGT_incident"]),
        })
    nodes = pd.DataFrame(node_rows).sort_values("MAG", kind="mergesort").reset_index(drop=True)
    node_ids = nodes["MAG"].tolist()
    index = {name: idx for idx, name in enumerate(node_ids)}

    edge_rows = []
    out_bits = [0] * len(node_ids)
    weak_bits = [0] * len(node_ids)
    in_degree = np.zeros(len(node_ids), dtype=int)
    for element in graph.find("g:edges", NS).findall("g:edge", NS):
        source, target = element.get("source"), element.get("target")
        values = {
            edge_titles[item.get("for")]: item.get("value", "")
            for item in element.findall("g:attvalues/g:attvalue", NS)
        }
        weight = float(element.get("weight", "1"))
        edge_rows.append({
            "Source": source,
            "Target": target,
            "Weight": weight,
            "Mean_identity": float(values.get("Mean_identity", "nan")),
            "ARG_HGT_pair": bool_value(values.get("ARG_HGT_pair", "false")),
        })
        source_index, target_index = index[source], index[target]
        if out_bits[source_index] & (1 << target_index):
            raise RuntimeError(f"Unexpected parallel edge: {source} -> {target}")
        out_bits[source_index] |= 1 << target_index
        weak_bits[source_index] |= 1 << target_index
        weak_bits[target_index] |= 1 << source_index
        in_degree[target_index] += 1
    edges = pd.DataFrame(edge_rows)
    adjacency = (out_bits, weak_bits)

    # Check the graph against the GEXF node attributes.
    out_degree = np.asarray([bits.bit_count() for bits in out_bits], dtype=int)
    if len(nodes) != 147 or len(edges) != 583:
        raise RuntimeError(f"Expected 147 nodes/583 edges, found {len(nodes)}/{len(edges)}")
    if not np.array_equal(out_degree, nodes["Out_degree"].to_numpy()):
        raise RuntimeError("GEXF out-degree validation failed")
    if not np.array_equal(in_degree, nodes["In_degree"].to_numpy()):
        raise RuntimeError("GEXF in-degree validation failed")
    if not np.array_equal(in_degree + out_degree, nodes["Degree"].to_numpy()):
        raise RuntimeError("GEXF total-degree validation failed")
    if int(nodes["Nexus_top5"].sum()) != 8:
        raise RuntimeError("Expected eight recalculated Nexus rank top-5% MAGs")
    if sorted(nodes["Nexus_rank"].tolist()) != list(range(1, len(nodes) + 1)):
        raise RuntimeError("Nexus ranks are not a complete 1..147 sequence")
    return nodes, edges, adjacency, node_ids


def graph_metrics(adjacency: tuple[list[int], list[int]], keep_mask: int) -> tuple[float, int, int]:
    out_bits, weak_bits = adjacency
    n = keep_mask.bit_count()
    if n < 2:
        return 0.0, n, n
    reciprocal_sum = 0.0
    sources = keep_mask
    while sources:
        source_bit = sources & -sources
        sources ^= source_bit
        visited = source_bit
        frontier = source_bit
        distance = 0
        while frontier:
            distance += 1
            next_frontier = 0
            current = frontier
            while current:
                bit = current & -current
                current ^= bit
                next_frontier |= out_bits[bit.bit_length() - 1]
            next_frontier &= keep_mask & ~visited
            if next_frontier:
                reciprocal_sum += next_frontier.bit_count() / distance
                visited |= next_frontier
            frontier = next_frontier
    efficiency = reciprocal_sum / (n * (n - 1))

    unseen = keep_mask
    largest = 0
    components = 0
    while unseen:
        start = unseen & -unseen
        unseen ^= start
        component = start
        frontier = start
        while frontier:
            next_frontier = 0
            current = frontier
            while current:
                bit = current & -current
                current ^= bit
                next_frontier |= weak_bits[bit.bit_length() - 1]
            next_frontier &= unseen
            unseen ^= next_frontier
            component |= next_frontier
            frontier = next_frontier
        components += 1
        largest = max(largest, component.bit_count())
    return efficiency, largest, components


def removal_keep(n: int, removed: np.ndarray | list[int]) -> int:
    keep = (1 << n) - 1
    for index in removed:
        keep &= ~(1 << int(index))
    return keep


def attack_analysis(nodes: pd.DataFrame, adjacency: tuple[list[int], list[int]]) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, float]]:
    n = len(nodes)
    baseline_efficiency, baseline_lwcc, baseline_components = graph_metrics(adjacency, (1 << n) - 1)
    if baseline_efficiency <= 0 or baseline_lwcc <= 0:
        raise RuntimeError("Invalid baseline network metrics")
    id_order = nodes["MAG"].to_numpy()
    degree = nodes["Degree"].to_numpy()
    bc = nodes["Betweenness"].to_numpy()
    degree_order = np.lexsort((id_order, -bc, -degree))
    bc_order = np.lexsort((id_order, -degree, -bc))
    removal_counts = [int(round(fraction * n)) for fraction in REMOVAL_FRACTIONS]

    targeted: dict[str, dict[int, tuple[float, float]]] = {"Degree-targeted": {}, "Betweenness-targeted": {}}
    for strategy, ordering in (("Degree-targeted", degree_order), ("Betweenness-targeted", bc_order)):
        for removed_n in removal_counts:
            efficiency, lwcc, _ = graph_metrics(adjacency, removal_keep(n, ordering[:removed_n]))
            targeted[strategy][removed_n] = (efficiency / baseline_efficiency, lwcc / baseline_lwcc)

    random_efficiency = {count: [] for count in removal_counts[1:]}
    random_lwcc = {count: [] for count in removal_counts[1:]}
    rng = np.random.default_rng(SEED)
    for replicate in range(N_RANDOM):
        ordering = rng.permutation(n)
        for removed_n in removal_counts[1:]:
            efficiency, lwcc, _ = graph_metrics(adjacency, removal_keep(n, ordering[:removed_n]))
            random_efficiency[removed_n].append(efficiency / baseline_efficiency)
            random_lwcc[removed_n].append(lwcc / baseline_lwcc)
        if (replicate + 1) % 100 == 0:
            print(f"random attack replicates: {replicate + 1}/{N_RANDOM}", flush=True)

    ge_rows = []
    lwcc_rows = []
    for fraction, removed_n in zip(REMOVAL_FRACTIONS, removal_counts):
        actual_fraction = removed_n / n
        if removed_n == 0:
            random_ge = (1.0, 1.0, 1.0)
            random_lw = (1.0, 1.0, 1.0)
            random_replicates = 1
        else:
            ge_values = np.asarray(random_efficiency[removed_n], dtype=float)
            lw_values = np.asarray(random_lwcc[removed_n], dtype=float)
            random_ge = (float(np.mean(ge_values)), float(np.quantile(ge_values, 0.025)), float(np.quantile(ge_values, 0.975)))
            random_lw = (float(np.mean(lw_values)), float(np.quantile(lw_values, 0.025)), float(np.quantile(lw_values, 0.975)))
            random_replicates = N_RANDOM
        ge_rows.append({
            "Requested_fraction": fraction,
            "Fraction_removed": actual_fraction,
            "N_removed": removed_n,
            "Strategy": "Random",
            "N_replicates": random_replicates,
            "Global_efficiency_retained": random_ge[0],
            "GE_lower_95": random_ge[1],
            "GE_upper_95": random_ge[2],
        })
        lwcc_rows.append({
            "Requested_fraction": fraction,
            "Fraction_removed": actual_fraction,
            "N_removed": removed_n,
            "Strategy": "Random",
            "N_replicates": random_replicates,
            "LWCC_retained": random_lw[0],
            "LWCC_lower_95": random_lw[1],
            "LWCC_upper_95": random_lw[2],
        })
        for strategy in ("Degree-targeted", "Betweenness-targeted"):
            retained_efficiency, retained_lwcc = targeted[strategy][removed_n]
            ge_rows.append({
                "Requested_fraction": fraction,
                "Fraction_removed": actual_fraction,
                "N_removed": removed_n,
                "Strategy": strategy,
                "N_replicates": 1,
                "Global_efficiency_retained": retained_efficiency,
                "GE_lower_95": np.nan,
                "GE_upper_95": np.nan,
            })
            lwcc_rows.append({
                "Requested_fraction": fraction,
                "Fraction_removed": actual_fraction,
                "N_removed": removed_n,
                "Strategy": strategy,
                "N_replicates": 1,
                "LWCC_retained": retained_lwcc,
                "LWCC_lower_95": np.nan,
                "LWCC_upper_95": np.nan,
            })
    baseline = {
        "global_efficiency": baseline_efficiency,
        "lwcc_size": baseline_lwcc,
        "components": baseline_components,
    }
    return pd.DataFrame(ge_rows), pd.DataFrame(lwcc_rows), baseline


def bh_adjust(values: list[float]) -> np.ndarray:
    p = np.asarray(values, dtype=float)
    order = np.argsort(p, kind="mergesort")
    adjusted = np.empty(len(p), dtype=float)
    running = 1.0
    for reverse_index in range(len(p) - 1, -1, -1):
        rank = reverse_index + 1
        running = min(running, p[order[reverse_index]] * len(p) / rank)
        adjusted[order[reverse_index]] = min(1.0, running)
    return adjusted


def nexus_removal_analysis(nodes: pd.DataFrame, adjacency: tuple[list[int], list[int]], baseline: dict[str, float]) -> pd.DataFrame:
    n = len(nodes)
    knockout = {}
    for index, row in nodes.iterrows():
        efficiency, lwcc, components = graph_metrics(adjacency, removal_keep(n, [index]))
        knockout[row["MAG"]] = {
            "Efficiency_loss": (baseline["global_efficiency"] - efficiency) / baseline["global_efficiency"],
            "LWCC_loss": (baseline["lwcc_size"] - lwcc) / baseline["lwcc_size"],
            "Components_change": components - baseline["components"],
        }

    indexed = nodes.set_index("MAG")
    candidates = sorted(nodes.loc[nodes["Nexus_top5"], "MAG"].tolist())
    noncandidates = nodes.loc[~nodes["Nexus_top5"]].copy()
    rng = np.random.default_rng(SEED)
    rows = []
    for mag in candidates:
        degree = int(indexed.loc[mag, "Degree"])
        pool = noncandidates.loc[noncandidates["Degree"] == degree, "MAG"].tolist()
        rule = "exact degree"
        if not pool:
            pool = noncandidates.loc[(noncandidates["Degree"] - degree).abs() / max(1, degree) <= 0.10, "MAG"].tolist()
            rule = "degree within +/-10%"
        if not pool:
            pool = noncandidates.loc[(noncandidates["Degree"] - degree).abs() / max(1, degree) <= 0.20, "MAG"].tolist()
            rule = "degree within +/-20%"
        if not pool:
            nearest = float((noncandidates["Degree"] - degree).abs().min())
            pool = noncandidates.loc[(noncandidates["Degree"] - degree).abs() == nearest, "MAG"].tolist()
            rule = f"nearest available degree; absolute difference={int(nearest)}"
        draws = rng.choice(pool, size=N_CONTROL, replace=True)
        control_losses = np.asarray([knockout[str(name)]["Efficiency_loss"] for name in draws], dtype=float)
        observed = knockout[mag]
        p_value = (1 + int(np.sum(control_losses >= observed["Efficiency_loss"]))) / (1 + N_CONTROL)
        rows.append({
            "MAG": mag,
            "Genus": indexed.loc[mag, "Genus"],
            "Label": mag,
            "Nexus_rank": int(indexed.loc[mag, "Nexus_rank"]),
            "Nexus_score": float(indexed.loc[mag, "Nexus_score"]),
            "Degree": degree,
            "Betweenness": float(indexed.loc[mag, "Betweenness"]),
            **observed,
            "Matched_null_mean_efficiency_loss": float(np.mean(control_losses)),
            "Impact_P": p_value,
            "Control_rule": rule,
            "Control_pool_n": len(pool),
            "Control_draws": N_CONTROL,
            "Random_seed": SEED,
        })
    result = pd.DataFrame(rows)
    result["Impact_FDR"] = bh_adjust(result["Impact_P"].tolist())
    result["Significant_impact"] = result["Impact_FDR"] < 0.05
    return result.sort_values(
        ["Impact_FDR", "Efficiency_loss", "MAG"],
        ascending=[True, False, True],
        kind="mergesort",
    ).reset_index(drop=True)


def write_data(outputs: dict[str, pd.DataFrame], output_dir: Path) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    for key, frame in outputs.items():
        frame.to_csv(output_dir / DATA_NAMES[key], index=False, encoding="utf-8-sig", lineterminator="\n")


# Plotting

def set_plot_style() -> None:
    """Set the shared plot style."""
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "DejaVu Sans"],
        "font.size": 9,
        "axes.labelsize": 10,
        "axes.labelcolor": INK,
        "axes.edgecolor": INK,
        "axes.linewidth": 0.8,
        "xtick.color": INK,
        "ytick.color": INK,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "legend.fontsize": 8.2,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "savefig.facecolor": "white",
    })


def style_axes(ax: plt.Axes, *, grid_axis: str = "both") -> None:
    """Use subtle grids and only the two necessary axis spines."""
    ax.set_axisbelow(True)
    ax.grid(True, axis=grid_axis, color=GRID, linewidth=0.65, alpha=0.75)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(0.85)
    ax.spines["bottom"].set_linewidth(0.85)
    ax.tick_params(direction="out", length=3.5, width=0.75, pad=4)


def save_figure(fig: plt.Figure, pdf_path: Path) -> None:
    """Write matching vector PDF and 600-dpi PNG files."""
    pdf_path.parent.mkdir(parents=True, exist_ok=True)
    common = {"bbox_inches": "tight", "facecolor": "white", "pad_inches": 0.04}
    fig.savefig(
        pdf_path,
        format="pdf",
        metadata={
            "Title": pdf_path.stem,
            "Subject": "Publication-style visualization of the existing analysis data",
            "Creator": "AllHGT_Nexus_Top5_main.py",
        },
        **common,
    )
    fig.savefig(
        pdf_path.with_suffix(".png"),
        format="png",
        dpi=600,
        metadata={"Software": "AllHGT_Nexus_Top5_main.py"},
        **common,
    )
    plt.close(fig)


def smooth_series(x: np.ndarray, y: np.ndarray, dense_x: np.ndarray) -> np.ndarray:
    """Shape-preserving interpolation through the unchanged observed points."""
    order = np.argsort(x, kind="mergesort")
    x_sorted = np.asarray(x, dtype=float)[order]
    y_sorted = np.asarray(y, dtype=float)[order]
    unique_x, unique_indices = np.unique(x_sorted, return_index=True)
    unique_y = y_sorted[unique_indices]
    if len(unique_x) < 3:
        return np.interp(dense_x, unique_x, unique_y)
    return PchipInterpolator(unique_x, unique_y)(dense_x)


def draw_attack(data: pd.DataFrame, value: str, lower: str, upper: str, ylabel: str, path: Path) -> None:
    """Plot smooth robustness curves while retaining every original data point."""
    set_plot_style()
    fig, ax = plt.subplots(figsize=(7.2, 5.0))
    fig.subplots_adjust(left=0.14, right=0.98, bottom=0.14, top=0.97)
    style_axes(ax)

    random = data.loc[data["Strategy"] == "Random"].sort_values("Fraction_removed")
    random_x = random["Fraction_removed"].to_numpy(dtype=float)
    dense_x = np.linspace(float(random_x.min()), float(random_x.max()), 500)
    band_low = smooth_series(random_x, random[lower].to_numpy(dtype=float), dense_x)
    band_high = smooth_series(random_x, random[upper].to_numpy(dtype=float), dense_x)
    band_low, band_high = np.minimum(band_low, band_high), np.maximum(band_low, band_high)
    ax.fill_between(
        dense_x,
        np.clip(band_low, 0.0, 1.04),
        np.clip(band_high, 0.0, 1.04),
        color=RANDOM_BAND,
        alpha=0.16,
        linewidth=0,
        zorder=1,
        label="Random 95% interval",
    )

    styles = {
        "Random": (RANDOM, (0, (1.6, 1.6))),
        "Degree-targeted": (BLUE, "-"),
        "Betweenness-targeted": (CORAL, "-"),
    }
    for strategy in ("Random", "Degree-targeted", "Betweenness-targeted"):
        subset = data.loc[data["Strategy"] == strategy].sort_values("Fraction_removed")
        x = subset["Fraction_removed"].to_numpy(dtype=float)
        y = subset[value].to_numpy(dtype=float)
        dense = np.linspace(float(x.min()), float(x.max()), 500)
        smooth_y = np.clip(smooth_series(x, y, dense), 0.0, 1.04)
        color, linestyle = styles[strategy]
        ax.plot(
            dense,
            smooth_y,
            color=color,
            linestyle=linestyle,
            linewidth=1.75,
            solid_capstyle="round",
            zorder=3,
            label=strategy,
        )
        ax.scatter(
            x,
            y,
            s=15,
            facecolor="white",
            edgecolor=color,
            linewidth=0.85,
            zorder=4,
        )

    ax.set_xlim(-0.01, 0.51)
    ax.set_ylim(0.0, 1.035)
    ax.set_xticks(np.arange(0.0, 0.51, 0.1))
    ax.set_yticks(np.arange(0.0, 1.01, 0.2))
    ax.xaxis.set_major_formatter(FormatStrFormatter("%.1f"))
    ax.yaxis.set_major_formatter(FormatStrFormatter("%.1f"))
    ax.set_xlabel("Fraction of MAGs removed", labelpad=7)
    ax.set_ylabel(ylabel, labelpad=8)

    handles = [
        Line2D([0], [0], color=RANDOM, linewidth=1.75, linestyle=(0, (1.6, 1.6)), label="Random"),
        Line2D([0], [0], color=BLUE, linewidth=1.75, label="Degree-targeted"),
        Line2D([0], [0], color=CORAL, linewidth=1.75, label="Betweenness-targeted"),
    ]
    legend = ax.legend(
        handles=handles,
        loc="upper right",
        frameon=True,
        facecolor="white",
        edgecolor="#D7DBE3",
        framealpha=0.94,
        handlelength=2.6,
        borderpad=0.6,
        labelspacing=0.55,
    )
    legend.get_frame().set_linewidth(0.65)
    save_figure(fig, path)


def _as_bool(series: pd.Series) -> pd.Series:
    if pd.api.types.is_bool_dtype(series):
        return series.fillna(False)
    return series.astype(str).str.strip().str.lower().eq("true")


def draw_scatter(nodes: pd.DataFrame, path: Path) -> None:
    """Plot degree and betweenness for all MAGs and highlight the top 5%."""
    set_plot_style()
    fig, ax = plt.subplots(figsize=(7.2, 5.2))
    fig.subplots_adjust(left=0.14, right=0.98, bottom=0.14, top=0.97)
    style_axes(ax)

    top_mask = _as_bool(nodes["Nexus_top5"])
    background = nodes.loc[~top_mask]
    top = nodes.loc[top_mask].sort_values("Nexus_rank")
    ax.scatter(
        background["Degree"],
        background["Betweenness"],
        s=27,
        color=BLUE_LIGHT,
        alpha=0.72,
        edgecolor="white",
        linewidth=0.45,
        zorder=2,
    )
    ax.scatter(
        top["Degree"],
        top["Betweenness"],
        s=62,
        color=CORAL,
        alpha=0.98,
        edgecolor="white",
        linewidth=0.8,
        zorder=4,
    )

    offsets = {
        1: (7, 8),
        2: (7, -16),
        3: (7, 9),
        4: (7, 8),
        5: (7, 8),
        6: (7, -17),
        7: (-58, 9),
        8: (-63, 8),
    }
    for row in top.itertuples(index=False):
        dx, dy = offsets.get(row.Nexus_rank, (7, 7))
        ax.annotate(
            f"R{row.Nexus_rank}",
            xy=(float(row.Degree), float(row.Betweenness)),
            xytext=(dx, dy),
            textcoords="offset points",
            ha="left",
            va="center",
            fontsize=7.5,
            color=CORAL_DARK,
            zorder=5,
        )

    xmax = max(float(nodes["Degree"].max()) * 1.13, 10.0)
    ymax = max(float(nodes["Betweenness"].max()) * 1.12, 0.01)
    ax.set_xlim(-1.0, xmax)
    ax.set_ylim(-0.002, ymax)
    ax.xaxis.set_major_locator(MaxNLocator(nbins=8, integer=True))
    ax.yaxis.set_major_locator(MaxNLocator(nbins=7))
    ax.yaxis.set_major_formatter(FormatStrFormatter("%.02f"))
    ax.set_xlabel("Total degree", labelpad=7)
    ax.set_ylabel("Normalized directed betweenness", labelpad=8)
    legend = ax.legend(
        handles=[Line2D(
            [0], [0], marker="o", linestyle="none", markerfacecolor=CORAL,
            markeredgecolor="white", markeredgewidth=0.7, markersize=7.5,
            label=f"Nexus rank top 5% (n={len(top)})",
        )],
        loc="upper left",
        frameon=True,
        facecolor="white",
        edgecolor="#D7DBE3",
        framealpha=0.94,
        borderpad=0.55,
        handletextpad=0.5,
    )
    legend.get_frame().set_linewidth(0.65)
    save_figure(fig, path)


def draw_nexus_loss(data: pd.DataFrame, path: Path) -> None:
    """Plot global efficiency loss after removing each candidate."""
    set_plot_style()
    ordered = data.sort_values("Efficiency_loss", kind="mergesort").reset_index(drop=True)
    significant = _as_bool(ordered["Significant_impact"])
    colors_by_bar = np.where(significant.to_numpy(), CORAL, BLUE)

    fig, ax = plt.subplots(figsize=(7.2, 5.0))
    fig.subplots_adjust(left=0.14, right=0.98, bottom=0.27, top=0.96)
    style_axes(ax, grid_axis="y")
    x = np.arange(len(ordered))
    bars = ax.bar(
        x,
        ordered["Efficiency_loss"].to_numpy(dtype=float),
        width=0.70,
        color=colors_by_bar,
        edgecolor="white",
        linewidth=0.6,
        zorder=3,
    )

    ymax = max(float(ordered["Efficiency_loss"].max()) * 1.18, 0.01)
    ax.set_ylim(0.0, ymax)
    ax.yaxis.set_major_locator(MaxNLocator(nbins=6))
    ax.yaxis.set_major_formatter(FormatStrFormatter("%.03f"))
    ax.set_xticks(x)
    ax.set_xticklabels([f"R{rank}" for rank in ordered["Nexus_rank"]], rotation=36, ha="right", rotation_mode="anchor")
    ax.set_xlabel("Nexus rank top 5% MAG", labelpad=10)
    ax.set_ylabel("Global efficiency loss", labelpad=8)

    for bar, value in zip(bars, ordered["Efficiency_loss"].to_numpy(dtype=float)):
        ax.text(
            bar.get_x() + bar.get_width() / 2,
            value + ymax * 0.012,
            f"{value:.3f}",
            ha="center",
            va="bottom",
            fontsize=7.2,
            color=INK,
        )

    legend = ax.legend(
        handles=[
            Patch(facecolor=CORAL, edgecolor="none", label="FDR < 0.05"),
            Patch(facecolor=BLUE, edgecolor="none", label="FDR >= 0.05"),
        ],
        loc="upper left",
        frameon=True,
        facecolor="white",
        edgecolor="#D7DBE3",
        framealpha=0.94,
        borderpad=0.55,
        labelspacing=0.45,
    )
    legend.get_frame().set_linewidth(0.65)
    save_figure(fig, path)


def main() -> None:
    parser = argparse.ArgumentParser(description="Reproduce the HGT nexus validation in Fig. S9.")
    parser.add_argument("--gexf", type=Path, default=DEFAULT_GEXF,
                        help="Annotated GEXF network (default: next to this script).")
    parser.add_argument("--output-dir", type=Path, default=SCRIPT_DIR,
                        help="Directory for the CSV tables and plots (default: next to this script).")
    parser.add_argument("--data-only", action="store_true", help="Write the CSV tables only.")
    parser.add_argument("--figures-only", action="store_true", help="Plot from the existing CSV tables.")
    args = parser.parse_args()
    if args.data_only and args.figures_only:
        parser.error("--data-only and --figures-only cannot be used together")

    if args.figures_only:
        outputs = {
            key: pd.read_csv(args.output_dir / f"{stem}_data.csv")
            for key, stem in FIGURE_STEMS.items()
        }
        ge, lwcc, ranked, removal = (outputs[key] for key in ("07A", "07B", "08A", "08B"))
        print(f"rendering existing analysis tables from {args.output_dir}", flush=True)
    else:
        nodes, edges, adjacency, node_ids = load_gexf(args.gexf)
        ge, lwcc, baseline = attack_analysis(nodes, adjacency)
        removal = nexus_removal_analysis(nodes, adjacency, baseline)
        ranked = nodes.sort_values("Nexus_rank", kind="mergesort").reset_index(drop=True)
        outputs = {"07A": ge, "07B": lwcc, "08A": ranked, "08B": removal}
        write_data(outputs, args.output_dir)
        print(
            f"network nodes={len(nodes)} edges={len(edges)} baseline_GE={baseline['global_efficiency']:.12g} "
            f"baseline_LWCC={baseline['lwcc_size']} components={baseline['components']} top5={int(nodes.Nexus_top5.sum())}",
            flush=True,
        )
    if not args.data_only:
        draw_attack(ge, "Global_efficiency_retained", "GE_lower_95", "GE_upper_95", "Fraction of global efficiency retained", args.output_dir / f"{FIGURE_STEMS['07A']}.pdf")
        draw_attack(lwcc, "LWCC_retained", "LWCC_lower_95", "LWCC_upper_95", "LWCC size retained", args.output_dir / f"{FIGURE_STEMS['07B']}.pdf")
        draw_scatter(ranked, args.output_dir / f"{FIGURE_STEMS['08A']}.pdf")
        draw_nexus_loss(removal, args.output_dir / f"{FIGURE_STEMS['08B']}.pdf")


if __name__ == "__main__":
    main()
