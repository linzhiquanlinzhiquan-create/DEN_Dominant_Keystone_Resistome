from __future__ import annotations

import argparse
from pathlib import Path
import xml.etree.ElementTree as ET

import numpy as np
import pandas as pd
SEED = 20260830
N_RANDOM = 1_000
N_CONTROL = 1_000
REMOVAL_FRACTIONS = (0.0, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50)
SCRIPT_DIR = Path(__file__).resolve().parent
DEFAULT_GEXF = SCRIPT_DIR / "ALL_HGT_directed_ARG_colored_labeled_modified.gexf"
NS = (0.0, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50)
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
def bool_value(value: str) -> bool:
    return str(value).strip().lower() == "true"


def load_gexf(path: Path) -> tuple[pd.DataFrame, tuple[list[int], list[int]]]:
    root = ET.parse(path).getroot()
    graph = root.find("g:graph", NS)
    node_titles: dict[str, str] = {}
    for block in graph.findall("g:attributes", NS):
        titles = {item.get("id"): item.get("title") for item in block.findall("g:attribute", NS)}
        if block.get("class") == "node":
            node_titles = titles
    node_rows = []
    for element in graph.find("g:nodes", NS).findall("g:node", NS):
        values = {
            node_titles[item.get("for")]: item.get("value", "")
            for item in element.findall("g:attvalues/g:attvalue", NS)
        }

        node_rows.append({
            "Key": element.get("id"),
            "Betweenness": float(values["Betweenness"]),
            "Nexus_top5": bool_value(values["HGT_network_nexus_rankB_top5pct"]),
        })
    nodes = pd.DataFrame(node_rows).sort_values("Key", kind="mergesort").reset_index(drop=True)
    if nodes.Key.isna().any() or not nodes.Key.is_unique:
        raise ValueError("Missing or duplicate node keys")
    node_ids = nodes.Key.tolist()
    index = {name: idx for idx, name in enumerate(node_ids)}
    edge_count = 0
    out_bits = [0] * len(node_ids)
    weak_bits = [0] * len(node_ids)
    in_degree = np.zeros(len(node_ids), dtype=int)
    for element in graph.find("g:edges", NS).findall("g:edge", NS):
        source, target = element.get("source"), element.get("target")
        if source not in index or target not in index:
            raise ValueError("Unknown edge endpoint")
        edge_count += 1
        source_index, target_index = index[source], index[target]
        if out_bits[source_index] & (1 << target_index):
            raise RuntimeError("Unexpected parallel edge")
        out_bits[source_index] |= 1 << target_index
        weak_bits[source_index] |= 1 << target_index
        weak_bits[target_index] |= 1 << source_index
        in_degree[target_index] += 1

    if len(nodes) != 142 or edge_count != 583 or not all(weak_bits):
        raise ValueError("Expected 142 non-isolated nodes and 583 directed edges")
    if nodes.Nexus_top5.sum() != 8 or not np.isfinite(nodes.Betweenness).all():
        raise ValueError("Expected eight candidates and finite betweenness")
    nodes["Degree"] = in_degree + np.array([bits.bit_count() for bits in out_bits])
    nodes["Key"] = [str(i).zfill(3) for i in range(len(nodes))]
    return nodes, (out_bits, weak_bits)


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
    id_order = nodes["Key"].to_numpy()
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
        knockout[row["Key"]] = {
            "Efficiency_loss": (baseline["global_efficiency"] - efficiency) / baseline["global_efficiency"],
            "LWCC_loss": (baseline["lwcc_size"] - lwcc) / baseline["lwcc_size"],
            "Components_change": components - baseline["components"],
        }

    indexed = nodes.set_index("Key")
    candidates = sorted(nodes.loc[nodes["Nexus_top5"], "Key"].tolist())
    noncandidates = nodes.loc[~nodes["Nexus_top5"]].copy()
    rng = np.random.default_rng(SEED)
    rows = []
    for key in candidates:
        degree = int(indexed.loc[key, "Degree"])
        pool = noncandidates.loc[noncandidates["Degree"] == degree, "Key"].tolist()
        rule = "exact degree"
        if not pool:
            pool = noncandidates.loc[(noncandidates["Degree"] - degree).abs() / max(1, degree) <= 0.10, "Key"].tolist()
            rule = "degree within +/-10%"
        if not pool:
            pool = noncandidates.loc[(noncandidates["Degree"] - degree).abs() / max(1, degree) <= 0.20, "Key"].tolist()
            rule = "degree within +/-20%"
        if not pool:
            nearest = float((noncandidates["Degree"] - degree).abs().min())
            pool = noncandidates.loc[(noncandidates["Degree"] - degree).abs() == nearest, "Key"].tolist()
            rule = f"nearest available degree; absolute difference={int(nearest)}"
        draws = rng.choice(pool, size=N_CONTROL, replace=True)
        control_losses = np.asarray([knockout[str(name)]["Efficiency_loss"] for name in draws], dtype=float)
        observed = knockout[key]
        p_value = (1 + int(np.sum(control_losses >= observed["Efficiency_loss"]))) / (1 + N_CONTROL)
        rows.append({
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

    return result.sort_values(["Impact_FDR", "Efficiency_loss"], ascending=[True, False]).reset_index(drop=True)


def main():
    parser = argparse.ArgumentParser(description="Anonymous removal tests on a directed GEXF graph.")
    parser.add_argument("--gexf", type=Path, default=DEFAULT_GEXF)
    parser.add_argument("--output-dir", type=Path, default=SCRIPT_DIR / "removal_results")
    args = parser.parse_args()
    nodes, adjacency = load_gexf(args.gexf)
    ge, lwcc, baseline = attack_analysis(nodes, adjacency)
    losses = nexus_removal_analysis(nodes, adjacency, baseline)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    for name, frame in [("global_efficiency", ge), ("LWCC", lwcc), ("single_removal", losses)]:
        frame.to_csv(args.output_dir / (name + ".csv"), index=False, mode="x")


if __name__ == "__main__":
    main()
