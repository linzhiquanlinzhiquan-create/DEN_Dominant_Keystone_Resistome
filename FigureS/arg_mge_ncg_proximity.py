#!/usr/bin/env python3
"""ARG-centred full-contig proximity analysis for Fig. S4A."""

from __future__ import annotations

import argparse
import csv
import re
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

import numpy as np


WINDOW = 10
NPERM = 10_000
SEED = 20260919

SAMPLES = ["HZ_1", "HZ_2", "HZ_3", "YT_1", "unmapped"]
SAMPLE_CODE = {sample: index for index, sample in enumerate(SAMPLES)}

PRIMARY = [
    "MGE",
    "Ammonia oxidation",
    "Nar/Nxr-related nitrate/nitrite redox",
    "Nitrate reduction (other markers)",
    "Nitrite reduction",
    "Nitric oxide reduction",
    "Nitrous oxide reduction",
    "DNRA",
    "N2 fixation",
    "Anammox-specific",
]
BROAD = ["Denitrification-associated NCG", "Other N-cycle NCG"]
ALL_TARGETS = PRIMARY + BROAD

TARGET_NOTES = {
    "MGE": "Primary company MGE annotation (identity >=60%, coverage >=70%)",
    "Ammonia oxidation": "K28504;K10945;K10946;K10535",
    "Nar/Nxr-related nitrate/nitrite redox": "K00370;K00371; homologous NarGH/NxrAB functions unresolved by KO alone",
    "Nitrate reduction (other markers)": "K00374;K02567;K02568",
    "Nitrite reduction": "K00368;K15864",
    "Nitric oxide reduction": "K04561;K02305",
    "Nitrous oxide reduction": "K00376",
    "DNRA": "K00362;K00363;K03385;K15876",
    "N2 fixation": "K02588;K02586;K02591;K00531;K22896;K22897;K22898;K22899",
    "Anammox-specific": "K20932;K20933;K20934;K20935",
    "Denitrification-associated NCG": "Union of Nar/Nxr-related, nitrate reduction (other), nitrite reduction, nitric oxide reduction, and nitrous oxide reduction",
    "Other N-cycle NCG": "Union of ammonia oxidation, DNRA, N2 fixation, and Anammox-specific",
}

KO_TO_PROCESS_BIT = {}
PROCESS_KOS = [
    {"K28504", "K10945", "K10946", "K10535"},
    {"K00370", "K00371"},
    {"K00374", "K02567", "K02568"},
    {"K00368", "K15864"},
    {"K04561", "K02305"},
    {"K00376"},
    {"K00362", "K00363", "K03385", "K15876"},
    {"K02588", "K02586", "K02591", "K00531", "K22896", "K22897", "K22898", "K22899"},
    {"K20932", "K20933", "K20934", "K20935"},
]
for process_index, kos in enumerate(PROCESS_KOS):
    for ko in kos:
        KO_TO_PROCESS_BIT[ko] = KO_TO_PROCESS_BIT.get(ko, 0) | (1 << process_index)


@dataclass(slots=True)
class ContigData:
    weight_hist: np.ndarray
    target_counts: np.ndarray


def mapped(value: str) -> bool:
    value = value.strip()
    return bool(value) and value.lower() != "unmapped"


def parse_geneid(geneid: str) -> tuple[str, int]:
    sample, number = geneid.rsplit("_gene_", 1)
    if sample not in SAMPLE_CODE:
        raise ValueError(f"Unexpected sample prefix in geneid: {geneid}")
    return sample, int(number)


def parse_contig_number(sample: str, contig: str) -> int:
    expected = sample + "_k127_"
    if not contig.startswith(expected):
        raise ValueError(f"Unexpected contig ID for {sample}: {contig}")
    number = int(contig[len(expected):])
    if number < 0 or number > np.iinfo(np.uint32).max:
        raise ValueError(f"Contig numeric suffix out of uint32 range: {contig}")
    return number


def contig_key(sample: str, contig: str) -> int:
    return (SAMPLE_CODE[sample] << 32) | parse_contig_number(sample, contig)


def ensure_bytearray(store: dict[str, bytearray], sample: str, index: int) -> bytearray:
    array = store.setdefault(sample, bytearray())
    if index >= len(array):
        array.extend(b"\x00" * (index + 1 - len(array)))
    return array


def result_rows(path: Path):
    # The source CSV has separate start/end fields under one header entry.
    with path.open("r", encoding="utf-8-sig", newline="", errors="replace") as handle:
        reader = csv.reader(handle)
        next(reader)
        yield from reader


def audit_duplicate_geneids(path: Path):
    seen: dict[str, bytearray] = {}
    duplicate_ids: set[str] = set()
    for row in result_rows(path):
        geneid = row[0].strip()
        sample, number = parse_geneid(geneid)
        int(row[2])
        int(row[3])
        sample_seen = ensure_bytearray(seen, sample, number)
        if sample_seen[number]:
            duplicate_ids.add(geneid)
        sample_seen[number] = 1

    details = {geneid: {"coords": set(), "aro": set(), "mge": set()} for geneid in duplicate_ids}
    if details:
        for row in result_rows(path):
            geneid = row[0].strip()
            if geneid in details:
                detail = details[geneid]
                detail["coords"].add((row[1].strip(), int(row[2]), int(row[3])))
                detail["aro"].add(row[4].strip())
                detail["mge"].add(row[5].strip())
        for geneid, detail in details.items():
            if len(detail["coords"]) != 1:
                raise ValueError(f"Conflicting coordinates for duplicate gene ID: {geneid}")
    return seen, details


def load_ko_masks(path: Path, seen):
    masks = {sample: np.zeros(len(seen.get(sample, ())), dtype=np.uint16) for sample in SAMPLES}
    unique_ids = set()
    with path.open("r", encoding="utf-8-sig", newline="", errors="replace") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames != ["QUERY_ID", "KOs"]:
            raise ValueError(f"Unexpected KO header: {reader.fieldnames}")
        for row in reader:
            geneid = row["QUERY_ID"].strip()
            sample, number = parse_geneid(geneid)
            if number >= len(masks[sample]) or not seen[sample][number] or geneid in unique_ids:
                raise ValueError(f"Expected one exact ORF match for KO gene ID: {geneid}")
            unique_ids.add(geneid)
            process_mask = 0
            for ko in re.findall(r"K\d{5}", row["KOs"]):
                process_mask |= KO_TO_PROCESS_BIT.get(ko, 0)
            masks[sample][number] |= process_mask
    return masks


def duplicate_collapsed_flags(geneid, row, duplicate_details):
    if geneid not in duplicate_details:
        return mapped(row[4]), mapped(row[5])
    detail = duplicate_details[geneid]
    return any(mapped(value) for value in detail["aro"]), any(mapped(value) for value in detail["mge"])


def target_mask(mge_flag: bool, process_mask: int) -> int:
    result = 1 if mge_flag else 0
    for process_index in range(9):
        if process_mask & (1 << process_index):
            result |= 1 << (process_index + 1)
    denit_process_mask = sum(1 << i for i in range(1, 6))
    other_process_mask = (1 << 0) | (1 << 6) | (1 << 7) | (1 << 8)
    if process_mask & denit_process_mask:
        result |= 1 << 10
    if process_mask & other_process_mask:
        result |= 1 << 11
    return result


def build_universe(path: Path, seen, duplicate_details, ko_masks):
    target_totals = np.zeros(len(ALL_TARGETS), dtype=np.int64)
    arg_contig_keys: set[int] = set()
    seen_again = {sample: bytearray(len(seen.get(sample, ()))) for sample in SAMPLES}
    coordinate_max = np.iinfo(np.uint32).max
    for row in result_rows(path):
        geneid = row[0].strip()
        sample, number = parse_geneid(geneid)
        start, end = int(row[2]), int(row[3])
        ckey = contig_key(sample, row[1].strip())
        if seen_again[sample][number]:
            continue
        seen_again[sample][number] = 1
        if min(start, end) < 0 or max(start, end) > coordinate_max:
            raise ValueError(f"Coordinate outside uint32 range: {geneid} {start} {end}")
        arg_flag, mge_flag = duplicate_collapsed_flags(geneid, row, duplicate_details)
        membership = target_mask(mge_flag, int(ko_masks[sample][number]))
        for category_index in range(len(ALL_TARGETS)):
            if membership & (1 << category_index):
                target_totals[category_index] += 1
        if arg_flag:
            arg_contig_keys.add(ckey)

    # Preserve source order when collecting contigs for the seeded null sampler.
    arg_records: dict[int, list[tuple[int, int, str, bool, int]]] = defaultdict(list)
    seen_again = {sample: bytearray(len(seen.get(sample, ()))) for sample in SAMPLES}
    for row in result_rows(path):
        geneid = row[0].strip()
        sample, number = parse_geneid(geneid)
        if seen_again[sample][number]:
            continue
        seen_again[sample][number] = 1
        ckey = contig_key(sample, row[1].strip())
        if ckey not in arg_contig_keys:
            continue
        start, end = int(row[2]), int(row[3])
        arg_flag, mge_flag = duplicate_collapsed_flags(geneid, row, duplicate_details)
        membership = target_mask(mge_flag, int(ko_masks[sample][number]))
        arg_records[ckey].append((start, end, geneid, arg_flag, membership))
    return arg_records, target_totals


def make_weight_vector(n: int, arg_positions: np.ndarray) -> np.ndarray:
    difference = np.zeros(n + 1, dtype=np.int32)
    for position in arg_positions:
        left_start = max(0, int(position) - WINDOW)
        left_end = int(position)
        if left_start < left_end:
            difference[left_start] += 1
            difference[left_end] -= 1
        right_start = int(position) + 1
        right_end = min(n, int(position) + WINDOW + 1)
        if right_start < right_end:
            difference[right_start] += 1
            difference[right_end] -= 1
    return np.cumsum(difference[:-1], dtype=np.int32)


def build_contig_weights(arg_records):
    contigs: list[ContigData] = []
    target_on_arg = np.zeros(len(ALL_TARGETS), dtype=np.int64)
    target_contigs = np.zeros(len(ALL_TARGETS), dtype=np.int64)
    observed = np.zeros(len(ALL_TARGETS), dtype=np.int64)
    for records in arg_records.values():
        records.sort(key=lambda row: (row[0], row[1], row[2]))
        n = len(records)
        arg_positions = np.fromiter((i for i, row in enumerate(records) if row[3]), dtype=np.int32)
        weights = make_weight_vector(n, arg_positions)
        weight_hist = np.bincount(weights).astype(np.int64, copy=False)
        category_counts = np.zeros(len(ALL_TARGETS), dtype=np.int32)
        membership_masks = np.fromiter((row[4] for row in records), dtype=np.uint16, count=n)
        for category_index in range(len(ALL_TARGETS)):
            target_boolean = (membership_masks & (1 << category_index)) != 0
            m = int(np.count_nonzero(target_boolean))
            category_counts[category_index] = m
            if m:
                target_on_arg[category_index] += m
                target_contigs[category_index] += 1
                observed[category_index] += int(weights[target_boolean].sum())
        contigs.append(ContigData(weight_hist=weight_hist, target_counts=category_counts))
    return contigs, observed, target_on_arg, target_contigs


# Draw target positions without replacement from each contig's weight histogram.
def sample_weight_sums(hist: np.ndarray, m: int, nperm: int, rng) -> np.ndarray:
    if m == 0:
        return np.zeros(nperm, dtype=np.int64)
    total = int(hist.sum())
    if m > total:
        raise ValueError(f"Target count {m} exceeds ORF count {total}")
    nonzero_values = np.flatnonzero(hist)
    if len(nonzero_values) == 1:
        return np.full(nperm, m * int(nonzero_values[0]), dtype=np.int64)
    remaining_draws = np.full(nperm, m, dtype=np.int64)
    remaining_total = total
    result = np.zeros(nperm, dtype=np.int64)
    for offset, value in enumerate(nonzero_values):
        count = int(hist[value])
        if offset == len(nonzero_values) - 1:
            result += remaining_draws * int(value)
            break
        draw = rng.hypergeometric(count, remaining_total - count, remaining_draws)
        result += draw.astype(np.int64, copy=False) * int(value)
        remaining_draws -= draw
        remaining_total -= count
    return result


def permute_category(contigs, category_index: int, nperm: int, seed: int) -> np.ndarray:
    rng = np.random.default_rng(np.random.SeedSequence([seed, category_index]))
    result = np.zeros(nperm, dtype=np.int64)
    for contig in contigs:
        m = int(contig.target_counts[category_index])
        if m:
            result += sample_weight_sums(contig.weight_hist, m, nperm, rng)
    return result


def null_statistics(values: np.ndarray):
    q025, median, q975 = np.quantile(values, [0.025, 0.5, 0.975])
    return {
        "Null_mean": float(np.mean(values)),
        "Null_SD": float(np.std(values, ddof=1)),
        "Null_median": float(median),
        "Null_q025": float(q025),
        "Null_q975": float(q975),
    }


def empirical_p(values: np.ndarray, observed: float) -> float:
    return (1.0 + float(np.count_nonzero(values >= observed))) / (len(values) + 1.0)


def bh_adjust(pairs):
    if not pairs:
        return {}
    ordered = sorted(pairs, key=lambda item: item[1])
    m = len(ordered)
    adjusted = [0.0] * m
    running = 1.0
    for reverse_index in range(m - 1, -1, -1):
        target, pvalue = ordered[reverse_index]
        rank = reverse_index + 1
        running = min(running, pvalue * m / rank)
        adjusted[reverse_index] = min(1.0, running)
    return {ordered[i][0]: adjusted[i] for i in range(m)}


def write_tsv(path: Path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def summarize_results(contigs, target_totals, observed, target_on_arg, target_contigs):
    primary_rows = []
    broad_rows = []
    pvalues = []
    for index, target in enumerate(ALL_TARGETS):
        is_primary = index < len(PRIMARY)
        observed_pairs = int(observed[index])
        total = int(target_totals[index])
        row = {
            "Target": target,
            "Target_note": TARGET_NOTES[target],
            "Total_target_ORFs": total,
            "Target_ORFs_on_ARG_contigs": int(target_on_arg[index]),
            "Target_contigs_with_ARG": int(target_contigs[index]),
            "Observed_pairs_le10": observed_pairs,
        }
        if is_primary and total == 0:
            row.update({key: "NA" for key in (
                "Null_mean", "Null_SD", "Null_median", "Null_q025", "Null_q975",
                "Fold_enrichment", "Empirical_P",
            )})
            testable = False
        else:
            null = permute_category(contigs, index, NPERM, SEED)
            stats = null_statistics(null)
            pvalue = empirical_p(null, observed_pairs)
            mean = stats["Null_mean"]
            row.update({key: f"{value:.6f}" for key, value in stats.items()})
            row["Fold_enrichment"] = f"{observed_pairs / mean:.6f}" if mean != 0 else "NA"
            row["Empirical_P"] = f"{pvalue:.8f}"
            testable = True
            if is_primary:
                pvalues.append((target, pvalue))
        if is_primary:
            row["BH_FDR"] = "NA"
            primary_rows.append(row)
        else:
            broad_rows.append(row)
        row["Testable"] = str(testable).upper()

    # Apply BH to testable primary categories. The pooled groups use empirical P.
    fdr = bh_adjust(pvalues)
    for row in primary_rows:
        target = row["Target"]
        if target in fdr:
            row["BH_FDR"] = f"{fdr[target]:.8f}"
    return primary_rows, broad_rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--orfs", type=Path, default=Path("result_1.csv"),
                        help="ORF coordinate and ARG/MGE annotation CSV")
    parser.add_argument("--ko", type=Path, default=Path("KO_anno.xls"),
                        help="Tab-delimited KO table with QUERY_ID and KOs columns")
    parser.add_argument("--output-dir", type=Path, default=Path("."))
    args = parser.parse_args()

    seen, duplicates = audit_duplicate_geneids(args.orfs)
    ko_masks = load_ko_masks(args.ko, seen)
    arg_records, target_totals = build_universe(args.orfs, seen, duplicates, ko_masks)
    del seen, duplicates, ko_masks
    contigs, observed, target_on_arg, target_contigs = build_contig_weights(arg_records)
    del arg_records
    primary, broad = summarize_results(contigs, target_totals, observed, target_on_arg, target_contigs)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    write_tsv(args.output_dir / "arg_mge_ncg_permutation_primary.tsv", primary, list(primary[0]))
    write_tsv(args.output_dir / "arg_mge_ncg_permutation_broad.tsv", broad, list(broad[0]))


if __name__ == "__main__":
    main()
