#!/usr/bin/env python3
"""Identify multi-MAG ARG clusters from the validated global nucleotide CDS."""

import argparse
import csv
import subprocess
from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory


def read_loci(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        rows = csv.DictReader(handle, delimiter="\t")
        return {
            row["ARG_locus_ID"]: row["MAG"]
            for row in rows
            if row["include_primary_clustering"].strip().lower() in {"true", "t", "1", "yes", "y"}
        }


def cluster_sequences(fasta, work):
    db = work / "ARG_DB"
    clusters = work / "CLUSTER_DB"
    raw = work / "ARG_cluster_raw.tsv"
    subprocess.run(["mmseqs", "createdb", fasta, db], check=True)
    subprocess.run([
        "mmseqs", "cluster", db, clusters, work / "tmp",
        "--min-seq-id", "0.95", "-c", "0.9", "--cov-mode", "0", "--threads", "16",
    ], check=True)
    subprocess.run(["mmseqs", "createtsv", db, db, clusters, raw], check=True)

    groups = defaultdict(set)
    with raw.open(encoding="utf-8", newline="") as handle:
        for representative, member in csv.reader(handle, delimiter="\t"):
            groups[representative].add(member)
    return groups


def summarize_clusters(groups, loci):
    membership = []
    summaries = []
    assigned = set()
    carriers = set()
    multi_clusters = 0
    multi_loci = 0

    for index, representative in enumerate(sorted(groups), start=1):
        ids = sorted(groups[representative])
        if assigned.intersection(ids):
            raise ValueError("An ARG locus occurs in multiple clusters")
        assigned.update(ids)
        mags = {loci[locus] for locus in ids}
        multi_mag = len(mags) >= 2
        cluster_id = f"identity_95_ARG_cluster_{index:05d}"
        summaries.append({
            "cluster_ID": cluster_id,
            "representative_ARG_locus_ID": representative,
            "ARG_loci_n": len(ids),
            "distinct_MAG_n": len(mags),
            "multi_MAG": str(multi_mag).upper(),
            "MAG_values": ";".join(sorted(mags)),
        })
        for locus in ids:
            membership.append({
                "cluster_ID": cluster_id,
                "representative_ARG_locus_ID": representative,
                "ARG_locus_ID": locus,
                "MAG": loci[locus],
                "multi_MAG": str(multi_mag).upper(),
            })
        if multi_mag:
            multi_clusters += 1
            multi_loci += len(ids)
            carriers.update(mags)

    if not assigned or assigned != loci.keys():
        raise ValueError("MMseqs2 cluster members do not match the validated locus table")

    metrics = {
        "identity_threshold": 0.95,
        "total_ARG_loci": len(membership),
        "total_clusters": len(summaries),
        "multi_MAG_clusters": multi_clusters,
        "multi_MAG_cluster_fraction": multi_clusters / len(summaries),
        "multi_MAG_ARG_loci": multi_loci,
        "multi_MAG_ARG_locus_fraction": multi_loci / len(membership),
        "MAGs_carrying_multi_MAG_cluster": len(carriers),
    }
    return membership, summaries, metrics


def write_tsv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fasta", type=Path, default=Path("ARG_HIGH_CONFIDENCE_UNIQUE_validated.fna"))
    parser.add_argument("--loci", type=Path, default=Path("ARG_locus_master.tsv"))
    parser.add_argument("--output-dir", type=Path, default=Path("."))
    args = parser.parse_args()

    loci = read_loci(args.loci)
    with TemporaryDirectory(prefix="mmseqs_arg_") as directory:
        groups = cluster_sequences(args.fasta, Path(directory))
    membership, summaries, metrics = summarize_clusters(groups, loci)

    args.output_dir.mkdir(parents=True, exist_ok=True)
    write_tsv(args.output_dir / "ARG_cluster_membership.tsv", membership)
    write_tsv(args.output_dir / "ARG_cluster_summary.tsv", summaries)
    write_tsv(args.output_dir / "ARG_cluster_metrics.tsv", [metrics])


if __name__ == "__main__":
    main()
