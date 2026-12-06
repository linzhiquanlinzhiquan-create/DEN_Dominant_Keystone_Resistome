"""Figure 2E nearest interval distances for annotated ARG and MGE loci."""

from collections import defaultdict
from collections.abc import Hashable, Iterable

Locus = tuple[Hashable, int | None, int | None]


def nearest_distances_bp(
    arg_loci: Iterable[Locus],
    mge_loci: Iterable[Locus],
) -> list[int | None]:
    """Return one nearest MGE distance per ARG record, in input order.

    Each locus is (contig_key, start_bp, end_bp). Use a unique contig key
    throughout, such as a (sample, contig_id) pair. Either endpoint order
    is accepted. Missing endpoints are represented by None.
    """
    mges_by_contig: dict[Hashable, list[tuple[int, int]]] = defaultdict(list)
    for contig, start, end in mge_loci:
        if start is not None and end is not None:
            left, right = sorted((start, end))
            mges_by_contig[contig].append((left, right))

    distances = []
    for contig, start, end in arg_loci:
        candidates = mges_by_contig.get(contig)
        if start is None or end is None or not candidates:
            distances.append(None)
            continue

        arg_left, arg_right = sorted((start, end))
        # Use endpoint separation in bp. Touching or overlapping intervals give zero.
        distances.append(min(
            max(mge_left - arg_right, arg_left - mge_right, 0)
            for mge_left, mge_right in candidates
        ))
    return distances
