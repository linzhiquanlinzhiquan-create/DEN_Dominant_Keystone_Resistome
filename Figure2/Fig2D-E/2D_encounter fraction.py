"""Figure 2D cumulative encounter fractions for one supplied ARG set."""

from collections.abc import Iterable

THRESHOLDS_BP = (0, 250, 500, 750, 1000, 1500, 2000, 3000, 4000, 5000, 7000, 10000)


def encounter_fraction(
    nearest_distances_bp: Iterable[int | float | None],
    thresholds_bp: Iterable[int] = THRESHOLDS_BP,
) -> list[dict[str, int | float]]:
    """Use one nearest same-contig MGE distance per supplied ARG record.

    None or NaN represents an unavailable distance. These ARGs stay in the
    denominator. An encounter includes distances equal to the threshold.
    """
    distances = list(nearest_distances_bp)
    n_arg = len(distances)
    curve = []
    for threshold in thresholds_bp:
        n_encounters = sum(distance is not None and distance <= threshold for distance in distances)
        fraction = n_encounters / n_arg if n_arg else float("nan")
        curve.append({
            "distance_bp": threshold,
            "fraction": fraction,
            "fraction_percent": 100 * fraction,
        })
    return curve
