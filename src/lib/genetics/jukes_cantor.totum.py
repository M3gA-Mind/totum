"""The Jukes-Cantor model for one site with four possible bases.

Every ordered substitution has the same fixed nonnegative rate. The model omits differences
between sites, substitutions and base frequencies. See Jukes and Cantor, Evolution of Protein
Molecules (1969), and Yang and Rannala, Models of Molecular Evolution and Phylogeny
(1998), https://doi.org/10.1101/gr.8.12.1233.
"""

_counting = use("counting")
_BASES = ("A", "C", "G", "T")


def transition_probabilities(rate, time):
    """Return one row as (same base, each particular other base).

    Use a rate per destination, in inverse time, and a nonnegative elapsed time.
    The rate of leaving a base by any route is three times the given rate.
    """
    _counting.no_truth_values(rate=rate, time=time)
    tail = exp(-4 * rate * time)
    return (1 + 3 * tail) / 4, (1 - tail) / 4


def _forward_rate(row, destination, rate):
    """Flow into one base less flow out, from the equal-rate generator."""
    arriving = sum(row[base] for base in _BASES if base != destination)
    return rate * (arriving - 3 * row[destination])


@theorem
def transition_probabilities_obey_the_forward_equation():
    """Every row starts at its named base, stays a probability row, and satisfies P' = P Q."""
    rate = unknown("rate", "s^-1", role="parameter", description="rate per ordered substitution")
    time = unknown("time", "s", role="parameter", description="time since the initial base")
    zero_time = quantity("0 s")
    with given(
        rate >= quantity("0 s^-1"),
        time >= zero_time,
        example=[rate == quantity("1 s^-1"), time == quantity("1 s")],
    ):
        same, other = transition_probabilities(rate, time)
        initial_same, initial_other = transition_probabilities(rate, zero_time)
        if not (
            show(initial_same == 1)
            and show(initial_other == 0)
            and show(same + 3 * other == 1)
            and show(same >= 0)
            and show(other >= 0)
        ):
            return False

        # All four rows are permutations of one another. Both sorts of entry are checked
        # against the four-state generator in a representative row.
        row = {base: same if base == "A" else other for base in _BASES}
        return show(change(same, [(time, 1)]) == _forward_rate(row, "A", rate)) and show(
            change(other, [(time, 1)]) == _forward_rate(row, "C", rate)
        )
