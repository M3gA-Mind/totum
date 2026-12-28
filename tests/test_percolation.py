"""Bond percolation on the square lattice, and the exponents of a plane."""

from fractions import Fraction
from itertools import pairwise

import pytest

from totum import ChemError, exact, use


def test_a_small_rectangle_is_crossed_by_duality() -> None:
    perc = use("percolation")
    for height in (1, 2):
        counts = perc.crossing_counts(height)
        for share in (Fraction(1, 5), Fraction(1, 2), Fraction(7, 10)):
            total = perc.crossing_chance(counts, share) + perc.crossing_chance(counts, 1 - share)
            assert total == 1


def test_the_crossing_grows_with_the_share() -> None:
    perc = use("percolation")
    counts = perc.crossing_counts(2)
    assert perc.crossing_counts(exact("2")) == counts
    shares = [Fraction(n, 10) for n in range(11)]
    chances = [perc.crossing_chance(counts, s) for s in shares]
    assert chances[0] == 0 and chances[-1] == 1
    assert all(a < b for a, b in pairwise(chances))


def test_the_percolation_programs_refuse_what_has_no_meaning() -> None:
    perc = use("percolation")
    with pytest.raises(ChemError):
        perc.crossing_counts(3)
    with pytest.raises(ChemError):
        perc.crossing_chance(perc.crossing_counts(1), Fraction(3, 2))
    assert not perc.kesten_threshold.applies(Fraction(-1, 2))
