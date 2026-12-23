"""What the polymer program refuses, and the counts that it reproduces."""

import pytest

from totum import ChemError, exact, quantity, use


def test_a_number_of_steps_must_be_a_whole_number_of_one_or_more() -> None:
    polymers = use("polymers")
    for steps in (0, -3, exact("5/2")):
        with pytest.raises(ChemError, match="whole number of 1 or more"):
            polymers.ideal_size_squared(steps, quantity("1 nm"))


def test_the_extent_of_reaction_must_stay_below_one() -> None:
    polymers = use("polymers")
    for extent in (1, 2, -exact("1/10")):
        with pytest.raises(ChemError, match="from 0 up to but not including 1"):
            polymers.mean_length(extent)
    assert not polymers.carothers.applies(1, 1)
    assert polymers.mean_length(exact("99/100")) == 100


def test_a_bond_cosine_of_one_or_more_is_refused() -> None:
    polymers = use("polymers")
    for cosine in (1, -1, 2):
        with pytest.raises(ChemError, match="above -1 and below 1"):
            polymers.characteristic_ratio(cosine)


def test_shapes_are_counted_on_a_line_only_and_at_reachable_ends() -> None:
    polymers = use("polymers")
    nm, kelvin = quantity("1 nm"), quantity("300 K")
    with pytest.raises(ChemError, match="on a line only"):
        polymers.entropic_pull.raw(nm, 50, nm, kelvin, 3)
    with pytest.raises(ChemError, match="not between two ends"):
        polymers.entropic_pull.raw(2 * nm, 50, nm, kelvin, 1)


def test_self_avoiding_walks_on_a_square_sheet_are_those_of_oeis_a001411() -> None:
    polymers = use("polymers")
    assert [polymers.self_avoiding_walks(n)[0] for n in range(1, 8)] == [
        4, 12, 36, 100, 284, 780, 2172,
    ]  # fmt: skip


def test_flory_refuses_a_dimension_that_is_not_whole() -> None:
    polymers = use("polymers")
    with pytest.raises(ChemError, match="dimension must be a whole number"):
        polymers.flory_exponent(exact("5/2"))


def test_a_worm_like_chain_cannot_be_held_at_its_full_length() -> None:
    polymers = use("polymers")
    um, nm, kelvin = quantity("1 um"), quantity("1 nm"), quantity("300 K")
    with pytest.raises(ChemError, match="short of its length"):
        polymers.worm_force(16 * um, 16 * um, 50 * nm, kelvin)
    with pytest.raises(ChemError, match="persistence length must be above zero"):
        polymers.worm_force(um, 16 * um, 0 * nm, kelvin)
