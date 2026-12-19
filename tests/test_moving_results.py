"""What `errors` and `decoherence` refuse, because the question has no answer."""

from types import SimpleNamespace

import pytest
from conftest import Tried

from totum import ChemError, amplitude, exact, use


@pytest.fixture(scope="module")
def errors() -> SimpleNamespace:
    return use("errors")


@pytest.fixture(scope="module")
def decoherence() -> SimpleNamespace:
    return use("decoherence")


@pytest.mark.parametrize("coherence", ["-0.1", "1.1"])
def test_a_coherence_outside_0_to_1_is_refused(
    decoherence: SimpleNamespace, coherence: str
) -> None:
    with pytest.raises(ChemError, match="a coherence is a number from 0 to 1"):
        decoherence.chance([amplitude(1), amplitude(1)], exact(coherence))


@pytest.mark.parametrize("alike", [{(1, 0): 1}, {(0, 0): 1}, {(0, 2): 1}, {(0, 1): 2}])
def test_errors_cannot_be_alike_in_a_way_that_makes_no_sense(
    errors: SimpleNamespace,
    alike: dict[tuple[int, int], int],
) -> None:
    with pytest.raises(ChemError, match="`alike` needs two places in order and a number"):
        errors.spread_through(lambda x, y: x - y, (exact(3), exact(2)), (1, 1), alike)


def test_one_reading_is_not_called_consistent(errors: SimpleNamespace) -> None:
    with pytest.raises(ChemError, match="one reading has nothing to be consistent with"):
        errors.readings_are_consistent([(exact(1), exact(1))])


def test_a_formula_that_bends_too_much_for_its_error_is_refused(errors: SimpleNamespace) -> None:
    with pytest.raises(ChemError, match="reduction 'spread_after' does not cover this case"):
        errors.spread_after(lambda x: x**2, exact(1), exact(1))


@pytest.mark.parametrize("spreads", [(), (1,), (1, 1, 1)])
def test_a_spread_is_needed_for_each_reading_and_no_more(
    errors: SimpleNamespace, spreads: tuple[int, ...]
) -> None:
    with pytest.raises(ChemError, match="needs one spread for each value: 2 values but"):
        errors.spread_through(lambda x, y: x + y, (exact(3), exact(2)), spreads)


def test_a_formula_that_is_flat_where_it_is_read_but_bends_beside_it_is_refused(
    errors: SimpleNamespace,
) -> None:
    # The slope of x + x^3 is 1 at 0 and the second derivative is 0 there, yet one spread away
    # the slope is 4. Raw readings scatter by about 4.4, and a slope alone would say 1.
    with pytest.raises(ChemError, match="reduction 'spread_after' does not cover this case"):
        errors.spread_after(lambda x: x + x**3, exact(0), exact(1))


def test_the_curvature_is_judged_over_the_whole_stated_interval_not_only_its_middle(
    errors: SimpleNamespace,
) -> None:
    assert errors.spread_after.applies(lambda x: x + x**3, exact(0), exact("0.1"))
    assert not errors.spread_after.applies(lambda x: x + x**3, exact(0), exact("0.5"))


def test_several_readings_through_a_formula_that_bends_too_much_are_refused(
    errors: SimpleNamespace,
) -> None:
    with pytest.raises(ChemError, match="bends too much for errors this large"):
        errors.spread_through(lambda x, y: x + y**3, (exact(0), exact(0)), (exact(1), exact(1)))


@pytest.mark.parametrize("spread", ["0", "-1"])
def test_a_best_mean_refuses_a_spread_that_is_not_above_zero(
    errors: SimpleNamespace, spread: str
) -> None:
    with pytest.raises(ChemError, match="a spread must be above 0"):
        errors.best_mean([(exact(1), exact(spread)), (exact(2), exact(1))])


def test_the_library_fixture_observes_the_range_of_a_used_reduction(
    errors: SimpleNamespace, tried_by_the_library: Tried
) -> None:
    file = errors.spread_after.formula.__code__.co_filename
    assert tried_by_the_library[file, "spread_after"] == {True, False}
