"""Formulas that stand in for raw physics, and how they are held against it."""

import sys
from fractions import Fraction
from functools import partial
from pathlib import Path

import pytest

from totum import (
    C,
    ChemError,
    H,
    He,
    Li,
    N,
    O,
    Reduction,
    S,
    agrees,
    certificates,
    exact,
    quantity,
    reduction,
    sqrt,
    use,
)
from totum.checking.checker import check
from totum.checking.library import LIBRARY, check_once
from totum.cli import main
from totum.prover.witness.book import Book

PROGRAM = """from totum import *

def small(n):
    "n is below a hundred."
    return n < 100

def add_up(n):
    "Add the numbers one by one."
    return exact(sum(range(n + 1)))

@reduction(of=add_up, when=small, tried=[3, 50], within={within})
def sum_up_to(n):
    "The numbers up to n add up to n (n + 1) / 2."
    return n * (n + {one}) / 2

@theorem
def twelve():
    return sum_up_to(12) == 78

assert add_up(2) == 3
"""


def add_up(n: int) -> Fraction:
    """Add the numbers one by one."""
    return Fraction(sum(range(n + 1)))


def halves(n: int) -> Fraction:
    """Half of n times n + 1."""
    return Fraction(n * (n + 1), 2)


def small(n: int) -> bool:
    """n is below a hundred."""
    return n < 100


def stated(**changes: object) -> Reduction:
    options: dict[str, object] = {"of": add_up, "tried": [(3,), (50,)], "within": 0, **changes}
    return reduction(**options)(halves)  # type: ignore[arg-type]


def test_after_the_trials_only_the_formula_runs() -> None:
    runs = []

    def counted(n: int) -> Fraction:
        """Add the numbers one by one."""
        runs.append(n)
        return add_up(n)

    total = stated(of=counted)
    assert runs == [3, 50]
    assert [total(n) for n in range(10)] == [add_up(n) for n in range(10)]
    assert runs == [3, 50]
    assert [trial.case for trial in total.trials] == [(3,), (50,)]
    assert total.speedup > 0


def test_a_formula_that_misses_the_raw_physics_is_refused() -> None:
    result = check(PROGRAM.format(one=2, within=0))
    [problem] = result.problems
    assert "'sum_up_to' is off by 0.25 of the raw physics for (3), and `within` allows 0" in (
        problem.message
    )
    # Over 3 alone it is a quarter off, and over 50 it is a fiftieth off.
    with pytest.raises(ChemError, match=r"off by 0\.25"):
        reduction(of=add_up, tried=[(50,), (3,)], within=exact("1/10"))(_too_high)


def _too_high(n: int) -> Fraction:
    """A bit more than the sum."""
    return Fraction(n * (n + 2), 2)


def test_a_gap_may_be_as_wide_as_stated_and_no_wider() -> None:
    assert reduction(of=add_up, tried=[(50,)], within=exact("1/51"))(_too_high).trials
    with pytest.raises(ChemError, match="off by"):
        reduction(of=add_up, tried=[(50,)], within=exact("1/52"))(_too_high)


def test_bounds_count_against_the_formula() -> None:
    """A raw answer that is barely known cannot vouch for a formula."""

    def vague(n: int) -> object:
        """Add the numbers, and then doubt the result."""
        total = add_up(n)
        return total + (sqrt(2) ** 2 - 2)

    assert stated(of=vague, within=exact("1e-30")).trials
    with pytest.raises(ChemError, match="off by"):
        stated(of=vague)


def test_a_range_refuses_the_formula_but_not_the_comparison() -> None:
    total = stated(when=small)
    assert total.applies(99)
    assert not total.applies(100)
    with pytest.raises(ChemError, match=r"'halves' does not cover this case; .*: n is below a hun"):
        total(100)
    assert total.gap(100) == 0


@pytest.mark.parametrize(
    ("changes", "message"),
    [
        ({"tried": []}, "'halves' was never tried"),
        ({"tried": [(200,)], "when": small}, r"tried on \(200\), outside its own range"),
        ({"within": exact("1/5")}, "from 0 to 1/10"),
        ({"within": -1}, "from 0 to 1/10"),
        ({"within": 0.01}, "from 0 to 1/10"),
        ({"tried": [(0,)]}, "which could be zero"),
        ({"of": lambda n: n}, "the raw physics of 'halves' needs a docstring"),
        ({"when": lambda n: True}, "the range of reduction 'halves' needs a docstring"),
    ],
)
def test_a_reduction_must_be_stated_in_full(changes: dict[str, object], message: str) -> None:
    with pytest.raises(ChemError, match=message):
        stated(**changes)


def test_a_reduction_whose_raw_physics_calls_the_formula_is_refused() -> None:
    def formula(n: int) -> Fraction:
        """Add the numbers from a closed formula."""
        return halves(n)

    alias = formula

    def helper(n: int) -> Fraction:
        return alias(n)

    def raw(n: int) -> Fraction:
        """Add the numbers one by one."""
        return helper(n)

    previous_profiler = sys.getprofile()
    events = []

    def profiler(frame: object, event: str, argument: object) -> None:
        events.append(event)

    sys.setprofile(profiler)
    try:
        with pytest.raises(ChemError, match=r"raw physics of 'formula'.*calls its own formula"):
            reduction(of=raw, tried=[(3,)], within=0)(formula)
        assert sys.getprofile() is profiler
    finally:
        sys.setprofile(previous_profiler)
    assert events


def test_a_reduction_detects_its_formula_when_it_is_a_callable_alias() -> None:
    class Formula:
        """Add the numbers from a closed formula."""

        __name__ = "formula"

        def __call__(instance, n: int) -> Fraction:
            return halves(n)

    formula = Formula()
    callable_alias = formula

    def raw(n: int) -> Fraction:
        """Add the numbers one by one."""
        return callable_alias(n)

    with pytest.raises(ChemError, match=r"raw physics of 'formula'.*calls its own formula"):
        reduction(of=raw, tried=[(3,)], within=0)(formula)


def test_a_reduction_does_not_confuse_another_callable_instance_with_its_formula() -> None:
    class Formula:
        """Add the numbers from a closed formula."""

        __name__ = "formula"

        def __call__(instance, n: int) -> Fraction:
            return halves(n)

    formula = Formula()
    independent = Formula()

    def raw(n: int) -> Fraction:
        """Add the numbers one by one."""
        return independent(n)

    assert reduction(of=raw, tried=[(3,)], within=0)(formula).gap(3) == 0


def test_a_reduction_finds_the_receiver_first_in_callable_varargs() -> None:
    class Formula:
        """Add the numbers from a closed formula."""

        __name__ = "formula"

        def __call__(*arguments: object) -> Fraction:
            assert isinstance(arguments[1], int)
            return halves(arguments[1])

    formula = Formula()
    alias = formula

    def raw(n: int) -> Fraction:
        """Add the numbers one by one."""
        return alias(n)

    with pytest.raises(ChemError, match=r"raw physics of 'formula'.*calls its own formula"):
        reduction(of=raw, tried=[(3,)], within=0)(formula)


def test_a_reduction_keeps_a_named_receiver_ahead_of_varargs() -> None:
    class Formula:
        """Add the numbers from a closed formula."""

        __name__ = "formula"

        def __call__(instance, *arguments: int) -> Fraction:
            return halves(arguments[0])

    formula = Formula()

    def raw(n: int) -> Fraction:
        """Add the numbers one by one."""
        return formula(n)

    with pytest.raises(ChemError, match=r"raw physics of 'formula'.*calls its own formula"):
        reduction(of=raw, tried=[(3,)], within=0)(formula)


def test_a_reduction_detects_its_formula_through_a_partial_alias() -> None:
    def calculate(n: int) -> Fraction:
        """Add the numbers from a closed formula."""
        return halves(n)

    formula = partial(calculate)
    formula.__dict__.update(__name__="formula", __doc__="Add the numbers from a closed formula.")
    alias = formula

    def raw(n: int) -> Fraction:
        """Add the numbers one by one."""
        return alias(n)

    with pytest.raises(ChemError, match=r"raw physics of 'formula'.*calls its own formula"):
        reduction(of=raw, tried=[(3,)], within=0)(formula)


def test_nested_reductions_restore_their_monitoring_and_can_be_reused() -> None:
    tools = tuple(sys.monitoring.get_tool(number) for number in range(6))
    inner = stated()

    def raw_with_inner_check(n: int) -> Fraction:
        """Add the numbers after checking a nested reduction."""
        inner.gap(n)
        return add_up(n)

    @reduction(of=raw_with_inner_check, tried=[(3,)], within=0)
    def outer(n: int) -> Fraction:
        """Add the numbers up to n, after checking a nested reduction."""
        return halves(n)

    assert outer.gap(5) == 0
    assert outer.gap(10) == 0
    assert tuple(sys.monitoring.get_tool(number) for number in range(6)) == tools


def test_both_sides_must_give_a_number_and_the_formula_a_statement() -> None:
    def words(n: int) -> str:
        """Not a number."""
        return "many"

    with pytest.raises(ChemError, match="needs a number from its raw physics, not 'many'"):
        stated(of=words)

    def silent(n: int) -> Fraction:
        return add_up(n)

    with pytest.raises(ChemError, match="'silent' needs a docstring"):
        reduction(of=add_up, tried=[(3,)], within=0)(silent)


def test_a_claim_that_uses_a_shortcut_says_so() -> None:
    result = check(PROGRAM.format(one=1, within=0))
    assert result.ok, result.problems
    [direct, shortcut] = result.evidence
    assert not direct.reduction
    assert shortcut.reduction
    assert str(shortcut) == "theorem 'twelve': rests on reductions"


def test_the_command_reports_reductions(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    program = tmp_path / "sums.totum.py"
    program.write_text(PROGRAM.format(one=1, within=0))
    assert main(["--reductions", str(program)]) == 0
    summary, details = capsys.readouterr().out.splitlines()
    assert "ok (1 reductions, 1 assertions, 1 theorems; resting 1 on reductions)" in summary
    assert details.startswith("  reduction 'sum_up_to': 2 cases tried, off by at most 0, about ")


def test_energy_has_mass_whatever_holds_it() -> None:
    """E = m c^2 from bouncing light alone, on cases that the library did not try."""
    trapped = use("relativity").mass_of_trapped_energy
    for energy, length, push in (("2 J", "3 m", "5 m s^-2"), ("1 GJ", "1 cm", "1e9 m s^-2")):
        gap = trapped.gap(quantity(energy), quantity(length), quantity(push))
        assert gap < exact("1e-6")


def test_molecules_keep_the_doubt_about_a_measured_mass() -> None:
    gases = use("gases")
    raw = gases.pressure_of_molecules.raw(
        12, quantity("20 nm"), quantity("1 nm"), quantity("300 K")
    )
    assert raw.measured
    assert raw.error > 0


@pytest.mark.parametrize("seed", [2, 3])
def test_gas_pressure_does_not_hang_on_one_lucky_draw(seed: int) -> None:
    gas = use("colliding_molecules").Gas(
        27, quantity("1 m"), quantity("5 cm"), quantity("1 kg"), quantity("3 m^2 s^-2"), seed
    )
    ideal = 27 * quantity("1 Pa")
    assert abs(gas.run(700).pressure / ideal - 1) < exact("0.02")


def test_bodies_refuse_what_makes_no_sense() -> None:
    bodies = use("interacting_bodies")
    with pytest.raises(ChemError, match="same number of directions"):
        bodies.body(quantity("1 kg"), [quantity("1 m")], [])


def test_a_case_is_shown_as_it_was_written() -> None:
    def protons(pair: tuple[object, int], charge: int) -> int:
        """Count nothing much."""
        return 1

    def wrong(pair: tuple[object, int], charge: int) -> int:
        """Twice too much."""
        return 2

    with pytest.raises(ChemError, match=r"raw physics for \(\(H, 2\), 0\), and"):
        reduction(of=protons, tried=[((H, 2), 0)], within=0)(wrong)


def test_a_mixed_pair_of_isotopes_swings_as_the_formula_says() -> None:
    """The raw swing of a pair that the library did not try: hydrogen with one heavy atom."""
    nuclei = use("moving_nuclei")
    assert nuclei.swing_time.gap((H, 1), (H, 2), 0) < exact("0.01")


def test_a_bond_length_needs_atoms_that_have_a_size_here() -> None:
    nuclei = use("moving_nuclei")
    assert nuclei.bond_length(C, N, 3) == quantity("114 pm")
    with pytest.raises(ChemError, match="is single, double, or triple"):
        nuclei.bond_length(N, H, 2)
    with pytest.raises(ChemError, match="its electrons pair up"):
        nuclei.swing_time((N, 14), (H, 1), 1)


def test_a_bond_that_two_bare_atoms_do_not_form_is_not_solved() -> None:
    """Two lone carbon atoms are not the single bond of ethane, so nothing may stand in for it."""
    with pytest.raises(ChemError, match="no molecule here has a C-C bond of order 1"):
        use("moving_nuclei").bond_length.raw(C, C, 1)


def test_atoms_that_only_repel_have_no_spring() -> None:
    with pytest.raises(ChemError, match="never settle"):
        use("moving_nuclei").spring(He, He)


def test_bonds_whose_electrons_dodge_need_atoms_that_settle_and_have_the_orbitals() -> None:
    nuclei = use("moving_nuclei")
    with pytest.raises(ChemError, match="never settle"):
        nuclei.dodging_spring(H, H, unpaired=2)
    with pytest.raises(ChemError, match="there are no orbitals here for Li"):
        nuclei.dodging_waves((Li, 7), (H, 1))
    with pytest.raises(ChemError, match="9 electrons cannot leave 0 unpaired"):
        nuclei.dodging_waves((O, 16), (H, 1))


def test_the_spacing_of_the_lengths_hardly_changes_a_bond() -> None:
    """A curve in the length itself, or one away from the lowest point, moved the swing by 5%.

    Two electrons have few arrangements, and all are found, so here only the curve can be wrong.
    """
    spring = use("moving_nuclei").dodging_spring
    length, stiffness = spring(H, H)
    for spacing in ("0.1", "0.3"):
        other = spring(H, H, spacing=exact(spacing))
        assert abs(other[0] / length - 1) < exact("0.002")
        assert abs(other[1] / stiffness - 1) < exact("0.01")


def test_an_angle_is_refused_where_lone_pairs_are_crowded_or_nothing_is_known() -> None:
    angles = use("bond_angles").bond_angle
    for case in ((N, (H, (O, 2))), (N, (H, H), -1), (S, (H, H)), (O, (H, H, H, H), 2)):
        with pytest.raises(ChemError, match="no lone pair near a double bond"):
            angles(*case)
    with pytest.raises(ChemError, match="C cannot have 2 bonds and 0 unpaired electrons"):
        angles(C, (H, H))


def test_nuclei_settle_only_around_a_centre_with_an_angle() -> None:
    settled = use("bond_angles").settled
    for neighbours in ((H,), (H,) * 5):
        with pytest.raises(ChemError, match="two to four neighbours"):
            settled(C, neighbours)


def test_angles_do_not_depend_on_how_the_neighbours_are_listed() -> None:
    angles = use("bond_angles")
    places = [(0, 0, 2), (exact("1.5"), 0, 0)]
    assert agrees(angles.between(*places), 90)
    assert agrees(angles.between(*reversed(places)), 90)
    assert angles.between((0, 0, 1), (0, 0, -3)) == 180


def test_integrals_of_shells_that_did_not_move_are_remembered_and_stay_right() -> None:
    """After a hydrogen moves and comes back, every table is the same as one made from nothing."""
    orbitals, gaussians = use("molecular_orbitals"), use("gaussian_orbitals")
    names = gaussians.Integrals.__init__.__globals__

    def water(side: str) -> object:
        places = [(O, (0, 0, 0)), (H, (0, 0, exact("1.8"))), (H, (exact(side), 0, exact("-0.5")))]
        return orbitals.Molecule(places).integrals

    def forget() -> None:
        orbitals.brought.__globals__["_brought"].cache_clear()
        for cache in ("_pair", "_pushes"):
            names[cache].cache_clear()

    def worked_out() -> int:
        count: int = names["_pushes"].cache_info().misses
        return count

    forget()
    water("1.7")
    every = worked_out()
    water("1.8")
    both = worked_out()
    assert 0 < both - every < every, "what did not move was worked out again"
    kept = water("1.7")
    assert worked_out() == both, "what came back was worked out again"
    forget()
    fresh = water("1.7")
    for table in ("pushes", "energies", "overlaps", "places", "off"):
        assert getattr(kept, table) == getattr(fresh, table), table


def test_an_angle_needs_two_bonds() -> None:
    """Counting pairs gave 120 degrees for an atom alone, and 180 for carbon without electrons."""
    angles = use("bond_angles").bond_angle
    for case in ((O, ()), (C, ()), (O, (H,), 1), (C, ((N, 3),))):
        assert not angles.applies(*case), case
    with pytest.raises(ChemError, match="two or more bonds"):
        angles(O, ())


def test_ammonia_settles_at_the_same_angles_from_another_start() -> None:
    """It used to stop up to 0.6 degrees early, so the answer hung on where the nuclei started."""
    angles = use("bond_angles")
    other = (
        (exact("2.3"),),
        (exact("1.6"), 130),
        (exact("1.7"), 60, 300),
    )
    found = [
        angles.between(places[i], places[j])
        for places in (angles.settled(N, (H,) * 3), angles.settled(N, (H,) * 3, start=other))
        for i, j in ((0, 1), (0, 2), (1, 2))
    ]
    assert max(found) - min(found) < exact("0.1")


def test_places_and_neighbours_may_be_lists_and_a_charge_is_a_whole_number() -> None:
    orbitals, angles = use("molecular_orbitals"), use("bond_angles")
    listed = orbitals.Molecule([(H, [0, 0, 0]), (H, [0, 0, exact("1.4")])])
    assert listed.energy.value == orbitals.in_pairs(H, H, exact("1.4")).energy.value
    assert angles.settled(O, [H, H]) == angles.settled(O, (H, H))
    for wrong in ("x", exact("0.5")):
        with pytest.raises(ChemError, match="whole number"):
            angles.settled(O, (H, H), wrong)


def test_measured_angles_say_that_they_are_measured() -> None:
    path = LIBRARY / "chemistry" / "bond_angles.totum.py"
    rests = {claim.name: claim.evidence for claim in check_once(path).theorems}
    for name in (
        "few_orbitals_squeeze_too_much",
        "more_orbitals_bring_water_within_a_degree",
        "hydrogen_cyanide_is_straight",
    ):
        assert rests[name].measured, name


def test_a_search_for_electrons_that_stops_early_is_an_error() -> None:
    orbitals = use("molecular_orbitals")
    with pytest.raises(ChemError, match=r"did not settle in 5 rounds.*bring its atoms closer"):
        orbitals.in_pairs(C, O, exact("2.8"), rounds=5)


def test_stretched_carbon_monoxide_settles_in_its_lowest_state() -> None:
    """It used to flip between two clouds for good, and gave an energy 8 hartrees too high.

    PySCF 2.15 finds these energies to be the lowest from eight starts. Pulay's method alone, with
    no care far from the end, settles 0.38 hartrees too high at 5 Bohr radii.
    """
    orbitals = use("molecular_orbitals")
    for distance, energy in (("2.8", "-111.057209"), ("5", "-110.761696"), ("7", "-110.752314")):
        found = orbitals.in_pairs(C, O, exact(distance), rounds=40)
        assert abs(found.energy - exact(energy)) < exact("2e-6")


def test_the_other_searches_say_so_too_when_they_stop_early() -> None:
    atoms, orbitals = use("many_electrons"), use("molecular_orbitals")
    with pytest.raises(ChemError, match="this atom did not settle in 2 rounds"):
        atoms.State(2, {0: [(1, 10000), (1, 20000), (1, 35000)]}, {(1, 0): 2}, rounds=2)
    mixture = use("electron_correlation").correlated(
        orbitals.in_pairs(H, H, exact("1.4"), rich=True), exact("0.003")
    )
    with pytest.raises(ChemError, match="the mixture did not settle in 0 rounds"):
        mixture._mix(rounds=0)
    angles = use("bond_angles")
    with pytest.raises(ChemError, match="a start needs 1 number for the first"):
        angles.settled(O, (H, H), start=((2,), (2,)))


def test_swings_need_isotopes_a_shape_and_known_orbitals() -> None:
    swings = use("molecule_vibrations").swings
    water_ = (O, 16), ((H, 1), (H, 1))
    with pytest.raises(ChemError, match="`orbitals` is one of few, rich, dodging, and not 'best'"):
        swings(*water_, orbitals="best")
    with pytest.raises(ChemError, match="The molecule is water"):
        use("molecule_vibrations").turning_time((C, 12), ((O, 16), (O, 16)), 1)


def test_a_molecule_on_a_ridge_is_no_resting_one() -> None:
    """Ammonia pressed flat is level but not at rest. Such a motion has a negative stiffness."""
    inner = use("molecule_vibrations").motions.__globals__["_inner"]
    places = [(0, 0, 0), (0, 0, 2), (2, 0, 0)]
    motions = [(exact(k), [exact(0)] * 9) for k in (0, 0, 0, 0, 0, 0, -3, 5, 7)]
    with pytest.raises(ChemError, match="rest on a ridge"):
        inner(motions, places)


def test_a_straight_molecule_has_one_swing_more() -> None:
    """Turning around its own line moves no nucleus, so only five motions are no swings."""
    inner = use("molecule_vibrations").motions.__globals__["_inner"]
    motions = [(exact(k), [exact(0)] * 9) for k in (0, 0, 0, 0, 0, 2, 3, 5, 7)]
    for third, left in (((0, 0, -2), [2, 3, 5, 7]), ((2, 0, 0), [3, 5, 7])):
        assert [k for k, _ in inner(motions, [(0, 0, 0), (0, 0, 2), third])] == left


def test_swapping_the_hydrogens_changes_no_swing() -> None:
    """One bond starts shorter than the other, so this would show a molecule that is not at rest."""
    swings = use("molecule_vibrations").swings
    one = swings((O, 16), ((H, 1), (H, 2)))
    other = swings((O, 16), ((H, 2), (H, 1)))
    assert all(abs(x / y - 1) < exact("0.001") for x, y in zip(one, other, strict=True))


def test_swings_say_what_to_write_instead() -> None:
    swings = use("molecule_vibrations").swings
    hydrogens = (H, 1), (H, 1)
    for centre, neighbours in (((O, 16), (H, H)), (O, hydrogens), (("O", 16), hydrogens)):
        with pytest.raises(ChemError, match=r"pair of an element and its mass number, such as \(H"):
            swings(centre, neighbours)
        with pytest.raises(ChemError, match=r"pair of an element and its mass number, such as \(H"):
            use("molecule_vibrations").turning_time(centre, neighbours, 1)
    with pytest.raises(ChemError, match="two to four neighbours; for two atoms, see `waves`"):
        swings((O, 16), ((H, 1),))
    with pytest.raises(ChemError, match="9 electrons here cannot all be in pairs"):
        swings((O, 16), hydrogens, charge=1)
    start = [[exact("1.9")], [exact("2.1"), 95]]
    assert swings((O, 16), hydrogens, start=start) == swings((O, 16), hydrogens, start=start)


def test_swings_are_estimates_and_claim_no_bound() -> None:
    """They came with a bound on rounding only, 100,000 times smaller than the error of a nudge."""
    found = use("molecule_vibrations").swings((O, 16), ((H, 1), (H, 1)))
    assert all(speed.error == 0 and speed.measured for speed in found)


def test_a_swing_too_soft_to_tell_from_turning_is_refused() -> None:
    inner = use("molecule_vibrations").motions.__globals__["_swings_only"]
    motions = [(exact(k), [exact(0)] * 9) for k in (0, 0, 0, 0, 0, 1, 3, 5, 7)]
    with pytest.raises(ChemError, match="cannot be told from turning"):
        inner(motions, [(0, 0, 0), (0, 0, 2), (2, 0, 0)])


def test_better_orbitals_for_swings_give_lower_energies() -> None:
    """The swings with these take minutes, so this only looks at the energy of one shape."""
    energy = use("molecule_vibrations").motions.__globals__["_energy"]
    places = [(0, 0, 0), (0, 0, exact("1.8")), (exact("1.75"), 0, exact("-0.45"))]
    few, rich, dodging = (energy((O, H, H), places, 0, how) for how in ("few", "rich", "dodging"))
    assert few - 2 < rich < few
    assert rich - exact("0.3") < dodging < rich - exact("0.1")


def test_nuclei_that_lose_their_way_ask_for_another_start() -> None:
    """The advice was only about places and unpaired electrons, which nobody chose here."""
    with pytest.raises(ChemError, match=r"on the way to rest.*give a `start` nearer its shape"):
        use("bond_angles").settled(O, (H, H), start=((7,), (9, 100)))


_PROVED = """
n, y, clock = unknown("n"), unknown("y"), unknown("clock")

def positive(n):
    "The input is positive."
    return n > 0

def raw(n):
    "Read the unchanged input at time 1."
    return n

rates = [(y, 0), (clock, 1)]

def model(n):
    return rates, [(y, n), (clock, 0)], (clock, 1), y

@theorem
def unchanged():
    with given(n > 0):
        return lasts(rates, always=[], never_falls=[y >= n, y <= n])

def short(n):
    "Read the unchanged input."
    return n + OFFSET

decorator = reduction(of=raw, tried=[(2,)], within=0, when=positive, over=(n,),
                      model=model, proof=unchanged)
short = decorator(short)

@theorem
def uses_short():
    return short(4) == 4
"""


def test_a_reduction_proves_its_formula_against_the_exact_model() -> None:
    result = check(_PROVED.replace("OFFSET", "0"))
    assert result.ok, result.problems
    [item] = result.reductions
    assert item.proof is not None
    assert result.evidence[-1].proved_reduction
    assert not result.evidence[-1].reduction
    assert (
        str(result.evidence[-1])
        == "theorem 'uses_short': rests on reductions with proved error bounds"
    )


def test_a_reduction_proof_can_substitute_its_parameters() -> None:
    source = _PROVED.replace("proof=unchanged", "proof=unchanged.where([(n, n + 1)])")
    source = source.replace("[(y, n), (clock, 0)]", "[(y, n + 1), (clock, 0)]")
    source = source.replace("return n\n", "return n + 1\n")
    result = check(source.replace("OFFSET", "1").replace("short(4) == 4", "short(4) == 5"))
    assert result.ok, result.problems


def test_a_proof_factory_can_use_what_the_range_guarantees() -> None:
    source = _PROVED.replace("proof=unchanged", "proof=lambda n: unchanged.where([(n, n**2 / n)])")
    source = source.replace("[(y, n), (clock, 0)]", "[(y, n**2 / n), (clock, 0)]")
    result = check(source.replace("n + OFFSET", "n**2 / n"))
    assert result.ok, result.problems


def test_the_command_distinguishes_proved_bounds_and_trials(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    program = tmp_path / "proved.totum.py"
    program.write_text(_PROVED.replace("OFFSET", "0"), encoding="utf-8")
    book = tmp_path / "proofs.json"
    assert main(["--reductions", "--proofs", str(book), str(program)]) == 0
    output = capsys.readouterr().out
    assert "resting 1 on reductions with proved bounds" in output
    assert "error at most 0 proved against the exact model; 1 cases tried" in output
    checked = certificates.check_file(book)
    assert not checked.problems
    assert "short_error_bound" in {name for name, _ in checked.theorems}


@pytest.mark.parametrize(
    ("original", "changed", "message"),
    [
        ("n + OFFSET", "n + (n - 2)**2", "error bound"),
        ("proof=unchanged", "proof=unrelated", "error bound"),
        ("[(y, n), (clock, 0)]", "[(y, n + 1), (clock, 0)]", "error bound"),
        ("return n > 0", "return n >= 0", "error bound"),
        (
            "return rates, [(y, n), (clock, 0)], (clock, 1), y",
            "return rates, [(y, n), (clock, 0)], (clock, 1), short(n)",
            "the exact model calls its own reduction formula",
        ),
    ],
)
def test_proved_reductions_reject_a_mismatched_proof(
    original: str, changed: str, message: str
) -> None:
    source = _PROVED.replace(original, changed).replace("OFFSET", "0")
    result = check("@theorem\ndef unrelated():\n    return True\n" + source)
    assert not result.ok
    assert message in result.problems[0].message


@pytest.mark.parametrize("bound", ["above=0", "below=100", "between=(1, 100)"])
def test_a_proved_reduction_requires_bounds_in_its_explicit_range(bound: str) -> None:
    source = _PROVED.replace('unknown("n")', f'unknown("n", {bound})')
    result = check(source.replace("OFFSET", "0"))
    assert not result.ok
    assert "use plain unknowns without implicit bounds" in result.problems[0].message


def test_a_bound_cannot_use_invariants_established_after_waiting() -> None:
    source = _PROVED.replace(
        "return lasts(rates, always=[], never_falls=[y >= n, y <= n])",
        "return happens(clock >= 2, rates, 2 - clock, 1) and lasts(rates, always=[clock > 1])",
    )
    result = check(source.replace("OFFSET", "0"))
    assert not result.ok
    assert "motion proof must establish its invariants from the start" in result.problems[0].message


def test_michaelis_menten_error_is_proved_within_its_range() -> None:
    result = check_once(LIBRARY / "chemistry" / "catalysts.totum.py")
    assert result.ok, result.problems
    rate = next(one for one in result.reductions if one.name == "turnover_rate")
    assert rate.proof is not None
    assert rate.within == Fraction(1, 200)
    assert len(rate.trials) == 4
    book = Book()
    assert book.add(rate.proof)
    replay = certificates.check(book.data())
    assert not replay.problems
    assert [name for name, _ in replay.theorems] == ["turnover_rate_error_bound"]

    # Enzyme reaches exactly one thousandth of Km + S at this boundary.
    case = (
        quantity("0.5 mmol/L"),
        quantity("1 umol/L"),
        quantity("1000000 L/mol/s"),
        quantity("250 s^-1"),
        quantity("250 s^-1"),
    )
    assert rate.applies(*case)
    assert rate(*case) == quantity("125 umol/L/s")
    assert not rate.applies(case[0], 2 * case[1], *case[2:])
    assert not rate.applies(0 * case[0], *case[1:])
