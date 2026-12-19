"""A library count, index, or charge is not a truth value."""

from collections.abc import Callable
from types import SimpleNamespace

import pytest

from totum import (
    ChemError,
    H,
    O,
    S,
    Sc,
    count,
    exact,
    ion,
    molecule,
    quantity,
    reduction,
    sqrt,
    use,
    world,
)


@pytest.mark.parametrize("boolean", [False, True])
@pytest.mark.parametrize(
    ("name", "call", "parameter"),
    [
        ("bands", lambda m, b: m.conducts([exact(1), exact(2)], b), "electrons"),
        ("qubits", lambda m, b: m.flip(b), "place"),
        ("many_particles", lambda m, b: m.empty(b), "places"),
        ("quantum_light", lambda m, b: m.photons(b), ""),
        ("quantum_algorithms", lambda m, b: m.rounds_found(2, 15, b), "count"),
        ("quantum_algorithms", lambda m, b: m.rounds_found(b, 15), "base"),
        ("metal_complexes", lambda m, b: m.d_count(Sc, b), "charge"),
        ("bands", lambda m, b: m.bloch_wave(1, b), "cells"),
        ("wells", lambda m, b: m.harmonic_energy(b, exact(1)), "level"),
    ],
)
def test_library_integer_parameters_reject_booleans(
    name: str, call: Callable[[SimpleNamespace, bool], object], parameter: str, boolean: bool
) -> None:
    message = (
        f"`{parameter}` must be a number, not {boolean}" if parameter else "there are no beams with"
    )
    with pytest.raises(ChemError, match=message):
        call(use(name), boolean)


def test_qubit_count_rejects_true() -> None:
    with pytest.raises(ChemError, match=r"`count` must be a number, not True"):
        use("qubits").start(True)


def test_grid_radii_rejects_true() -> None:
    hydrogen = use("molecular_orbitals").in_pairs(H, H, exact("1.4"))
    with pytest.raises(ChemError, match="radii` is a whole number from 1 up"):
        use("molecular_grids").Grid(hydrogen.integrals, radii=True)


@pytest.mark.parametrize("boolean", [False, True])
@pytest.mark.parametrize(
    ("name", "args"),
    [
        ("phenomenological_fail", (exact("1/100"), exact("1/100"))),
        ("circuit_fail", (exact("1/100"),)),
        ("mended_each_round_fail", (exact("1/100"), exact("1/100"))),
    ],
)
def test_faulty_mending_rejects_a_boolean_for_the_rounds(
    name: str, args: tuple[object, ...], boolean: bool
) -> None:
    fail = getattr(use("faulty_mending"), name)
    with pytest.raises(ChemError, match=rf"`rounds` must be a number, not {boolean}"):
        fail(3, boolean, *args)


@pytest.mark.parametrize(
    ("name", "args"),
    [
        ("phenomenological_fail", (False, exact("1/100"))),
        ("phenomenological_fail", (exact("1/100"), False)),
        ("circuit_fail", (False,)),
        ("mended_each_round_fail", (exact("1/100"), False)),
    ],
)
def test_faulty_mending_rejects_false_for_a_chance_of_zero(
    name: str, args: tuple[object, ...]
) -> None:
    fail = getattr(use("faulty_mending"), name)
    parameter = "p" if args[0] is False else "q"
    with pytest.raises(ChemError, match=rf"`{parameter}` must be a number, not False"):
        fail(3, 1, *args)


@pytest.mark.parametrize("unfit", [False, True, -1, exact("3/2")])
def test_an_unprotected_bit_needs_a_whole_number_of_rounds(unfit: object) -> None:
    message = (
        f"`rounds` must be a number, not {unfit}"
        if isinstance(unfit, bool)
        else "number of rounds is a whole number from 0 up, not"
    )
    with pytest.raises(ChemError, match=message):
        use("faulty_mending").an_unprotected_bit_fails(unfit, exact("1/10"))


@pytest.mark.parametrize("unfit", [False, True, 0, exact("3/2")])
def test_a_surface_code_needs_a_whole_number_for_its_distance(unfit: object) -> None:
    message = (
        f"`distance` must be a number, not {unfit}"
        if isinstance(unfit, bool)
        else "distance is a whole number from 1 up, not"
    )
    with pytest.raises(ChemError, match=message):
        use("faulty_mending").qubits_for(unfit)


def test_the_least_rounds_and_the_least_distance_are_still_answered() -> None:
    faulty = use("faulty_mending")
    assert faulty.an_unprotected_bit_fails(0, exact("1/10")) == 0
    assert faulty.an_unprotected_bit_fails(1, exact("1/10")) == exact("1/10")
    assert faulty.qubits_for(1) == 1


@pytest.mark.parametrize("boolean", [False, True])
def test_atoms_and_substances_are_not_repeated_a_truth_value_of_times(boolean: bool) -> None:
    water = molecule(H * 2 + O)
    for repeat in (
        lambda: H * boolean,
        lambda: boolean * H,
        lambda: water * boolean,
        lambda: boolean * water,
        lambda: (water + water) * boolean,
    ):
        with pytest.raises(ChemError, match="whole number"):
            repeat()


@pytest.mark.parametrize("boolean", [False, True])
def test_an_ion_and_an_atom_are_not_charged_a_truth_value(boolean: bool) -> None:
    with pytest.raises(ChemError, match="ion\\(S"):
        ion(S + O * 4, boolean)
    with pytest.raises(ChemError, match="charge"):
        H(charge=boolean)
    with pytest.raises(ChemError, match="isotope"):
        H(isotope=boolean)


def test_one_atom_is_still_made_by_multiplying_with_one() -> None:
    assert count(H, H * 1 + O) == 1


@pytest.mark.parametrize("boolean", [False, True])
def test_a_quantity_and_an_algebraic_number_are_not_raised_to_a_truth_value(boolean: bool) -> None:
    for base in (quantity("2 m"), sqrt(2)):
        with pytest.raises(ChemError, match="a power is a whole number"):
            base**boolean


@pytest.mark.parametrize("boolean", [False, True])
def test_a_world_is_not_cut_into_a_truth_value_of_parts(boolean: bool) -> None:

    with pytest.raises(ChemError, match="parts"):
        world(quantity("1 ms")).finer(boolean)


@pytest.mark.parametrize("boolean", [False, True])
def test_a_reduction_is_not_held_to_a_truth_value_of_error(boolean: bool) -> None:
    def raw(n: int) -> int:
        """Raw."""
        return n

    with pytest.raises(ChemError, match="exact number"):
        reduction(of=raw, tried=[(1,)], within=boolean)(raw)
