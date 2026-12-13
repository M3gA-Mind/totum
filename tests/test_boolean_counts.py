"""A library count, index, or charge is not a truth value."""

from collections.abc import Callable
from types import SimpleNamespace

import pytest

from chemlean import ChemError, H, Sc, exact, use


@pytest.mark.parametrize("boolean", [False, True])
@pytest.mark.parametrize(
    ("name", "call", "message"),
    [
        ("bands", lambda m, b: m.conducts([exact(1), exact(2)], b), "cannot hold"),
        ("qubits", lambda m, b: m.flip(b), "whole number from 0 up for each qubit"),
        ("many_particles", lambda m, b: m.empty(b), "whole number of places"),
        ("quantum_light", lambda m, b: m.photons(b), "there are no beams with"),
        ("quantum_algorithms", lambda m, b: m.rounds_found(2, 15, b), "qubits for the exponents"),
        ("quantum_algorithms", lambda m, b: m.rounds_found(b, 15), "base is a whole number"),
        ("metal_complexes", lambda m, b: m.d_count(Sc, b), "with charge"),
        ("bands", lambda m, b: m.bloch_wave(1, b), "whole number of cells"),
        ("wells", lambda m, b: m.harmonic_energy(b, exact(1)), "energy level is a whole number"),
    ],
)
def test_library_integer_parameters_reject_booleans(
    name: str, call: Callable[[SimpleNamespace, bool], object], message: str, boolean: bool
) -> None:
    with pytest.raises(ChemError, match=message):
        call(use(name), boolean)


def test_qubit_count_rejects_true() -> None:
    with pytest.raises(ChemError, match="whole number of qubits from 1 up"):
        use("qubits").start(True)


def test_grid_radii_rejects_true() -> None:
    hydrogen = use("molecular_orbitals").in_pairs(H, H, exact("1.4"))
    with pytest.raises(ChemError, match="radii` is a whole number from 1 up"):
        use("molecular_grids").Grid(hydrogen.integrals, radii=True)
