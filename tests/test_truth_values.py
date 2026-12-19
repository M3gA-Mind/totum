"""No library program takes `True` for 1 or `False` for 0 where it counts something."""

import inspect
from pathlib import Path
from types import GeneratorType

import pytest
from library_observations import Called

from totum import ChemError, Law, Reduction, exact, library, quantity, use
from totum.library import LIBRARY, check_once

ANY_NUMBER = {
    "acids": "celsius",
    "alloys": "first second",
    "bands": "wave_number on_site",
    "beta_spectrum": "strength",
    "black_hole_paths": "turn weight",
    "calculus": "x",
    "chaos": "time",
    "compact_stars": "nucleons_per_electron speed",
    "decay": "at_start",
    "density_functionals": "steep",
    "einstein_equations": "mass_ charge_ turn stretch pressure",
    "electron_gas": "up down",
    "errors": "own shared",
    "exoplanets": "reflected_share",
    "expansion": "size now",
    "first_minutes": "deuterons",
    "geometric_phase": "tilt",
    "giants": "nucleons_per_electron helium",
    "glasses": "decades",
    "interacting_bodies": "strength",
    "kinetics": "start",
    "ladder_states": "by",
    "least_action": "x v",
    "lined_up_spins": "u",
    "magnetic_materials": "g",
    "magnetic_moments": "g",
    "matrices": "x value low high",
    "mixed_states": "x y",
    "nuclear_matter": "protons",
    "oldest_light": "redshift curvature",
    "opposite_spins": "g",
    "polymers": "cosine parts",
    "probability": "expected",
    "quantum_information": "share",
    "quantum_light": "overlap share",
    "qubits": "share",
    "remembering_magnets": "peak",
    "rotating_black_holes": "mass_ turn",
    "schrodinger": "potential",
    "spin": "angle first_angle second_angle share",
    "star_interiors": "hydrogen helium",
    "stars": "reflected_share nucleons_per_electron",
    "statistical_mechanics": "average",
    "strong_force": "charge_whole",
    "superconductivity": "reach",
    "tensors": "x",
    "time_evolution": "hbar",
    "titrations": "base strong_acid",
    "turning_bodies": "tilt",
    "variation": "steps off value near",
}
"""Amounts, shares, angles, and sizes, for which any number will do, such as 1/2.

They count nothing. Whole numbers are only what the library happens to call them with.
"""

TRUE_OR_FALSE = {
    "identical_particles": "spin",  # `is_spin` is a question for ranges: no to True and False
    "molecular_spectra": "dipole",  # whether it changes, so a condition fits
    "quantum_algorithms": "number",  # the answer of a question about bits may be a condition
    "quantum_information": "first second",  # two bits to send
}
"""Numbers that may well come from a condition."""


def check_truth_value_calls(called_by_the_library: Called) -> set[tuple[str, str, str]]:
    """Each public function is called again as the library calls it, with one number replaced.

    This finds programs that nobody thought of. What it cannot see are functions that the library
    itself never calls with a whole number, and those that start with an underscore.
    """
    files = sorted(
        (path, result) for path, result in library._checked.items() if path.is_relative_to(LIBRARY)
    )
    excused = {
        (program, name)
        for names in (ANY_NUMBER, TRUE_OR_FALSE)
        for program, listed in names.items()
        for name in listed.split()
    }
    answered: dict[str, tuple[tuple[str, str], str]] = {}
    tried = set()
    for path, result in files:
        assert result.ok, (path.name, result.problems)
        program = path.name.removesuffix(".totum.py")
        for name, function in vars(result.public).items():
            for changed, given in called_by_the_library.get((str(path), name), {}).items():
                tried.add((program, name, changed))
                for truth in (True, False):
                    if (trouble := _answer(function, {**given, changed: truth})) is not None:
                        call = f"{program}.{name}({changed}={truth})"
                        answered[call] = (program, changed), trouble
    unexcused = [f"{c}: {trouble}" for c, (key, trouble) in answered.items() if key not in excused]
    advice = "call `no_truth_values` of `counting` first in these:"
    assert not unexcused, "\n".join([advice, *unexcused])
    return tried


def check_truth_value_exceptions(roots: tuple[Path, ...]) -> None:
    """Every documented Boolean exception names an existing function argument."""
    programs = {path.name.removesuffix(".totum.py"): path for path in roots}
    for program, names in [*ANY_NUMBER.items(), *TRUE_OR_FALSE.items()]:
        if program not in programs:
            assert any(LIBRARY.rglob(f"{program}.totum.py")), program
            continue
        public = vars(check_once(programs[program]).public).values()
        functions = [x.test if isinstance(x, Law) else x for x in public]
        functions = [x.formula if isinstance(x, Reduction) else x for x in functions]
        codes = [f.__code__ for f in functions if inspect.isfunction(f)]
        arguments = {name for code in codes for name in code.co_varnames[: code.co_argcount]}
        assert set(names.split()) <= arguments, program


def _answer(function: object, given: dict[str, object]) -> str | None:
    """What the function says to these arguments, or None if it refuses them in words."""
    assert callable(function)
    try:
        answer = function(*given.values())
        if isinstance(answer, GeneratorType):
            next(answer, None)
    except ChemError:
        return None
    except Exception as error:
        return f"a bare {type(error).__name__}"
    return f"the answer {answer!r:.60}"


@pytest.mark.parametrize("truth", [False, True])
@pytest.mark.parametrize(
    ("program", "name", "arguments", "wrong"),
    [
        ("hydrogen", "state_exists", (None, 0, 0), "n"),
        ("hydrogen", "wavelength", (3, None, "any isotope"), "lower"),
        ("stabilizers", "single", ("X", None, 3), "place"),
        ("ladder_states", "quanta", (None,), "number"),
        ("angular_momentum", "possible_totals", (2, None), "b"),
        ("titrations", "davies_ion", (0, None), "charge"),
        ("polymers", "self_avoiding_walks", (None,), "steps"),
        ("nuclides", "nuclides", (None,), "protons"),
        ("compressible_flow", "area_mach", (exact("1.4"), None, 1), "mach"),
        ("compressible_flow", "area_mach", (exact("1.4"), 1, None), "area_ratio"),
        ("compressible_flow", "prandtl_meyer", (exact("1.4"), None, 0), "mach"),
        ("cells_growth", "biomass_change", (None, 1, 2), "biomass"),
        ("cells_growth", "biomass_change", (1, None, 1), "growth"),
        ("cells_growth", "biomass_change", (1, 1, None), "dilution"),
        ("effusion", "rate_ratio", (None, 4), "first_mass"),
        ("effusion", "rate_ratio", (1, None), "second_mass"),
        ("self_polarizing_beams", "against_or_along", (None, -1), "direction"),
    ],
)
def test_the_message_names_the_number_that_was_wrong(
    program: str, name: str, arguments: tuple[object, ...], wrong: str, truth: bool
) -> None:
    given = [truth if x is None else x for x in arguments]
    with pytest.raises(ChemError, match=f"`{wrong}` must be a number, not {truth}"):
        getattr(use(program), name)(*given)


@pytest.mark.parametrize("truth", [False, True])
def test_a_place_among_several_is_no_truth_value(truth: bool) -> None:
    """The search above does not look into arguments that a star gathers, as in `*places`."""
    entanglement, tables = use("entanglement"), use("stabilizers")
    with pytest.raises(ChemError, match=f"`place` must be a number, not {truth}"):
        entanglement.seen_from(entanglement.singlet, truth)
    with pytest.raises(ChemError, match=f"`place` must be a number, not {truth}"):
        tables.apply(tables.start(2), "hadamard", truth)


def test_it_is_written_where_each_program_can_find_it() -> None:
    """The check is in one place, so that all programs say the same."""
    assert Path(LIBRARY, "foundations/counting.totum.py").is_file()
    with pytest.raises(ChemError, match="`charge` must be a number, not False"):
        use("counting").no_truth_values(protons=1, charge=False)
    use("counting").no_truth_values(protons=1, charge=0)


@pytest.mark.parametrize("truth", [False, True])
@pytest.mark.parametrize("parameter", ["population", "capacity", "growth"])
def test_logistic_populations_refuse_boolean_numbers(parameter: str, truth: bool) -> None:
    model = use("populations")
    rate = quantity("1 s^-1")
    arguments = {"population": 1, "capacity": 2, "growth": rate, parameter: truth}
    error = f"`{parameter}` must be a number, not {truth}"
    with pytest.raises(ChemError, match=error):
        model.logistic_rate(**arguments)
    with pytest.raises(ChemError, match=error):
        model.logistic_growth_rate(rate, *arguments.values())


@pytest.mark.parametrize("truth", [False, True])
@pytest.mark.parametrize("bad_count", ["susceptible", "infectious"])
def test_sir_rates_refuse_boolean_counts(bad_count: str, truth: bool) -> None:
    model = use("epidemics")
    rate = quantity("1 s^-1")
    arguments = {"susceptible": 1, "infectious": 1, "transmission": rate, "removal": rate}
    arguments[bad_count] = truth
    message = f"`{bad_count}` must be a number, not {truth}"
    with pytest.raises(ChemError, match=message):
        model.sir_rates(**arguments)
    for law in (
        model.sir_susceptible_rate,
        model.sir_infectious_rate,
        model.sir_removed_rate,
    ):
        with pytest.raises(ChemError, match=message):
            law(rate, *arguments.values())


@pytest.mark.parametrize("truth", [False, True])
def test_superconductor_type_refuses_a_boolean_ratio(truth: bool) -> None:
    model = use("superconductivity")
    with pytest.raises(ChemError, match=f"`kappa_squared` must be a number, not {truth}"):
        model.gl_superconductor_type(truth, "II")


@pytest.mark.parametrize("truth", [False, True])
def test_greenhouse_refuses_boolean_absorptivity(truth: bool) -> None:
    model = use("greenhouse")
    emission = quantity("1 K") ** 4
    for formula in (
        model.one_layer_ground_temperature_fourth_power,
        model.one_layer_greenhouse_bound,
    ):
        with pytest.raises(ChemError, match=f"`absorptivity` must be a number, not {truth}"):
            formula(emission, truth)


@pytest.mark.parametrize("truth", [False, True])
@pytest.mark.parametrize("parameter", ["angular_frequency", "eps", "rho"])
def test_matter_maxwell_refuses_boolean_scalars(parameter: str, truth: bool) -> None:
    model = use("maxwell")
    scalars = {"angular_frequency": 1, "eps": 1, "rho": 0}
    scalars[parameter] = truth
    zero = (0, 0, 0)
    slopes = (zero,) * 3
    with pytest.raises(ChemError, match=f"`{parameter}` must be a number, not {truth}"):
        model.matter_maxwell(
            scalars["angular_frequency"],
            zero,
            zero,
            slopes,
            slopes,
            scalars["eps"],
            scalars["rho"],
            zero,
        )


def test_law_refuses_boolean_numbers_before_its_range() -> None:
    law = use("compressible_flow").area_mach
    message = r"`mach` must be a number, not True"
    assert not law.applies(exact("1.4"), True, 1)
    with pytest.raises(ChemError, match=message):
        law(exact("1.4"), True, 1)


def test_family_formula_refuses_boolean_number_passed_by_keyword() -> None:
    formula = use("mechanics").virial_balance
    with pytest.raises(ChemError, match=r"`surface` must be a number, not True"):
        formula(exact(2), surface=True, boundary=exact(1))
