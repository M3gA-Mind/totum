"""Library numeric arguments refuse truth values."""

import inspect
import re
from pathlib import Path
from types import GeneratorType

import pytest
from library_observations import Called

from totum import ChemError, Law, Reduction, exact, quantity, use
from totum.checking import library
from totum.checking.library import LIBRARY
from totum.checking.library_inputs import allows_truth


def _formula(function: object) -> object:
    if isinstance(function, Law):
        return function.test
    if isinstance(function, Reduction):
        return function.formula
    return function


def _check_law_arguments(law: Law | Reduction) -> None:
    """Exercise the boundary even for a law argument that was never observed as an integer."""
    formula = _formula(law)
    assert callable(formula)
    names = []
    for parameter in inspect.signature(formula).parameters.values():
        if parameter.kind not in (
            inspect.Parameter.POSITIONAL_ONLY,
            inspect.Parameter.POSITIONAL_OR_KEYWORD,
            inspect.Parameter.VAR_POSITIONAL,
        ):
            continue
        names.append(parameter)
    for index, parameter in enumerate(names):
        if allows_truth(parameter):
            continue
        for truth in (True, False):
            case: list[object] = [None] * len(names)
            case[index] = truth
            expected = re.escape(f"`{parameter.name}` must be a number, not {truth}")
            assert not law.applies(*case), (law.name, parameter.name, truth)
            with pytest.raises(ChemError, match=f"^{expected}$"):
                law(*case)


def check_truth_value_calls(called_by_the_library: Called) -> set[tuple[str, str, str]]:
    """Each public function is called again as the library calls it, with one number replaced.

    Laws and reductions are also probed directly, even for arguments with no recorded call.
    """
    files = sorted(
        (path, result) for path, result in library._checked.items() if path.is_relative_to(LIBRARY)
    )
    failures = []
    tried = set()
    for path, result in files:
        assert result.ok, (path.name, result.problems)
        program = path.name.removesuffix(".totum.py")
        for one in [*result.laws, *result.reductions]:
            assert isinstance(one, Law | Reduction)
            formula = _formula(one)
            if inspect.isfunction(formula) and formula.__code__.co_filename == str(path):
                _check_law_arguments(one)
        for name, function in vars(result.public).items():
            observed = called_by_the_library.get((str(path), name), {})
            if not observed:
                continue
            formula = _formula(function)
            assert callable(formula)
            parameters = inspect.signature(formula).parameters
            for changed, given in observed.items():
                if allows_truth(parameters[changed]):
                    continue
                tried.add((program, name, changed))
                for truth in (True, False):
                    if (trouble := _answer(function, {**given, changed: truth})) is not None:
                        call = f"{program}.{name}({changed}={truth})"
                        failures.append(f"{call}: {trouble}")
    assert not failures, "\n".join(failures)
    return tried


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


def test_a_law_keeps_boolean_flags_and_rejects_boolean_numbers() -> None:
    law = use("membranes").sphere_minimizes_bending
    assert law(1, 0, True)
    assert not law.applies(1, 0, False)
    with pytest.raises(ChemError, match=r"^`energy_ratio` must be a number, not True$"):
        law(True, 0, True)


@pytest.mark.parametrize("incident", [False, True])
def test_wave_interface_refuses_a_boolean_speed(incident: bool) -> None:
    wave = use("waves")
    with pytest.raises(ChemError, match=rf"^`incident` must be a number, not {incident}$"):
        wave.interface_coefficients(incident, quantity("2 m/s"))
