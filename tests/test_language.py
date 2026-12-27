from copy import deepcopy
from fractions import Fraction
from pathlib import Path

import pytest

from totum import (
    C,
    ChemError,
    Fe,
    H,
    Mn,
    N,
    Na,
    O,
    Reaction,
    S,
    Structure,
    Tc,
    TheoremError,
    amount,
    balance,
    balanced,
    certificates,
    charge,
    conserved,
    count,
    describe,
    electron,
    exact,
    ion,
    mass,
    measured,
    molecule,
    quantity,
    reaction,
    simulate,
    source,
    theorem,
)
from totum.checking.checker import check
from totum.chemistry.elements import ELEMENTS
from totum.cli import main
from totum.prover.witness.book import Book

HYDROGEN, OXYGEN, WATER = molecule(H * 2), molecule(O * 2), molecule(H * 2 + O)
METHANE, CARBON_DIOXIDE = molecule(C + H * 4), molecule(C + O * 2)
IRON_2, IRON_3 = ion(Fe, +2), ion(Fe, +3)
PAIR, SINGLE = molecule(N * 2 + O * 4), molecule(N + O * 2)
SULFATE = ion(S + O * 4, -2)
BURN = METHANE + 2 * OXYGEN >> CARBON_DIOXIDE + 2 * WATER
VESSEL = 5 * METHANE + 6 * OXYGEN


def test_the_element_table_is_complete() -> None:
    assert len(ELEMENTS) == 118
    known = {"H": 1, "Fe": 26, "Ag": 47, "Nd": 60, "Au": 79, "U": 92, "Og": 118}
    assert {symbol: ELEMENTS[symbol].number for symbol in known} == known
    weights = {"Cl": "35.45", "Ag": "107.87", "Au": "196.97", "U": "238.03"}
    assert {symbol: ELEMENTS[symbol].weight for symbol in weights} == {
        symbol: Fraction(weight) for symbol, weight in weights.items()
    }


def test_mass_is_exact() -> None:
    assert mass(H * 2 + S + O * 4) == exact("98.072")
    assert mass(2 * WATER) == 2 * mass(WATER)


def test_mass_needs_a_standard_weight() -> None:
    with pytest.raises(ChemError, match="Tc has no standard atomic weight"):
        mass(Tc + O * 2)
    assert "unknown (Tc has no standard atomic weight)" in describe(Tc + O * 2)


def test_counts_atoms_charge_and_amounts() -> None:
    assert count(O, 2 * molecule(H * 2 + S + O * 4)) == 8
    assert count(N, WATER) == 0
    assert charge(2 * ion(Na, +1) + SULFATE) == 0
    assert amount(OXYGEN, 2 * HYDROGEN + 3 * OXYGEN) == 3
    assert amount(N * 2, OXYGEN) == 0


@pytest.mark.parametrize("value", [O * 2, O + H, WATER, "O"])
def test_count_needs_an_element(value: Structure) -> None:
    with pytest.raises(ChemError, match="name one element"):
        count(value, WATER)


def test_describe() -> None:
    expected = "SO4^2-\n  atoms: S: 1, O: 4\n  charge: -2\n  mass: 96.056 g/mol"
    assert describe(SULFATE) == expected
    assert "atoms: none" in describe(electron)


def test_rejects_unbalanced_atoms_and_charge() -> None:
    with pytest.raises(ChemError, match="H: 4 on the left, 2 on the right"):
        reaction(METHANE + OXYGEN >> CARBON_DIOXIDE + WATER)
    with pytest.raises(ChemError, match="charge: 2 on the left, 3 on the right"):
        reaction(IRON_2 >> IRON_3)
    assert not balanced(IRON_2 >> IRON_3)


@pytest.mark.parametrize(
    ("unbalanced", "answer"),
    [
        (
            molecule(C * 3 + H * 8) + OXYGEN >> CARBON_DIOXIDE + WATER,
            "C3H8 + 5 O2 -> 3 CO2 + 4 H2O",
        ),
        (
            molecule(C * 2 + H * 6) + OXYGEN >> CARBON_DIOXIDE + WATER,
            "2 C2H6 + 7 O2 -> 4 CO2 + 6 H2O",
        ),
        (
            ion(Mn + O * 4, -1) + IRON_2 + ion(H, +1) >> ion(Mn, +2) + IRON_3 + WATER,
            "MnO4^- + 5 Fe^2+ + 8 H^+ -> Mn^2+ + 5 Fe^3+ + 4 H2O",
        ),
        (IRON_2 >> IRON_3 + electron, "Fe^2+ -> Fe^3+ + e^-"),
    ],
)
def test_balance_finds_the_coefficients(unbalanced: Reaction, answer: str) -> None:
    assert str(balance(unbalanced)) == answer


@pytest.mark.parametrize(
    ("impossible", "message"),
    [
        (HYDROGEN >> OXYGEN, "no coefficients"),
        (WATER + HYDROGEN >> OXYGEN, "no positive coefficients"),
        (molecule(C) + OXYGEN >> molecule(C + O) + CARBON_DIOXIDE, "not unique"),
    ],
)
def test_balance_explains_failure(impossible: Reaction, message: str) -> None:
    with pytest.raises(ChemError, match=message):
        balance(impossible)


def test_simulation_stops_when_a_reactant_runs_out() -> None:
    after = simulate([BURN], VESSEL, steps=100)
    assert after == 2 * METHANE + 3 * CARBON_DIOXIDE + 6 * WATER
    assert conserved(VESSEL, after)


def test_simulation_respects_the_step_limit_and_order() -> None:
    assert simulate([BURN], VESSEL, steps=0) == VESSEL
    forward = reaction(PAIR >> 2 * SINGLE)
    assert simulate([forward, forward.reverse()], PAIR, steps=2) == 1 * PAIR


def test_simulation_rejects_bad_input() -> None:
    with pytest.raises(ChemError, match="not balanced"):
        simulate([HYDROGEN >> WATER], HYDROGEN, steps=1)
    with pytest.raises(ChemError, match="negative"):
        simulate([BURN], METHANE, steps=-1)


@pytest.mark.parametrize("value", ["ten", "1/0", 18.015])
def test_exact_rejects_what_it_cannot_represent(value: str) -> None:
    with pytest.raises(ChemError):
        exact(value)


def test_theorem_keeps_its_name_and_statement() -> None:
    @theorem
    def neutral() -> bool:
        """Water is neutral."""
        return charge(WATER) == 0

    assert (neutral.name, neutral.statement) == ("neutral", "Water is neutral.")


def test_theorem_rejects_false_and_non_boolean_claims() -> None:
    with pytest.raises(TheoremError, match="is false"):
        theorem(lambda: False)
    with pytest.raises(TheoremError, match="must return True or False"):
        theorem(lambda: 1)  # type: ignore[arg-type, return-value]


def test_exact_keeps_a_number_that_is_already_exact() -> None:
    third = exact("1/3")
    assert exact(third) == third
    assert exact(exact(90)) == 90


def test_exact_asks_for_quotes_only_where_digits_could_be_lost() -> None:
    with pytest.raises(ChemError, match=r'write exact\("0.5"\) with quotes'):
        exact(0.5)  # type: ignore[arg-type]
    for value in (
        quantity("3 m"),
        measured("1.0(1)", source("test-language-a-test", "A test")),
        None,
        True,
    ):
        with pytest.raises(ChemError, match="is not an exact number") as caught:
            exact(value)  # type: ignore[arg-type]
        assert "quotes" not in str(caught.value)


def test_the_words_of_the_proofs_are_words_of_the_language() -> None:
    """Each new word is in `totum.language` with the rest of the vocabulary, and is the same."""
    import totum
    from totum import language

    for word in (
        "first_order",
        "integral",
        "least",
        "greatest",
        "indexed",
        "geometric_sum",
        "counted_geometric_sum",
        "power_series_tail",
        "encloses",
        "enclosure",
        "comes_back",
        "increases",
        "mean_value",
        "taylor_bound",
        "field",
        "whether",
        "partials_at_most",
        "choose",
    ):
        assert getattr(language, word) is getattr(totum, word)


def test_a_program_can_write_and_replay_the_first_order_pendulum(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    program, proofs = tmp_path / "pendulum.totum.py", tmp_path / "proofs.json"
    program.write_text(
        """
@theorem
def pendulum_acceleration_near_rest():
    angle = unknown("angle")
    return show(first_order(-sin(angle), angle) == -1)
""",
        encoding="utf-8",
    )
    assert main(["--no-sorry", "--proofs", str(proofs), str(program)]) == 0
    assert certificates.main([str(proofs)]) == 0
    assert "first_order(" in capsys.readouterr().out


DERIVABLE_GAS = """
pressure = unknown("pressure")
volume = unknown("volume")
amount = unknown("amount")
temperature = unknown("temperature")
log_volume = unknown("log_volume")
args = (pressure, volume, amount, temperature)

def positive_volume(pressure, volume, amount, temperature):
    \"\"\"The volume is positive.\"\"\"
    return volume > 0

@law(when=positive_volume, over=args, source="Helmholtz ideal-gas model")
def helmholtz_pressure(pressure, volume, amount, temperature):
    \"\"\"Pressure times volume is the negative free-energy slope in log volume.\"\"\"
    energy = -amount * temperature * log_volume
    return pressure * volume == -change(energy, [(log_volume, 1)])

@law(when=positive_volume, over=args, from_=[helmholtz_pressure],
     example=[pressure == 1, volume == 1, amount == 1, temperature == 1])
def ideal_gas(pressure, volume, amount, temperature):
    \"\"\"The gas relation in normalized units.\"\"\"
    return pressure * volume == amount * temperature
"""


def test_a_derived_law_is_proved_from_its_core_law_for_every_case() -> None:

    result = check(DERIVABLE_GAS, "derived.totum.py")
    assert result.ok, result.problems
    core, derived = result.laws
    assert core.standing == "core"
    assert derived.standing == "derived"
    assert derived(1, 2, 2, 1) is True
    assert derived(1, 2, 3, 1) is False


def test_a_derived_law_whose_range_leaves_its_core_range_is_refused() -> None:

    source = DERIVABLE_GAS.replace("when=positive_volume, over=args, from_", "over=args, from_")
    [problem] = check(source, "range.totum.py").problems
    assert "range" in problem.message and "helmholtz_pressure" in problem.message
    assert "fails for" in problem.message


def test_a_derivation_that_does_not_follow_is_refused_and_names_the_case() -> None:

    source = DERIVABLE_GAS.replace(
        "return pressure * volume == amount * temperature",
        "return pressure * volume > amount * temperature",
    )
    [problem] = check(source, "false_derivation.totum.py").problems
    assert "ideal_gas" in problem.message and "fails for" in problem.message


def test_a_forged_derivation_certificate_is_rejected_by_certificates_py() -> None:
    checked = check(DERIVABLE_GAS, "derived.totum.py")
    assert checked.ok, checked.problems
    _, derived = checked.laws
    book = Book()
    book.add_law(derived)
    data = book.data()
    assert not certificates.check(data).problems

    for key in ("claim", "range", "uses"):
        forged = deepcopy(data)
        law = forged["laws"][1]
        if key == "claim":
            law["claim"][0] = ">"
        elif key == "range":
            law["range"] = []
        else:
            binding = law["uses"][0][1]
            binding[0], binding[1] = binding[1], binding[0]
        assert certificates.check(forged).problems, key


def test_a_derived_law_binds_a_premises_arguments_in_their_declared_order() -> None:
    source = DERIVABLE_GAS.replace(
        "from_=[helmholtz_pressure]",
        "from_=[(helmholtz_pressure, (2 * pressure, volume, 2 * amount, temperature))]",
    )
    result = check(source, "binding.totum.py")
    assert result.ok, result.problems
    book = Book()
    book.add_law(result.laws[-1])
    assert not certificates.check(book.data()).problems


def test_the_command_writes_and_lists_law_derivations(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    program, proofs = tmp_path / "gas.totum.py", tmp_path / "proofs.json"
    program.write_text(DERIVABLE_GAS, encoding="utf-8")
    assert main(["--laws", "--proofs", str(proofs), str(program)]) == 0
    out = capsys.readouterr().out
    assert "law 'ideal_gas': derived from helmholtz_pressure" in out
    assert "2 law declarations" in out
    assert certificates.main([str(proofs)]) == 0


def test_a_concrete_empirical_law_records_provenance_without_a_symbolic_premise() -> None:
    result = check(
        DERIVABLE_GAS
        + '''
@law(fitted_on="Illustrative observations used by this test")
def fitted(case):
    """An example of a concrete-only empirical law."""
    return case == 2

assert fitted(2)
assert not fitted(1)
''',
        "concrete.totum.py",
    )
    assert result.ok, result.problems
    book = Book()
    for law in reversed(result.laws):
        book.add_law(law)
    data = book.data()
    checked = certificates.check(data)
    assert not checked.problems
    assert ("fitted", "empirical") in checked.laws
    assert data["laws"][0]["claim"] is None
    data["laws"][-1]["uses"][0][0] = 0
    assert certificates.check(data).problems


def test_a_derivation_cannot_hide_a_public_condition_in_its_context() -> None:
    source = '''
x, y = unknown("x"), unknown("y")

@law(over=(y,), source="The model has a positive parameter.")
def positive(y):
    """A positive parameter."""
    return y > 0

def hidden(x, y):
    return x > 0

@law(over=(x,), context=(y,), assuming=hidden, from_=[(positive, (y,))],
     example=[x == 1, y == 1])
def assumed_answer(x):
    """An unrelated premise does not make x positive."""
    return x > 0
'''
    result = check(source, "hidden.totum.py")
    assert not result.ok
    assert "proof context" in result.problems[0].message


def test_proof_context_is_separate_from_the_arguments_and_ranges_of_a_call() -> None:
    source = (
        DERIVABLE_GAS
        + '''
p2, v2 = unknown("p2"), unknown("v2")

def two_states(p, v, other_p, other_v):
    """Both volumes are positive."""
    return v > 0, other_v > 0

def shared(p, v, other_p, other_v, n, t):
    return n > 0, t > 0

@law(when=two_states, over=(pressure, volume, p2, v2), context=(amount, temperature),
     assuming=shared, from_=[(ideal_gas, args), (ideal_gas, (p2, v2, amount, temperature))],
     example=[pressure == 1, volume == 2, p2 == 2, v2 == 1, amount == 1, temperature == 2])
def fixed_temperature(p, v, other_p, other_v):
    """The product is fixed."""
    return p * v == other_p * other_v
'''
    )
    result = check(source, "context.totum.py")
    assert result.ok, result.problems
    fixed = result.laws[-1]
    assert fixed(1, 2, 2, 1)
    assert not fixed(1, 2, 1, 1)
    assert not fixed.applies(1, 2, 2, 0)
    book = Book()
    book.add_law(fixed)
    data = book.data()
    assert not certificates.check(data).problems
    for key, value in (("arguments", 3), ("caller_ranges", 3), ("caller_ranges", 1)):
        altered = deepcopy(data)
        altered["laws"][-1][key] = value
        assert certificates.check(altered).problems, key


def test_agreement_uses_bounded_inputs_and_keeps_the_checked_formula() -> None:
    result = check(
        '''
x, y = unknown("x", "m"), unknown("y", "m")
scale = 2

def positive(x, y):
    """Both lengths are positive."""
    return x > 0, y > 0

@law(over=(x, y), when=positive, source="A scale of two", agreement=True)
def twice(x, y):
    """The second length is twice the first."""
    return x * scale, y

scale = 3

source("test-law-length", "A length reading")
reading = measured("2.00(1) m", "test-law-length", sample="first")

@theorem
def reading_matches():
    return twice(reading, quantity("4.02 m"))
''',
        "lengths.totum.py",
    )
    assert result.ok, result.problems
    [twice] = result.laws
    [claim] = result.theorems
    assert {ref.key for ref in claim.evidence.sources} == {"test-law-length"}
    assert {ctx.sample for ctx in claim.evidence.contexts} == {"first"}
    length = measured("2.00(1) m", source("test-language-test", "Test"))
    assert twice(length, quantity("4.02 m"))
    assert not twice(length, quantity("6 m"))
    assert not twice.applies(-length, quantity("4 m"))
    with pytest.raises(ChemError, match="wrong unit"):
        twice(length, quantity("4 s"))
    with pytest.raises(ChemError, match="takes 2 arguments"):
        twice(length)


@pytest.mark.parametrize(
    ("expression", "message"),
    [
        ("field('F', '1', of=[x], order=True)", "nonnegative integer order"),
        ("field('F', '1', of=[x, x], order=1)", "distinct unbounded real unknowns"),
        ("field('F', '1', of=[unknown('z', above=0)], order=1)", "unbounded real unknowns"),
        ("field('F', '1', of=[x], order=1)()", "field arguments"),
        ("field('F', '1', of=[x], order=1)(t)", "matching units"),
    ],
)
def test_fields_require_valid_coordinates_limits_and_calls(expression: str, message: str) -> None:
    result = check(f"x, t = unknown('x', 'm'), unknown('t', 's')\n{expression}")
    assert len(result.problems) == 1
    assert message in result.problems[0].message
