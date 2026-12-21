"""Integrals of |sin|, |cos| and sign-split wave products, split at certified zeros."""

import json
from collections.abc import Callable
from copy import deepcopy
from fractions import Fraction
from typing import Any, cast

import pytest

from totum import (
    ChemError,
    abs_wave_integral,
    angle,
    certificates,
    change,
    cos,
    exact,
    integer,
    integral,
    pi_angle,
    show,
    sin,
    unknown,
    whole_turn,
)
from totum.checking.checker import check
from totum.prover.witness.book import Book

Poly = dict[tuple[tuple[int, int], ...], Fraction]
T = angle("t")
RATES = [(T, 1)]
TURN = 2 * pi_angle


def sine(end: Any, start: Any = 0, antiderivative: Any = None, factor: Any = 1) -> Any:
    """The integral of factor * |sin t|, from `start` to `end`."""
    return abs_wave_integral(
        -cos(T) if antiderivative is None else antiderivative,
        RATES,
        by=T,
        wave=sin(T),
        start=start,
        end=end,
        factor=factor,
    )


def cosine(end: Any, start: Any = 0) -> Any:
    return abs_wave_integral(sin(T), RATES, by=T, wave=cos(T), start=start, end=end)


# --- What the value is, on every stretch between zeros. ---


@pytest.mark.parametrize(
    ("area", "value"),
    [
        (lambda: sine(TURN), 4),
        (lambda: sine(pi_angle), 2),
        (lambda: sine(pi_angle, start=pi_angle * 0), 2),
        (lambda: sine(TURN, start=pi_angle), 2),
        (lambda: sine(0, start=-pi_angle), 2),
        (lambda: sine(pi_angle, start=-pi_angle), 4),
        (lambda: sine(pi_angle, start=-2 * pi_angle), 6),
        (lambda: sine(3 * pi_angle, start=pi_angle), 4),
        (lambda: sine(pi_angle / 2), 1),
        (lambda: sine(whole_turn(1)), 4),
        (lambda: sine(whole_turn(2)), 8),
        (lambda: cosine(TURN), 4),
        (lambda: cosine(pi_angle / 2), 1),
        (lambda: cosine(pi_angle), 2),
        (lambda: cosine(3 * pi_angle / 2), 3),
        (lambda: cosine(pi_angle / 2, start=-pi_angle / 2), 2),
        (lambda: cosine(pi_angle, start=-pi_angle), 4),
    ],
)
def test_the_value_is_the_sum_over_the_stretches_between_zeros(area: Any, value: int) -> None:
    assert show(area() == value)


def test_an_integral_of_the_sign_is_not_the_signed_integral() -> None:
    signed = integral(-cos(T), RATES, by=T, start=0, end=whole_turn(1))
    assert show(signed == 0)
    assert show(sine(TURN) == 4)
    with pytest.raises(ChemError):
        show(sine(TURN) == 0)


@pytest.mark.parametrize("wrong", [0, 2, 3, 8, "16/3", -4])
def test_a_false_value_is_refused(wrong: Any) -> None:
    with pytest.raises(ChemError):
        show(sine(TURN) == (exact(wrong) if isinstance(wrong, str) else wrong))


def test_the_quarter_product_values_are_exact() -> None:
    area = abs_wave_integral(
        -(cos(T) ** 3) / 3, RATES, by=T, wave=sin(T), start=0, end=TURN, factor=cos(T) ** 2
    )
    assert show(area == exact("4/3"))
    with pytest.raises(ChemError):
        show(area == exact("2/3"))
    with pytest.raises(ChemError):
        show(area == exact("8/3"))
    # The signed integral of the same product over a whole turn is zero.
    signed = integral(-(cos(T) ** 3) / 3, RATES, by=T, start=0, end=whole_turn(1))
    assert show(signed == 0)


def test_the_closed_form_of_a_cosine_times_the_magnitude_of_a_sine() -> None:
    theta, k = angle("theta"), integer("k")
    area = abs_wave_integral(
        sin(T) ** 2 / 2, RATES, by=T, wave=sin(T), start=theta, end=whole_turn(k), factor=cos(T)
    )
    assert show(area == -sin(theta) * abs(sin(theta)) / 2)
    with pytest.raises(ChemError):
        show(area == sin(theta) * abs(sin(theta)) / 2)
    with pytest.raises(ChemError):
        show(area == -(sin(theta) ** 2) / 2)


def test_a_signed_product_is_negative_where_the_sine_is() -> None:
    area = abs_wave_integral(
        sin(T) ** 2 / 2, RATES, by=T, wave=sin(T), start=0, end=3 * pi_angle / 2, factor=cos(T)
    )
    # Positive on (0, pi), where sin is, then minus a half on (pi, 3 pi / 2), where it is not.
    assert show(area == exact("-1/2"))
    with pytest.raises(ChemError):
        show(area == exact("1/2"))
    split = abs_wave_integral(
        sin(T) ** 2 / 2, RATES, by=T, wave=sin(T), start=0, end=whole_turn(1), factor=cos(T)
    )
    assert show(split == 0)


# --- What the construction refuses. ---


def test_the_antiderivative_has_to_change_at_the_signed_integrand() -> None:
    for wrong in (cos(T), sin(T), -cos(T) / 2, -cos(T) + sin(T)):
        with pytest.raises(ChemError, match="does not change"):
            sine(TURN, antiderivative=wrong)
    with pytest.raises(ChemError, match="does not change"):
        abs_wave_integral(-cos(T), RATES, by=T, wave=cos(T), start=0, end=TURN)


def test_a_symbolic_end_needs_an_antiderivative_that_is_zero_where_the_wave_is() -> None:
    a = angle("a")
    with pytest.raises(ChemError, match="zero where the sin is"):
        sine(a)
    with pytest.raises(ChemError, match="zero where the cos is"):
        cosine(a)
    # The same integrals with fixed pi ends are fine, as the ends are split at the zeros.
    assert show(sine(pi_angle) == 2)


def test_the_wave_has_to_be_the_sine_or_cosine_of_the_parameter() -> None:
    a = angle("a")
    for wrong in (sin(2 * T), sin(a), sin(T + a), T, cos(T) * sin(T), 1):
        with pytest.raises(ChemError, match="the wave has to be"):
            abs_wave_integral(-cos(T), RATES, by=T, wave=wrong, start=0, end=TURN)


def test_the_factor_and_antiderivative_hold_no_parameter_and_no_other_wave() -> None:
    a = angle("a")
    factors: list[Callable[[], Any]] = [
        lambda: T,
        lambda: sin(2 * T),
        lambda: sin(a),
        lambda: sin(T) / T,
    ]
    for factor in factors:
        with pytest.raises(ChemError):
            abs_wave_integral(-cos(T), RATES, by=T, wave=sin(T), start=0, end=TURN, factor=factor())
    with pytest.raises(ChemError):
        abs_wave_integral(-cos(T) + T, RATES, by=T, wave=sin(T), start=0, end=TURN)
    with pytest.raises(ChemError):
        abs_wave_integral(-cos(2 * T), RATES, by=T, wave=sin(T), start=0, end=TURN)


def test_the_only_rate_is_that_of_the_parameter() -> None:
    v = angle("v")
    for rates in ([], [(T, 2)], [(T, 1), (v, 1)], [(T, 1), (v, 0)], [(v, 1)]):
        with pytest.raises(ChemError):
            abs_wave_integral(-cos(T), rates, by=T, wave=sin(T), start=0, end=TURN)


def test_the_ends_are_zero_a_fixed_angle_a_whole_turn_or_a_half_number_of_pi() -> None:
    a = angle("a")
    for end in (sin(a), a + 1, a * a, pi_angle / 3, 1, pi_angle + a):
        with pytest.raises(ChemError, match="end of this integral"):
            abs_wave_integral(None, RATES, by=T, wave=sin(T), start=0, end=end)


def test_a_split_integral_runs_from_the_lower_end_to_the_higher() -> None:
    with pytest.raises(ChemError, match="lower end"):
        sine(0, start=TURN)


def test_a_split_integral_crosses_a_bounded_number_of_quarter_turns() -> None:
    assert show(sine(whole_turn(16)) == 64)
    with pytest.raises(ChemError, match="quarter turns"):
        sine(whole_turn(17))


def test_the_antiderivative_dimension_is_plain() -> None:
    with pytest.raises(ChemError):
        abs_wave_integral(-cos(T), RATES, by=T, wave=sin(T), start=0, end=TURN, factor="x")


# --- The window rule, with its orders and its sign. ---


def window(start: Any, end: Any, factor: Any = 1) -> Any:
    return abs_wave_integral(None, RATES, by=T, wave=sin(T), start=start, end=end, factor=factor)


def _subinterval_program(body: str) -> str:
    return (
        "from totum import *\n"
        'T, tau, a, b = angle("t"), angle("tau"), angle("a"), angle("b")\n'
        "turn = 2 * pi_angle\n"
        "rates = [(T, 1)]\n" + body
    )


_SUBINTERVAL = """
whole = abs_wave_integral(-cos(T), rates, by=T, wave=sin(T), start=0, end=turn)
part = abs_wave_integral(None, rates, by=T, wave=sin(T), start=a, end=b)

@theorem
def bound():
    with given(a >= 0, b >= a, b <= turn):
        return show(part <= 4, using=[part <= whole])
"""


def test_a_subinterval_integral_is_at_most_four_once_all_three_orders_are_given() -> None:
    result = check(_subinterval_program(_SUBINTERVAL), "windows.totum.py")
    assert result.ok, result.problems


@pytest.mark.parametrize(
    "givens",
    ["b >= a, b <= turn", "a >= 0, b <= turn", "a >= 0, b >= a", "a >= 1, b >= a, b <= turn"],
)
def test_a_missing_or_shifted_order_gives_no_bound(givens: str) -> None:
    body = _SUBINTERVAL.replace("a >= 0, b >= a, b <= turn", givens)
    result = check(_subinterval_program(body), "windows.totum.py")
    assert not result.ok


def test_a_window_whose_ends_are_the_other_way_round_has_no_bound() -> None:
    body = _SUBINTERVAL.replace("b >= a", "a >= b")
    assert not check(_subinterval_program(body), "windows.totum.py").ok


def test_a_window_whose_integrand_may_be_below_zero_has_no_bound() -> None:
    # cos t |sin t| is negative on (pi, 3 pi / 2), so a window of it is not at most the whole.
    body = """
whole = abs_wave_integral(
    sin(T) ** 2 / 2, rates, by=T, wave=sin(T), start=0, end=turn, factor=cos(T)
)
part = abs_wave_integral(None, rates, by=T, wave=sin(T), start=a, end=b, factor=cos(T))

@theorem
def bound():
    with given(a >= 0, b >= a, b <= turn):
        return show(part <= whole)
"""
    assert not check(_subinterval_program(body), "windows.totum.py").ok


def test_a_window_of_a_different_integrand_is_not_compared() -> None:
    body = """
whole = abs_wave_integral(-cos(T), rates, by=T, wave=sin(T), start=0, end=turn)
part = abs_wave_integral(None, rates, by=T, wave=sin(T), start=a, end=b, factor=cos(T) ** 2)

@theorem
def bound():
    with given(a >= 0, b >= a, b <= turn):
        return show(part <= whole)
"""
    assert not check(_subinterval_program(body), "windows.totum.py").ok


def test_a_window_of_the_cosine_is_not_compared_with_one_of_the_sine() -> None:
    body = """
whole = abs_wave_integral(sin(T), rates, by=T, wave=cos(T), start=0, end=turn)
part = abs_wave_integral(None, rates, by=T, wave=sin(T), start=a, end=b)

@theorem
def bound():
    with given(a >= 0, b >= a, b <= turn):
        return show(part <= whole)
"""
    assert not check(_subinterval_program(body), "windows.totum.py").ok


def test_a_window_has_no_value_of_its_own_and_cannot_move() -> None:
    a = angle("a")
    part = window(0, a)
    with pytest.raises(ChemError, match="no value"):
        change(part, [(a, 1)])
    with pytest.raises(ChemError):
        show(part == 0)
    with pytest.raises(ChemError):
        show(part >= 0)  # Not even its sign, without the order of its ends.


def test_a_window_cannot_move_with_the_unknowns_of_its_factor() -> None:
    x = unknown("x")
    part = window(0, pi_angle, factor=x)
    with pytest.raises(ChemError, match="no value"):
        change(part, [(x, 1)])


def test_a_program_that_moves_a_windows_factor_is_refused() -> None:
    body = """
x = unknown("x")
T = angle("t")
w = abs_wave_integral(None, [(T, 1)], by=T, wave=sin(T), start=0, end=pi_angle, factor=x)
show(change(w, [(x, 1)]) == 0)
"""
    assert not check("from totum import *\n" + body, "moving.totum.py").ok


def test_an_antiderivative_not_zero_where_the_sine_is_is_refused_at_every_degree() -> None:
    th = angle("th")
    # F0 = c^4 does not vanish where s does, so no closed form follows from it.
    with pytest.raises(ChemError, match="zero where the sin is"):
        abs_wave_integral(
            cos(T) ** 4, RATES, by=T, wave=sin(T), start=th, end=0, factor=-4 * cos(T) ** 3
        )
    # The one that does vanish, c^4 - 1, is taken.
    area = abs_wave_integral(
        cos(T) ** 4 - 1, RATES, by=T, wave=sin(T), start=th, end=0, factor=-4 * cos(T) ** 3
    )
    assert area is not None


# --- The checker, with forged certificates. ---


def _written(body: str) -> dict[str, Any]:
    result = check("from totum import *\n" + body, "abs_waves.totum.py")
    assert result.ok, result.problems
    book = Book()
    for theorem in result.theorems:
        assert book.add(theorem)
    return cast(dict[str, Any], json.loads(json.dumps(book.data())))


_SPLIT = """
t = angle("t")
area = abs_wave_integral(-cos(t), [(t, 1)], by=t, wave=sin(t), start=0, end=2 * pi_angle)

@theorem
def it():
    return show(area == 4)
"""

_CLOSED = """
t, th, k = angle("t"), angle("th"), integer("k")
area = abs_wave_integral(
    sin(t) ** 2 / 2, [(t, 1)], by=t, wave=sin(t), start=th, end=whole_turn(k), factor=cos(t)
)

@theorem
def it():
    return show(area == -sin(th) * abs(sin(th)) / 2)
"""

_BOUND = """
t, a, b = angle("t"), angle("a"), angle("b")
turn = 2 * pi_angle
whole = abs_wave_integral(-cos(t), [(t, 1)], by=t, wave=sin(t), start=0, end=turn)
part = abs_wave_integral(None, [(t, 1)], by=t, wave=sin(t), start=a, end=b)

@theorem
def it():
    with given(a >= 0, b >= a, b <= turn):
        return show(part <= 4, using=[part <= whole])
"""


def _problems(data: dict[str, Any]) -> str:
    problems = certificates.check(data).problems
    assert problems, "the forged certificate was accepted"
    return " | ".join(problems)


def _integrals(data: dict[str, Any]) -> list[tuple[dict[str, Any], int, dict[str, Any]]]:
    found = []
    for statement in data["statements"]:
        for n, atom in enumerate(statement["atoms"]):
            if "integral" in atom:
                found.append((statement, n, atom["integral"]))
    return found


@pytest.mark.parametrize("body", [_SPLIT, _CLOSED, _BOUND])
def test_honest_certificates_are_accepted(body: str) -> None:
    assert not certificates.check(_written(body)).problems


def test_checker_recomputes_the_split_value_when_an_end_changes() -> None:
    data = _written(_SPLIT)
    _, _, one = _integrals(data)[0]
    # Make the end one pi: the value is then 2, and the statement says 4.
    pi_atom = next(i for i, a in enumerate(data["statements"][0]["atoms"]) if "pi" in a)
    one["at_to"][0][1] = [["1", [[pi_atom, 1]]]]
    assert _problems(data)


def test_checker_refuses_a_changed_wave() -> None:
    data = _written(_SPLIT)
    _, _, one = _integrals(data)[0]
    one["wave"] = "cos"
    assert _problems(data)


def test_checker_refuses_an_antiderivative_that_changes_at_something_else() -> None:
    data = _written(_SPLIT)
    _, _, one = _integrals(data)[0]
    one["antiderivative"] = [["-2", powers] for _, powers in one["antiderivative"]]
    assert "does not change" in _problems(data)


def test_checker_refuses_a_factor_that_is_not_the_integrand_over_the_wave() -> None:
    data = _written(_SPLIT)
    _, _, one = _integrals(data)[0]
    one["factor"] = [["2", []]]
    assert "factor times its wave" in _problems(data)


def test_checker_refuses_a_window_that_claims_to_have_an_antiderivative() -> None:
    data = _written(_BOUND)
    for _, _, one in _integrals(data):
        if one["opaque"]:
            one["antiderivative"] = deepcopy(one["of"])
    assert _problems(data)


def test_checker_refuses_an_integral_with_a_value_made_into_a_window() -> None:
    data = _written(_SPLIT)
    _, _, one = _integrals(data)[0]
    one["opaque"] = True
    one["antiderivative"] = []
    assert _problems(data)


def test_checker_refuses_the_integral_step_of_a_window() -> None:
    data = _written(_BOUND)
    statement = data["statements"][0]
    atom = next(n for _, n, one in _integrals(data) if one["opaque"])
    run = certificates.Run(certificates.atom_reader._read_atoms(statement["atoms"]), [])
    with pytest.raises(certificates.Refused):
        run._integral(atom)


def test_checker_needs_the_root_atom_that_the_closed_form_uses() -> None:
    data = _written(_CLOSED)
    statement = data["statements"][0]
    roots = [atom for atom in statement["atoms"] if "root" in atom]
    assert roots
    for atom in roots:
        atom["root"] = [["1", []]]  # Not the square of the wave.
    assert _problems(data)


def test_checker_needs_the_genuine_endpoint_wave_for_the_closed_form() -> None:
    data = _written(_CLOSED)
    statement = data["statements"][0]
    for n, atom in enumerate(statement["atoms"]):
        if "integral" in atom:
            first = atom["integral"]["at_from"][0][1]
            statement["atoms"] = [
                a for a in statement["atoms"][:n] if not ("sin" in a and a["sin"] == first)
            ] + statement["atoms"][n:]
            break
    assert _problems(data)


def _window_step(data: dict[str, Any]) -> list[Any]:
    """The window step of a certificate."""
    for statement in data["statements"]:
        for proof in statement["proofs"]:
            for step in proof:
                if step and step[0] == "window":
                    return cast(list[Any], step)
    raise AssertionError("no window step was written")


def test_checker_refuses_a_window_step_with_swapped_atoms() -> None:
    data = _written(_BOUND)
    step = _window_step(data)
    step[1], step[2] = step[2], step[1]
    assert _problems(data)


def test_checker_refuses_a_window_step_whose_orders_are_other_facts() -> None:
    data = _written(_BOUND)
    step = _window_step(data)
    step[3], step[4] = step[4], step[3]
    assert "not the order of these ends" in _problems(data)


def test_checker_refuses_windows_of_different_integrands() -> None:
    data = _written(_BOUND)
    for _, _, one in _integrals(data):
        if one["opaque"]:
            one["factor"] = [["2", []]]
            one["of"] = [["2", p[1]] for p in one["of"]]
    assert "different integrands" in _problems(data)


def test_checker_only_takes_a_factor_that_is_never_below_zero() -> None:
    data = _written(_BOUND)
    [statement] = data["statements"]
    atoms = certificates.atom_reader._read_atoms(statement["atoms"])
    sine_atom = next(i for i, a in enumerate(atoms) if a.kind == "sin")
    cosine_atom = next(i for i, a in enumerate(atoms) if a.kind == "cos")
    unknown_atom = next(i for i, a in enumerate(atoms) if a.kind == "unknown")
    one = Fraction(1)
    cases: dict[str, tuple[Poly, bool]] = {
        "1": ({(): one}, True),
        "3 cos^2": ({((cosine_atom, 2),): 3 * one}, True),
        "cos^2 sin^2": ({((cosine_atom, 2), (sine_atom, 2)): one}, True),
        "cos": ({((cosine_atom, 1),): one}, False),
        "cos^3": ({((cosine_atom, 3),): one}, False),
        "-cos^2": ({((cosine_atom, 2),): -one}, False),
        "x^2": ({((unknown_atom, 2),): one}, False),
        "x": ({((unknown_atom, 1),): one}, False),
    }
    for name, (factor, ok) in cases.items():
        assert certificates.wave_integrals._nonnegative_factor(atoms, factor) is ok, name


def test_checker_refuses_a_closed_form_when_a_constant_makes_the_antiderivative_jump() -> None:
    # F + 1 changes at the same integrand, but |sin| * R is then not continuous at the zeros.
    data = _written(_CLOSED)
    _, _, one = _integrals(data)[0]
    jumped = [
        [str(Fraction(n) + (1 if not powers else 0)), powers] for n, powers in one["antiderivative"]
    ]
    assert jumped != one["antiderivative"]
    one["antiderivative"] = jumped
    assert "not zero where the wave is" in _problems(data)


def test_checker_refuses_a_split_integral_that_runs_backwards() -> None:
    data = _written(_SPLIT)
    _, _, one = _integrals(data)[0]
    one["at_from"], one["at_to"] = one["at_to"], one["at_from"]
    assert "lower end" in _problems(data)


def test_checker_divides_an_antiderivative_by_the_wave_only_where_it_is_zero_there() -> None:
    [statement] = _written(_CLOSED)["statements"]
    atoms = certificates.atom_reader._read_atoms(statement["atoms"])
    by = next(i for i, a in enumerate(atoms) if a.kind == "unknown" and a.name == "t")
    sine_atom = next(i for i, a in enumerate(atoms) if a.kind == "sin" and a.of == _atom(by))
    cosine_atom = next(i for i, a in enumerate(atoms) if a.kind == "cos" and a.of == _atom(by))
    s: Poly = {((sine_atom, 1),): Fraction(1)}
    c: Poly = {((cosine_atom, 1),): Fraction(1)}
    one: Poly = {(): Fraction(1)}

    def part(top: Any, kind: str) -> Any:
        return certificates.wave_integrals._vanishing_part(atoms, top, by, kind)

    times, add = certificates.polynomials._times, certificates.polynomials._add
    # The sine: s^2 = 1 - c^2 is s * s, s c is s * c, and s is s * 1. A constant or a cosine is not.
    assert part(times(s, s), "sin") == s
    assert part(add(one, times(c, c), -1), "sin") == s
    assert part(times(s, c), "sin") == c
    assert part(s, "sin") == one
    assert part(one, "sin") is None
    assert part(c, "sin") is None
    assert part(add(times(s, s), one), "sin") is None
    # The cosine: each term has a cosine to take out.
    assert part(c, "cos") == one
    assert part(times(c, s), "cos") == s
    assert part(s, "cos") is None
    assert part(add(c, one), "cos") is None
    assert part(times(s, s), "cos") is None


def _atom(number: int) -> Any:
    return {((number, 1),): Fraction(1)}
