"""Numbers that a motion defines, by their value, in the rates of `goes` (ADR 137).

`flight` is the free flight of a ball thrown up at u1 from the height h1, until it is down:
`flight.s(w, h)` is how long a throw at w from h is in the air. The sum z gathers that time as w
grows, so it never falls, for the rest of the motion's life: a way of `goes` shows it by the
`lasts` of ADR 120, with what `ends` says at the state. Each way to break it is a refusal of the
second checker here, on a file that was written and then changed, with its exact message, and of
the prover where a program can say it.
"""

import copy
from typing import Any

import pytest
from test_defined_numbers_in_claims import (
    Data,
    alone,
    atom,
    forged,
    number_of,
    other_part,
    problem,
    said,
    written,
)

# The programs are proved once, in one process, for all the tests that change what they wrote.
pytestmark = pytest.mark.xdist_group("defined_numbers_in_goes_rates")

FLIGHT = """
y, v, s = (unknown(n) for n in ("y", "v", "s"))
u1, h1, h = unknown("u1"), unknown("h1"), unknown("h")
w, z, w0, z0, C = (unknown(n) for n in ("w", "z", "w0", "z0", "C"))
flight = follow(
    "flight",
    [(y, v), (v, -1), (s, 1)],
    of=[u1, h1],
    start=[(y, h1), (v, u1), (s, 0)],
    clock=s,
    until=-y >= 0,
)
falls = flight.motion
kept = [
    s >= 0,
    v - u1 + s >= 0,
    u1 - s - v >= 0,
    y - h1 - u1 * s + s**2 / 2 >= 0,
    h1 + u1 * s - s**2 / 2 - y >= 0,
]


@theorem
def it_keeps_its_speed_and_height():
    return lasts(falls, always=[], never_falls=kept)


@theorem
def where_it_lands():
    with given(u1 >= 0, h1 > 0):
        return joined(
            [it_keeps_its_speed_and_height],
            falls,
            once=[s**2 - 2 * u1 * s - 2 * h1 == 0, v - u1 + s == 0, -v > 0],
            start=flight.starts(),
            first=-y >= 0,
        )


@theorem
def it_is_down_in_time():
    late = 2 * u1 + h1 + 1
    with given(u1 >= 0, h1 > 0):
        return lasts_for(
            late,
            falls,
            clock=s,
            box=[(y, -(late**2), h1 + u1 * late), (v, u1 - late, u1)],
            always=[],
            never_falls=kept,
            at_end=[-y >= 0],
        )


rates = [(w, 1), (z, flight.end(s)(w, h))]
down = ends(flight, at=[w, h], first=where_it_lands, goes=it_is_down_in_time)
start = [w == w0, z == z0]
up = ending("the sum never falls", says(always=[z >= 0]))
"""

SUM = """
@theorem
def the_time_in_the_air_adds_up():
    with given(h > 0):
        return lasts(rates, always=[], never_falls=[w >= 0, z >= 0], using=[down])


@theorem
def the_sum_never_falls():
    with given(h > 0, w0 >= 0, z0 >= 0):
        return goes(rates, start, [up], by=answers(up, [the_time_in_the_air_adds_up]))


@theorem
def the_sum_never_falls_stated():
    with given(h > 0, w0 >= 0, z0 >= 0):
        with stated("the sum of the times in the air never falls"):
            return goes(rates, start, [up])


@theorem
def from_far():
    with given(h > 0, w0 >= 0, z0 >= 0, z0 - 1 >= 0):
        return goes(rates, start, [up], by=answers(up, [the_time_in_the_air_adds_up]))


@theorem
def from_near():
    with given(h > 0, w0 >= 0, z0 >= 0, z0 - 1 < 0):
        return goes(rates, start, [up], by=answers(up, [the_time_in_the_air_adds_up]))


@theorem
def split_on_the_start():
    with given(h > 0, w0 >= 0, z0 >= 0):
        return goes(rates, start, [up], by=either_fixed(z0 - 1 >= 0, from_far, from_near))


held = says(always=[w >= 0])
dips_so = says(once=[w < 0])
dips = ending("w dips below zero", says(once=[w < 0]))


@theorem
def as_long_as_w_is_not_below_zero():
    with given(h > 0):
        return lasts(rates, always=[], never_falls=[z >= 0], throughout=[w >= 0], using=[down])


@theorem
def when_w_is_held():
    with given(h > 0, z0 >= 0):
        because = [held, as_long_as_w_is_not_below_zero]
        return goes(rates, start, [up], assuming=[held], by=answers(up, because))


@theorem
def when_w_dips():
    with given(h > 0, z0 >= 0):
        return goes(rates, start, [dips], assuming=[dips_so], by=answers(dips, [dips_so]))


@theorem
def either_way():
    with given(h > 0, z0 >= 0):
        return goes(rates, start, [up, dips], by=either(w >= 0, when_w_is_held, when_w_dips))


past_one = ending("past one the sum is not below zero", says(so=[z >= 0], when=[w - 1 >= 0]))


@theorem
def when_past_one():
    with given(h > 0, w0 >= 0, z0 >= 0):
        return goes(rates, start, [past_one], by=answers(past_one, [the_time_in_the_air_adds_up]))


@theorem
def only_fractions():
    with given(h > 0, w0 >= 0, z0 >= 0):
        with stated("the sum never falls, for fractions"):
            return goes(rates, start, [up], exact=True)


twice = ending(
    "the sum is not below zero when w passes one and two",
    says(first=w - 1 >= 0, once=[z >= 0], then=[moment(first=w - 2 >= 0, once=[z >= 0])]),
)


@theorem
def at_two_moments():
    with given(h > 0, w0 >= 0, z0 >= 0, 1 - w0 > 0):
        lemma = [the_time_in_the_air_adds_up]
        return goes(rates, start, [twice], by=answers(twice, [lemma, lemma, []]))


comes = says(once=[w - 3 >= 0], sure=True)


@theorem
def when_w_reaches_three_surely():
    with given(h > 0, w0 >= 0, z0 >= 0):
        because = answers(up, [the_time_in_the_air_adds_up])
        return goes(rates, start, [up], assuming=[comes], by=because)


grows = ending("the sum grows at most as a bound", says(always=[z - z0 - C * (w - w0) <= 0]))


@theorem
def one_bound_for_every_height():
    with given(h > 0, w0 >= 0, z0 >= 0, C > 0):
        with stated("one bound for every height"):
            return same_for_all([C], of=[h], show=lambda: goes(rates, start, [grows]))
"""

DEFINITION = [
    "motion flight of (u1, h1): y changes at the rate v, v changes at the rate -1, s changes at "
    "the rate 1 (its clock); at first: y - h1 == 0 and v - u1 == 0 and s == 0; it ends at the "
    "first moment at which -y >= 0",
    "flight.y, flight.v, flight.s of (u1, h1) are y, v, s at that moment; each has a value only "
    "where -y is below 0 at the start, the motion goes on until that moment, and the rate of -y "
    "is above 0 then",
]

THE_SUM = [
    *DEFINITION,
    "w changes at the rate 1",
    "z changes at the rate flight.s(w, h)",
    "h, w0, z0 never change",
    "given: h > 0 and w0 >= 0 and z0 >= 0",
    "at first: w - w0 == 0 and z - z0 == 0",
    "for each motion from such a start, it goes one of these ways, which is then true of it:",
    "the way 'the sum never falls' says that all of this is so",
    "from the start on: z >= 0",
]


@pytest.fixture(scope="module")
def summed() -> Data:
    return written(FLIGHT + SUM)


def test_a_way_of_goes_takes_such_a_number_in_its_rates(summed: Data) -> None:
    """The way is shown by a `joined` with the same rates, which ADR 120 takes, and the words are
    those of any `goes`: the definition first, then the rate as its atom."""
    assert said(summed)["the_sum_never_falls"] == THE_SUM


def test_a_stated_goal_prints_the_same_words(summed: Data) -> None:
    from totum import certificates

    checked = certificates.check(summed)
    [lines] = [
        lines for name, [lines], _ in checked.resting if name == "the_sum_never_falls_stated"
    ]
    assert lines == THE_SUM


def test_the_splits_take_such_a_number_in_their_rates(summed: Data) -> None:
    """Each side is matched to these rates by the key of the whole definition."""
    shown = said(summed)
    assert shown["split_on_the_start"] == THE_SUM
    assert shown["either_way"][-4:] == [
        "the way 'the sum never falls' says that all of this is so",
        "from the start on: z >= 0",
        "the way 'w dips below zero' says that all of this is so",
        "at the start or later, unless the motion ends first: -w > 0",
    ]


def test_a_way_takes_an_assumption_beside_such_a_rate(summed: Data) -> None:
    """The joined of the way takes the assumption by an `assumed` link, as a fact of the same
    motion, which obeys the same rates."""
    statement = summed["statements"][number_of(summed, "when_w_is_held")]
    [part] = statement["by"]["says"]
    assert any("assumed" in link for link in part["links"] if isinstance(link, dict))
    assert said(summed)["when_w_is_held"][-6:] == [
        "for each motion from such a start that goes as follows:",
        "assumed: all of this is so",
        "from the start on: w >= 0",
        "each such motion goes one of these ways, which is then true of it:",
        "the way 'the sum never falls' says that all of this is so",
        "from the start on: z >= 0",
    ]


def test_a_way_says_so_at_the_moments_of_when_beside_such_a_rate(summed: Data) -> None:
    assert said(summed)["when_past_one"][-1] == (
        "from the start on, at each moment at which w - 1 >= 0: z >= 0"
    )


def test_exact_fixed_numbers_and_numbers_the_same_for_all_take_it(summed: Data) -> None:
    from totum import certificates

    resting = {name: lines for name, [lines], _ in certificates.check(summed).resting}
    assert (
        "h, w0, z0 are exact numbers, fractions such as 3/7, and never change"
        in resting["only_fractions"]
    )
    assert (
        "there is a number C, made of h alone, with which C > 0, and all that follows is so"
        in resting["one_bound_for_every_height"]
    )
    assert "z changes at the rate flight.s(w, h)" in resting["one_bound_for_every_height"]


def follow_at(statement: Data, unknown: int, *members: list[Any]) -> int:
    """A new atom of the definition's unknown at these arguments, at the end of the atoms."""
    statement["atoms"].append({"follow": [0, unknown, list(members), None]})
    return len(statement["atoms"]) - 1


def rate_of_z(statement: Data, formula: list[Any]) -> None:
    [entry] = [one for one in statement["rates"] if one[0] == atom(statement, "z")]
    entry[1] = formula


def the_number(statement: Data) -> int:
    [found] = [n for n, one in enumerate(statement["atoms"]) if "follow" in one]
    return found


def another_motion(statement: Data, data: Data) -> None:
    statement["follows"][0]["rates"][1] = [["-2", []]]


def in_what_is_given(statement: Data, data: Data) -> None:
    kind, of = statement["given"][0]
    statement["given"][0] = [kind, [*of, *alone(the_number(statement))]]


def in_the_first_moment_of_a_way(statement: Data, data: Data) -> None:
    [part] = statement["ways"][0]["says"]
    part.update(goal=part.pop("always"), always=[], first=[">=", alone(the_number(statement))])


def at_a_wave_of_the_state(statement: Data, data: Data) -> None:
    statement["atoms"].append({"sin": alone(atom(statement, "w"))})
    wave = len(statement["atoms"]) - 1
    rate_of_z(statement, alone(follow_at(statement, 2, alone(wave), alone(atom(statement, "h")))))


def at_another_such_number(statement: Data, data: Data) -> None:
    inner = alone(the_number(statement))
    rate_of_z(statement, alone(follow_at(statement, 2, inner, alone(atom(statement, "h")))))


ARGUMENTS = (
    "in the rates of goes, a number that a motion defines is at arguments that are polynomials in "
    "plain unknowns, moving or fixed, so far: make any other argument, such as a root, pi or a "
    "whole number, a plain unknown of its own, with its rate or what is given of it"
)


@pytest.mark.parametrize(
    ("change", "message"),
    [
        (
            another_motion,
            "a number that a motion defines may stand only for the same number of the same "
            "motion, as written",
        ),
        (
            in_what_is_given,
            "what is given speaks of no number that a motion defines: say it in the claim",
        ),
        (in_the_first_moment_of_a_way, other_part("goes")),
        (at_a_wave_of_the_state, ARGUMENTS),
        (at_another_such_number, ARGUMENTS),
    ],
    ids=["another definition", "given", "first", "a wave", "a number of a definition"],
)
def test_the_second_checker_refuses_such_a_number_where_goes_takes_none(
    summed: Data, change: Any, message: str
) -> None:
    assert forged(summed, "the_sum_never_falls", change) == message


def the_height_reached(statement: Data, data: Data) -> None:
    for one in statement["atoms"]:
        if "follow" in one:
            one["follow"][1] = 0


def no_rate(statement: Data, data: Data) -> None:
    rate_of_z(statement, [])


@pytest.mark.parametrize(
    "change", [another_motion, the_height_reached, no_rate], ids=["definition", "unknown", "rate"]
)
def test_a_side_of_a_split_is_about_these_rates_alone(summed: Data, change: Any) -> None:
    assert forged(summed, "split_on_the_start", change) == "a side is about another motion"


def test_the_prover_refuses_such_a_number_at_arguments_that_are_not_polynomials() -> None:
    program = (
        FLIGHT
        + """
@theorem
def at_a_wave():
    with given(h > 0, w0 >= 0, z0 >= 0):
        with stated("at a wave"):
            return goes([(w, 1), (z, flight.end(s)(sin(w), h))], start, [up])
"""
    )
    assert problem(program) == ARGUMENTS


def test_a_polynomial_of_the_state_is_an_argument(summed: Data) -> None:
    program = (
        FLIGHT
        + """
@theorem
def at_a_square():
    with given(h > 0, w0 >= 0, z0 >= 0):
        with stated("at a square"):
            return goes([(w, 1), (z, flight.end(s)(w**2 + 1, h))], start, [up])
"""
    )
    from totum import certificates

    resting = certificates.check(written(program)).resting
    [lines] = [lines for name, [lines], _ in resting if name == "at_a_square"]
    assert "z changes at the rate flight.s(w**2 + 1, h)" in lines


QUESTION = """
@theorem
def does_the_sum_stay_up():
    with given(h > 0, w0 >= 0, z0 >= 0):
        with stated("whether the sum never falls"):
            return whether(lambda by: goes(rates, start, [up], by=by))
"""

IN_NO_RATE = (
    "in a question, a number that a motion defines is in no rate, so far: the answer no needs a "
    "lasts_for, which takes none"
)


def test_a_question_asks_of_no_such_number_in_its_rates() -> None:
    """The side no needs a `lasts_for` with the same rates, which takes no such number: so the
    question could be answered only yes. A number in a way of what it asks is taken (ADR 132)."""
    assert problem(FLIGHT + QUESTION) == IN_NO_RATE


def test_the_second_checker_refuses_a_question_with_such_a_rate() -> None:
    from test_questions_about_motions import FLIGHT as ASKING
    from test_questions_about_motions import FLIGHT_ASKED

    data = written(ASKING + FLIGHT_ASKED)

    def change(question: Data, data: Data) -> None:
        asked = question["asked"]
        [entry] = [one for one in asked["rates"] if one[0] == atom(question, "z")]
        entry[1] = alone(the_number(question))

    name = "does_the_sum_stay_below_the_flight_time"
    data = copy.deepcopy(data)
    from totum import certificates

    change(data["statements"][number_of(data, name)], data)
    problems = certificates.check(data).problems
    assert problems == [f"{name}: {IN_NO_RATE}"]


@pytest.mark.parametrize(
    ("ask", "message"),
    [
        (
            "same_for_all([C], of=[w0], show=lambda: goes([(w, 1), (z, flight.end(s)(w, C))], "
            "start, [up]))",
            "a number that a motion defines, in what is taken for true of the motion, is at a "
            "number or a field that is chosen: a bad choice would leave it no value, and the "
            "statement would say nothing. Say it in what is shown",
        ),
        (
            "goes(tangent([(w, 1), (z, flight.end(s)(w0, h))], along=[(w, a), (z, b)], "
            "direction=[1, 0]), start, [up])",
            "a derivative in the start needs rates made of sums, products, roots, one over, "
            "waves, e, logs, atan, erf, Gamma of what never changes, whole numbers, and fields",
        ),
    ],
    ids=["a chosen number in its arguments", "a derivative in the start"],
)
def test_the_prover_refuses_what_goes_still_takes_none_of(ask: str, message: str) -> None:
    program = (
        FLIGHT
        + f"""
a, b = unknown("a"), unknown("b")


@theorem
def refused():
    with given(h > 0, w0 >= 0, z0 >= 0, C > 0):
        with stated("refused"):
            return {ask}
"""
    )
    assert problem(program) == message


def test_moments_one_after_another_and_a_moment_assumed_to_come_beside_such_a_rate(
    summed: Data,
) -> None:
    """A way with `then=` moments, and an assumption with `sure=True`, are shown and checked as
    with any rate: each moment's formula holds no such number, and the assumption only narrows
    the motions spoken of."""
    shown = said(summed)
    assert shown["at_two_moments"][-2:] == [
        "if at some moment, at the start or later, w - 1 >= 0, then at the first such moment: "
        "z >= 0",
        "then, if at some moment, at that one or later, w - 2 >= 0, then at the first such moment: "
        "z >= 0",
    ]
    assert shown["when_w_reaches_three_surely"][-6:-3] == [
        "for each motion from such a start that goes as follows:",
        "assumed: all of this is so",
        "the motion gets to a moment, at the start or later, at which: w - 3 >= 0",
    ]


def at_a_root_of_the_state(statement: Data, data: Data) -> None:
    root = new_atom(statement, {"root": alone(atom(statement, "w"))})
    rate_of_z(statement, alone(follow_at(statement, 2, alone(root), alone(atom(statement, "h")))))


def at_one_over_the_state(statement: Data, data: Data) -> None:
    over = new_atom(statement, {"inverse": alone(atom(statement, "w"))})
    rate_of_z(statement, alone(follow_at(statement, 2, alone(over), alone(atom(statement, "h")))))


def at_pi(statement: Data, data: Data) -> None:
    angle = new_atom(statement, {"pi": []})
    rate_of_z(statement, alone(follow_at(statement, 2, alone(angle), alone(atom(statement, "h")))))


def at_a_whole_number(statement: Data, data: Data) -> None:
    whole = new_atom(statement, {"whole": "N"})
    statement["fixed"].append(whole)
    rate_of_z(statement, alone(follow_at(statement, 2, alone(whole), alone(atom(statement, "h")))))


def new_atom(statement: Data, entry: Data) -> int:
    statement["atoms"].append(entry)
    return len(statement["atoms"]) - 1


@pytest.mark.parametrize(
    "change",
    [at_a_root_of_the_state, at_one_over_the_state, at_pi, at_a_whole_number],
    ids=["a root", "one over", "pi", "a whole number"],
)
def test_other_kinds_of_argument_are_refused_in_the_same_words(summed: Data, change: Any) -> None:
    assert forged(summed, "the_sum_never_falls_stated", change) == ARGUMENTS


def twice_w_into_the_lemma(statement: Data, data: Data) -> None:
    [part] = statement["by"]["says"]
    part["links"][0]["into"][0] = [["2", [[atom(statement, "w"), 1]]]]


def w_for_the_height_of_the_lemma(statement: Data, data: Data) -> None:
    [part] = statement["by"]["says"]
    part["links"][0]["into"][7] = alone(atom(statement, "w"))


@pytest.mark.parametrize(
    "change", [twice_w_into_the_lemma, w_for_the_height_of_the_lemma], ids=["2w for w", "w for h"]
)
def test_a_link_that_puts_other_arguments_into_such_a_number_is_refused(
    summed: Data, change: Any
) -> None:
    """`Placed`: in the lemma's rate, the number stands only for the same number at the
    arguments put in, which are not this rate's (ADR 120)."""
    assert forged(summed, "the_sum_never_falls", change) == (
        "a number that a motion defines is put in at other arguments"
    )


def at_the_chosen_number(statement: Data, data: Data) -> None:
    inner = statement["inner"]
    chosen = follow_at(statement, 2, alone(atom(statement, "w")), alone(atom(statement, "C")))
    [entry] = [one for one in inner["rates"] if one[0] == atom(statement, "z")]
    entry[1] = alone(chosen)


def test_the_second_checker_keeps_a_chosen_number_out_of_such_a_rate(summed: Data) -> None:
    """ADR 126's rule 2, on the open path of `same_for_all`: a choice of C at which the number has
    no value would leave no motion."""
    assert forged(summed, "one_bound_for_every_height", at_the_chosen_number) == (
        "a number that a motion defines, in what is taken for true of the motion, is at a number "
        "or a field that is chosen: a bad choice would leave it no value, and the statement would "
        "say nothing. Say it in what is shown"
    )


# Derivatives in the start take no such rate, and no rate takes a derivative of such a number:
# the first would need it to be C^K, the second is a motion of order 2.
MOVED = """
a, b = unknown("a"), unknown("b")
below = ending("it stays below the time in the air", says(always=[flight.end(s)(w, h) - z >= 0]))


@theorem
def with_a_derivative_in_the_start():
    with given(h > 0, w0 >= 0, z0 >= 0):
        with stated("with a derivative in the start"):
            moved = tangent([(w, 1), (z, 0)], along=[(w, a), (z, b)], direction=[1, 0])
            return goes(moved, start, [below])
"""


@pytest.fixture(scope="module")
def moved() -> Data:
    return written(FLIGHT + MOVED)


NOT_SMOOTH = (
    "a derivative in the start needs rates made of sums, products, roots, one over, waves, e, "
    "logs, atan, erf, Gamma of what never changes, whole numbers, and fields"
)


@pytest.mark.parametrize("fixed", [False, True], ids=["at the state", "at fixed numbers"])
def test_the_second_checker_refuses_such_a_rate_beside_a_derivative_in_the_start(
    moved: Data, fixed: bool
) -> None:
    def change(statement: Data, data: Data) -> None:
        first = alone(atom(statement, "w0" if fixed else "w"))
        rate_of_z(statement, alone(follow_at(statement, 2, first, alone(atom(statement, "h")))))

    assert forged(moved, "with_a_derivative_in_the_start", change) == NOT_SMOOTH


ALONG = """
dy, dv = unknown("dy"), unknown("dv")
thrown = follow(
    "thrown",
    [(y, v), (v, -1), (s, 1)],
    of=[u1, h1],
    start=[(y, h1), (v, u1), (s, 0)],
    clock=s,
    until=-y >= 0,
    along=[(u1, [(y, dy), (v, dv)])],
)


@theorem
def at_the_time_in_the_air():
    with given(h > 0, w0 >= 0, z0 >= 0):
        with stated("at the time in the air"):
            return goes([(w, 1), (z, thrown.end(s)(w, h))], start, [up])
"""

ORDER_2 = (
    "a derivative of a number that a motion defines is in no rate: it needs a motion of order 2, "
    "so far"
)


def test_no_rate_of_goes_takes_a_derivative_of_such_a_number() -> None:
    """In the prover, and in the second checker on a file whose number became its derivative."""
    prover = FLIGHT + ALONG.replace("thrown.end(s)(w, h)", "thrown.end(s, by=u1)(w, h)")
    assert problem(prover) == ORDER_2
    data = written(FLIGHT + ALONG)

    def derivative(statement: Data, data: Data) -> None:
        statement["atoms"][the_number(statement)]["follow"][3] = 0

    assert forged(data, "at_the_time_in_the_air", derivative) == ORDER_2


def changed(program: str, *edits: tuple[str, str]) -> str:
    """The program with each part replaced, every one of which it holds."""
    for old, new in edits:
        assert old in program, old
        program = program.replace(old, new)
    return program


# `q` gathers the speed that the throw has lost, named inside the motion (ADR 136): it is s**2 / 2.
RESTING = "example=[y == 1, v == 0, s == 0, q == 0, u1 == 0, h1 == 1]"
NAMED = (
    changed(
        FLIGHT,
        (
            'y, v, s = (unknown(n) for n in ("y", "v", "s"))',
            'y, v, s, q = (unknown(n) for n in ("y", "v", "s", "q"))',
        ),
        ("[(y, v), (v, -1), (s, 1)],", '[(y, v), (v, -1), (s, 1), (q, let("lost", u1 - v))],'),
        ("start=[(y, h1), (v, u1), (s, 0)],", "start=[(y, h1), (v, u1), (s, 0), (q, 0)],"),
        (
            "s**2 / 2 - y >= 0,\n]",
            "s**2 / 2 - y >= 0,\n    q - s**2 / 2 >= 0,\n    s**2 / 2 - q >= 0,\n]",
        ),
        ("never_falls=kept)", f"never_falls=kept, {RESTING})"),
        ("(v, u1 - late, u1)],", f"(v, u1 - late, u1), (q, -1, late**2)],\n            {RESTING},"),
    )
    + SUM.split("\n\n@theorem\ndef the_sum_never_falls_stated")[0]
)
"""The sum of the times in the air, of a motion with a name in its block."""

NAMED_SUM = [
    "motion flight of (u1, h1): y changes at the rate v, v changes at the rate -1, s changes at "
    "the rate 1 (its clock), q changes at the rate lost; at first: y - h1 == 0 and -lost == 0 and "
    "s == 0 and q == 0; it ends at the first moment at which -y >= 0",
    "each name stands for its formula at each moment of motion flight, in each line of that motion",
    "lost stands for -v + u1",
    "flight.y, flight.v, flight.s, flight.q of (u1, h1) are y, v, s, q at that moment; each has a "
    "value only where -y is below 0 at the start, the motion goes on until that moment, and the "
    "rate of -y is above 0 then",
    *THE_SUM[len(DEFINITION) :],
]


def test_a_name_inside_a_definition_in_the_rates_of_goes() -> None:
    """A name of the motion's own unknown and argument prints in the motion's block, ahead of the
    rates of `goes` that hold its number, and is read by no rule: deleted, the file is that of the
    program with the formula written out. A file that moves the name out of the block, with an
    unknown of `goes`, fixed or moving, in its formula, is refused."""
    from test_names_inside_a_definition import unnamed, without_names

    data = written(NAMED)
    assert said(data)["the_sum_never_falls"] == NAMED_SUM
    assert without_names(data) == written(unnamed(NAMED))
    for outside in ("h", "w"):

        def with_it(statement: Data, _: Data, outside: str = outside) -> None:
            [(_, formula)] = statement["let"]
            formula.extend(alone(atom(statement, outside)))

        assert forged(data, "the_sum_never_falls", with_it) == (
            f"the name 'lost' stands for a formula of v, u1, of motion flight, and of {outside}, "
            "outside it; name each part where it is"
        )


FIELD_REST = """
q = unknown("q")
D = field("D", "1", of=[q], order=1)


@theorem
def with_a_rest_beside_the_mean():
    with given(h > 0, w0 >= 0, z0 >= 0):
        with everywhere([D(q) ** 2 <= 1], at=[q], example=[(D, 0)]):
            with stated("with a rest beside the time in the air"):
                return goes([(w, 1), (z, flight.end(s)(w, h) + D(w))], start, [up])
"""


def test_a_field_rest_beside_such_a_number_in_one_rate() -> None:
    """The form of an averaged motion: a mean, and any rest of a bounded size (ADR 122)."""
    from totum import certificates

    resting = certificates.check(written(FLIGHT + FIELD_REST)).resting
    [lines] = [lines for name, [lines], _ in resting if name == "with_a_rest_beside_the_mean"]
    assert "at every point q: -D(q)**2 + 1 >= 0" in lines
    assert "z changes at the rate flight.s(w, h) + D(w)" in lines


def test_a_field_is_no_argument_of_such_a_number() -> None:
    assert problem(
        FLIGHT + FIELD_REST.replace("flight.end(s)(w, h) + D(w)", "flight.end(s)(D(w), h)")
    ) == (ARGUMENTS)
