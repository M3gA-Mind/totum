"""Theorems that are put together, and the joins that have to be refused."""

from collections.abc import Sequence
from textwrap import dedent, indent

import pytest

from totum import certificates
from totum.checking.checker import Result, check
from totum.errors import ChemError
from totum.motions import joins
from totum.prover import Claim, Placed
from totum.prover.witness.book import Book

HEAD = """
from totum import *
x, v, a = unknown("x", "m"), unknown("v", "m/s"), unknown("a", "m s^-2")
k = unknown("k", "m/s", above=0)
far = unknown("far", "m")
t = unknown("t", "s")
zero = quantity("0 m")
MOTION = [(x, v), (v, a)]

@theorem
def stays_fast():
    return lasts(MOTION, always=[], never_falls=[v >= k], throughout=[a >= 0 * a])

@theorem
def gets_there():
    return happens(x >= far, MOTION, counts_down=far - x, by=k, throughout=[v >= k])
"""


def run(body: str, head: str = HEAD) -> Result:
    return check(dedent(head) + dedent(body), "joins.totum.py")


def join(arguments: str, around: str = "") -> Result:
    """Check a theorem that is one call of `joined`, perhaps inside a `with` line."""
    call = f"return joined({arguments})"
    inside = f"{around}\n    {call}" if around else call
    return run("\n@theorem\ndef whole():\n" + indent(inside, "    ") + "\n")


def why(result: Result) -> str:
    assert result.problems, "it was accepted"
    return result.problems[0].message


NEEDED = "start=[v >= k], throughout=[a >= 0 * a]"


def test_one_theorem_gives_what_the_next_one_assumes() -> None:
    result = join(f"[stays_fast, gets_there], MOTION, once=[x >= far], always=[v >= k], {NEEDED}")
    assert result.ok, result.problems
    assert result.theorems[-1].evidence.assumed == [
        "at the start: 'v - k >= 0'",
        "at every moment: 'a >= 0'",
        "taken as fixed, having no rate: far, k",
        "the motion goes on until: 'x - far >= 0'",
    ]


def test_the_order_matters() -> None:
    result = join(f"[gets_there, stays_fast], MOTION, once=[x >= far], {NEEDED}")
    assert "'gets_there' does not fit here: cannot show 'v - k >= 0' here" in why(result)
    assert "taken for true at every moment" in why(result)


def test_a_start_that_is_not_stated_is_refused() -> None:
    result = join("[stays_fast], MOTION, always=[v >= k], throughout=[a >= 0 * a]")
    assert "has to be true when that begins" in why(result)


def test_what_is_true_at_the_start_is_not_true_at_every_moment() -> None:
    assert "cannot show" in why(join("[gets_there], MOTION, once=[x >= far], start=[v >= k]"))
    assert "cannot show" in why(join("[], MOTION, always=[v >= k], start=[v >= k]"))


def test_what_was_true_before_a_moment_is_forgotten_after_it() -> None:
    both = "[stays_fast, gets_there], MOTION, start=[v >= k, x <= zero], throughout=[a >= 0 * a]"
    assert join(f"{both}, once=[x >= far]").ok
    assert "to be shown" in why(join(f"{both}, once=[x <= zero]"))


def test_a_goal_that_is_met_need_not_stay_met() -> None:
    result = join(f"[stays_fast, gets_there], MOTION, always=[x >= far], {NEEDED}")
    assert "cannot show 'x - far >= 0' here" in why(result)


def test_another_motion_is_refused() -> None:
    result = join(f"[stays_fast], [(x, v), (v, -a)], always=[v >= k], {NEEDED}")
    assert "v changes at that rate there" in why(result)
    result = join(f"[stays_fast], [(x, v)], always=[v >= k], {NEEDED}")
    assert "v changes at that rate there" in why(result)


def test_what_a_theorem_takes_as_fixed_has_to_be_fixed() -> None:
    moving = "[*MOTION, (far, unknown('far rate', 'm/s'))]"
    result = join(f"[gets_there], {moving}, once=[x >= far], throughout=[v >= k]")
    assert "far is taken as fixed there" in why(result)
    moving = "[*MOTION, (k, unknown('k rate', 'm s^-2'))]"
    result = join(f"[stays_fast], {moving}, always=[v >= k], {NEEDED}")
    assert "k is above a bound there" in why(result)


def test_what_a_theorem_was_given_has_to_be_true_at_every_moment() -> None:
    body = """
    b = unknown("b", "m")
    @theorem
    def small():
        with given(b > zero):
            return lasts(MOTION, always=[], never_falls=[x >= -b], throughout=[v >= 0 * v])
    @theorem
    def whole():
        {around}
            return joined([small], MOTION, always=[x >= -b], start=[{start}x >= -b],
                          throughout=[v >= 0 * v])
    """
    assert run(body.format(around="with given(b > zero):", start="")).ok
    assert "it was given" in why(run(body.format(around="if True:", start="b > zero, ")))


def test_formulas_go_in_for_unknowns() -> None:
    body = """
    y, w = unknown("y", "m"), unknown("w", "m/s")
    @theorem
    def grows():
        return lasts([(y, w)], always=[], never_falls=[y >= zero], throughout=[w >= 0 * w])
    @theorem
    def whole():
        return joined([grows.where([(y, {y}), (w, {w})])], MOTION,
                      always=[2 * x >= far], start=[2 * x >= far], throughout=[v >= 0 * v])
    """
    assert run(body.format(y="2 * x - far", w="2 * v")).ok
    assert "y changes at that rate there" in why(run(body.format(y="2 * x - far", w="3 * v")))
    # The unknown `far` is now in a formula that is followed, and so it is listed.
    evidence = run(body.format(y="2 * x - far", w="2 * v")).theorems[-1].evidence
    assert "taken as fixed, having no rate: far" in evidence.assumed


def test_a_formula_that_never_changes_can_stand_for_a_fixed_number() -> None:
    body = """
    pull, total = unknown("pull", "s^-2", above=0), unknown("total", "m^2 s^-2")
    swing = [(x, v), (v, -pull * x), (t, exact(1))]
    @theorem
    def grows():
        return lasts([(t, exact(1))], always=[], never_falls=[total * t >= 0 * total * t],
                     throughout=[total >= 0 * total])
    @theorem
    def whole():
        energy = v**2 + {share} * pull * x**2
        return joined([grows.where([(total, energy)])], swing,
                      always=[energy * t >= 0 * energy * t], start=[t == quantity("0 s")],
                      example=[t == quantity("0 s")])
    """
    good = run(body.format(share=1))
    assert good.ok, good.problems
    assert "total is taken as fixed there" in why(run(body.format(share=2)))


def test_a_bound_on_an_unknown_goes_with_it() -> None:
    body = """
    p = unknown("p", above=0)
    @theorem
    def above():
        return show(1 / p + p >= 2)
    n = unknown("n")
    @theorem
    def whole():
        {around}
            return show(1 / n + n >= 2, using=[above.where([(p, n)])])
    """
    assert run(body.format(around="with given(n > 0):")).ok
    assert "could be zero" in why(run(body.format(around="if True:")))
    body = body.replace("1 / n + n >= 2, using", "n + n**2 + 1 > 0, using")
    assert "p is above a bound there" in why(run(body.format(around="if True:")))


def test_show_uses_a_theorem_and_shows_what_it_was_given() -> None:
    body = """
    p, q = unknown("p"), unknown("q")
    @theorem
    def lemma():
        with given(p > 1):
            return show(p**3 > p)
    @theorem
    def whole():
        return show((q**2 + {more})**3 > q**2 + {more}, using=[lemma.where([(p, q**2 + {more})])])
    """
    good = run(body.format(more=2))
    assert good.ok
    assert good.theorems[-1].evidence.assumed == []
    assert "it was given; it fails for q = 0" in why(run(body.format(more=1)))


def test_a_join_rests_on_what_is_missing_in_its_parts() -> None:
    result = run(
        """
        @theorem(example=[x == zero])
        def gap():
            return encloses([(x, quantity("1 m/s"))], start=[x == zero], time=quantity("1 s"),
                            goal=[x > zero]) and sorry("more")
        assert joined([gap], [(x, quantity("1 m/s"))], once=[x > zero], start=[x == zero])
        """
    )
    assert result.ok, result.problems
    [evidence] = result.assertions
    assert [gap.why for gap in evidence.sorry] == ["more"]


def test_a_join_can_be_joined() -> None:
    body = f"""
    @theorem
    def first():
        return joined([stays_fast, gets_there], MOTION, once=[x >= far], always=[v >= k], {NEEDED})
    @theorem
    def second():
        return joined([first, stays_on], MOTION, always=[x >= far], {NEEDED})
    """
    stays_on = """
    @theorem
    def stays_on():
        return lasts(MOTION, always=[], never_falls=[x >= far], throughout=[v >= k])
    """
    result = run(dedent(stays_on) + dedent(body))
    assert result.ok, result.problems
    assert "the motion goes on until: 'x - far >= 0'" in result.theorems[-1].evidence.assumed


def test_a_theorem_that_the_join_names_twice_is_read_anew() -> None:
    """After the first moment, what was true only at the start can no longer begin anything."""
    body = f"""
    @theorem
    def begins_slow():
        return happens(x >= far, MOTION, counts_down=far - x, by=k, throughout=[v >= k])
    @theorem
    def keeps_left():
        return lasts([(x, v), (v, a)], always=[], never_falls=[-x >= zero], throughout=[-v >= k])
    @theorem
    def whole():
        return joined([stays_fast, begins_slow, keeps_left], MOTION, always=[v >= k], {NEEDED})
    """
    assert "'keeps_left' does not fit here" in why(run(body))


def test_what_can_never_be_true_is_refused() -> None:
    result = join("[], MOTION, always=[v > k], start=[x > zero, x < zero], throughout=[v > k]")
    assert "no state was found" in why(result)


@pytest.mark.parametrize(
    ("arguments", "message"),
    [
        ("[stays_fast], MOTION, " + NEEDED, "say what follows from all of it"),
        ("[stays_fast], [], always=[v >= k]", "use `show(..., using=[...])`"),
        ("[stays_fast()], MOTION, always=[v >= k]", "without calling them"),
        ("[plain], MOTION, always=[v >= k]", "keeps nothing to build on"),
        ("[stays_fast.where([(x, t)])], MOTION, always=[v >= k], " + NEEDED, "another unit"),
        ("[], MOTION, always=[x >= zero], throughout=[1 / x > 1 / far]", "could be zero"),
    ],
)
def test_explains_what_is_wrong(arguments: str, message: str) -> None:
    plain = "\n@theorem\ndef plain():\n    return 1 + 1 == 2\n"
    result = run(plain + f"\n@theorem\ndef whole():\n    return joined({arguments})\n")
    assert message in why(result)


def test_a_theorem_about_a_motion_is_not_about_numbers() -> None:
    result = run("\n@theorem\ndef whole():\n    return show(v >= k, using=[stays_fast])\n")
    assert "is about a motion; give `rates` to `show` or use `joined`" in why(result)


def test_a_helper_cannot_join_for_a_claim() -> None:
    body = f"""
    def helper():
        return joined([stays_fast], MOTION, always=[v >= k], {NEEDED})
    @theorem
    def whole():
        return helper()
    """
    assert "and not in a helper" in why(run(body))


def test_nothing_is_left_given_after_a_join_fails() -> None:
    body = """
    @theorem
    def broken():
        try:
            joined([gets_there], MOTION, once=[x >= far], start=[v >= k])
        except Exception:
            pass
        return show(v >= k)
    """
    assert "does not hold in every case" in why(run(body))


@pytest.mark.parametrize(
    ("grows", "whole"),
    [
        ("lasts([(x, v)], always=[], never_falls=[x >= zero])", "always=[x >= zero]"),
        ("happens(x >= far, [(x, v)], counts_down=far - x, by=v)", "once=[x >= far]"),
    ],
)
def test_a_bound_is_kept_of_what_is_only_in_a_given(grows: str, whole: str) -> None:
    """For p = -2, v = -1 is above p, and x does not grow. So p > 0 has to be asked for."""
    result = run(f"""
        p = unknown("p", "m/s", above=0)
        down = quantity("-1 m/s")

        @theorem
        def it_grows():
            with given(v > p):
                return {grows}

        @theorem
        def falls():
            return joined(
                [it_grows.where([(v, down), (p, 2 * down)])],
                [(x, down)],
                {whole},
                start=[x >= zero],
            )
        """)
    assert "p is above a bound there" in why(result)


def test_what_is_so_at_once_can_be_built_on() -> None:
    result = run("""
        one = quantity("1 m")

        @theorem
        def it_is_ahead():
            return joined([], [(x, v)], start=[x >= far + one], once=[x >= far])

        @theorem
        def whole():
            return joined([it_is_ahead], [(x, v)], start=[x >= far + one], once=[x >= far])
        """)
    assert result.ok, result.problems
    assert "the motion goes on until: 'x - far >= 0'" not in result.theorems[-1].evidence.assumed


def test_what_is_so_at_once_is_not_so_for_ever() -> None:
    result = run("""
        @theorem
        def it_is_ahead():
            return joined([], [(x, v)], start=[x >= far], once=[x >= far])

        @theorem
        def whole():
            return joined([it_is_ahead], [(x, v)], start=[x >= far], always=[x >= far])
        """)
    assert "cannot show 'x - far >= 0' here, and it is what is to be shown" in why(result)


def test_a_part_that_does_not_fit_adds_nothing_to_what_is_fixed(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    put = joins._known_from_then_on

    def fails_for_b(told: joins._Told, placed: Placed, claims: Sequence[Claim]) -> list[Claim]:
        if any("b" in str(claim) for claim in claims):
            raise ChemError("this part has no value here")
        return put(told, placed, claims)

    monkeypatch.setattr(joins, "_known_from_then_on", fails_for_b)
    result = run("""
        b = unknown("b", "m")

        @theorem
        def two_things():
            lasts([(x, v)], always=[], never_falls=[x >= b], throughout=[v >= k])
            return lasts(MOTION, always=[], never_falls=[v >= k], throughout=[a >= 0 * a])

        @theorem
        def whole():
            return joined(
                [two_things],
                MOTION,
                always=[v >= k],
                start=[v >= k, x >= b],
                throughout=[a >= 0 * a, v >= k],
            )
        """)
    assert result.ok, result.problems
    assert "taken as fixed, having no rate: k" in result.theorems[-1].evidence.assumed


def _replays(body: str, *, uses_numeric_premise: bool = False) -> None:
    result = run(body, "")
    assert result.ok, result.problems
    book = Book()
    for theorem in result.theorems:
        assert book.add(theorem)
    data = book.data()
    if uses_numeric_premise:
        assert any(step[0] == "use" for step in data["statements"][-1]["proofs"][0])
    replay = certificates.check(data)
    assert not replay.problems, replay.problems


def test_show_uses_each_n_at_a_proved_instance() -> None:
    _replays(
        """
    x, n = unknown("x"), unknown("n")
    @theorem
    def row():
        return for_each_n(n, x <= 0, each=[x * n <= 0], large=[n >= 1])
    @theorem
    def reuse():
        with given(x * n <= 0, n >= 1):
            return show(x <= 0, using=[row])
    """,
        uses_numeric_premise=True,
    )


def test_show_uses_the_initial_state_of_repeats() -> None:
    _replays(
        """
    x, a, b = unknown("x"), unknown("a"), unknown("b")
    @theorem
    def induction():
        return repeats([(x, x + 1)], [(x, a**2 + a + 1)], keeps=[x >= 0])
    @theorem
    def reuse():
        return show(b**2 + 3 * b + 3 >= 0, using=[induction.where([(a, b + 1)])])
    """,
        uses_numeric_premise=True,
    )


def test_show_uses_the_endpoint_of_an_enclosure() -> None:
    _replays("""
    x = unknown("x")
    rates = [(x, 1)]
    @theorem
    def bounded():
        return encloses(rates, start=[x == 1], time=1, goal=[x > 3 / 2], always=[x < 3])
    @theorem
    def reuse():
        return show(x > 3 / 2, using=[bounded], rates=rates, start=[x == 1])
    """)


def test_show_uses_the_return_moment_of_a_periodic_motion() -> None:
    _replays("""
    x, t = unknown("x"), unknown("t")
    rates = [(x, 0), (t, 1)]
    @theorem
    def stays_put():
        return lasts(rates, always=[], never_falls=[x >= 1, x <= 1])
    @theorem
    def reaches_one():
        return happens(t >= 1, rates, counts_down=1 - t, by=1)
    @theorem
    def returns_to_start():
        return joined([stays_put, reaches_one], rates, start=[x == 1, t == 0],
                      once=[x == 1, t > 0])
    @theorem
    def periodic():
        return comes_back(returns_to_start, rates, clock=t)
    @theorem
    def reuse():
        return show(t > 0, using=[periodic], rates=rates, start=[x == 1, t == 0])
    """)


def test_show_uses_a_claim_common_to_a_methods_endings() -> None:
    body = """
    x, a = unknown("x"), unknown("a")
    rates = [(x, 1)]
    @theorem
    def positive():
        return lasts(rates, always=[x > 0])
    @theorem
    def at_least_one():
        return lasts(rates, always=[], never_falls=[x >= 1])
    high = ending("high", says(always=[x > 0, x >= 1]))
    low = ending("low", says(always=[x > 0]))
    @theorem
    def method():
        with given(a > 0):
            return tells(rates, start=[x == a], endings=[high, low],
                         method=asks(a >= 1, answers(high, [positive, at_least_one]),
                                     answers(low, [positive])))
    @theorem
    def reuse():
        return show(x > 0, using=[method.where([(a, 1 / 2)])], rates=rates, start=[x == 1 / 2])
    """
    _replays(body)
    branch_only = body.replace(
        "return show(x > 0, using=[method", "return show(x >= 1, using=[method"
    )
    assert "it fails for x = 1/2" in why(run(branch_only, ""))

    invariant = body.replace(
        "show(x > 0, using=[method.where([(a, 1 / 2)])], rates=rates, start=[x == 1 / 2])",
        "joined([method.where([(a, 1 / 2)])], rates, always=[x > 0], start=[x == 1 / 2])",
    )
    _replays(invariant)


def test_reuses_a_polynomial_premise_without_searching_for_a_counterexample(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    from totum.prover.core import cases, placement, repeats
    from totum.prover.core import claims as claim_module
    from totum.prover.core import given as given_module
    from totum.prover.core import search as search_module
    from totum.prover.core import show as show_module

    search = cases._a_case

    def check_search(claims: Sequence[Claim], tries: int = 400) -> cases._Case | None:
        if len(claims) == 2:
            given, goal = claims
            assert not (given.kind == ">=" and goal.kind == ">" and given.of.top == (-goal.of).top)
        return search(claims, tries)

    # Each module binds `_a_case` by name, so the search is replaced in each that asks for it.
    for module in (claim_module, given_module, placement, repeats, search_module, show_module):
        monkeypatch.setattr(module, "_a_case", check_search)
    result = check(
        """
x = unknown("x")

@theorem
def copies_the_premise():
    with given(x**7 >= 1, example=[x == 1]):
        return show(x**7 >= 1)
"""
    )
    assert result.ok, result.problems
    book = Book()
    assert book.add(result.theorems[0])
    checked = certificates.check(book.data())
    assert not checked.problems
    assert checked.theorems
