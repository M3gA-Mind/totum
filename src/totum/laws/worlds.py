"""Worlds: things with state, rules for how fast it changes, and a clock to move along.

A world holds no laws. Each rule says how fast some properties of some things are changing, the
rates of all rules add up, and the world follows them one tick at a time. Each tick looks at four
places along the way (Runge and Kutta), so half the tick leaves about a sixteenth of the error.

What it gives is an estimate and carries no bound. So claims that look at a world which has moved
are marked as resting on steps in time.
"""

from collections.abc import Callable, Iterable, Mapping
from dataclasses import dataclass, field
from fractions import Fraction
from types import MappingProxyType
from typing import Any, overload

from totum.checking.evidence import note
from totum.errors import ChemError
from totum.language.things import Thing
from totum.numbers.amplitudes import Amplitude
from totum.numbers.turns import Algebraic
from totum.numbers.unit_parsing import quantity
from totum.numbers.units import Quantity, as_quantity, middle

_MILLISECOND = quantity("1 ms")
_KEEP_EVERY = 64
"""How many ticks lie between the states that a world remembers. It works out the rest again."""

_RETURN = Fraction(1, 10**6)
"""How far a tick back and forth may end from where it began, as a share of the way it went."""

_ROUNDING = Fraction(1, 2**70)
"""The same for what rounding alone can do, as a share of the number itself. Each tick rounds to
80 bits a handful of times, so this leaves a factor of about a thousand."""

Things = Mapping[str, Thing]
Rates = dict[str, dict[str, Any]]


@dataclass(frozen=True)
class Rule:
    """How fast something changes, for whatever the world holds at that moment."""

    name: str
    statement: str
    rates: Callable[[World], Mapping[str, Mapping[str, Any]]]
    reverses: bool = False
    """Whether the present settles the past, so that the rule can be followed backwards."""


@overload
def rule(rates: Callable[[World], Mapping[str, Mapping[str, Any]]], /) -> Rule: ...
@overload
def rule(
    *, reverses: bool
) -> Callable[[Callable[[World], Mapping[str, Mapping[str, Any]]]], Rule]: ...
def rule(
    rates: Callable[[World], Mapping[str, Mapping[str, Any]]] | None = None,
    /,
    *,
    reverses: bool = False,
) -> Rule | Callable[[Callable[[World], Mapping[str, Mapping[str, Any]]]], Rule]:
    """State how fast things change. The docstring says what the rule claims, as for a law.

    It takes the world and returns a rate for each property that it changes:

        @rule(reverses=True)
        def moves(world):
            "Place changes as fast as the velocity says."
            return {"ball": {"place": world.ball.velocity}}

    Say `reverses=True` only if the present settles the past. Friction and the spreading of heat do
    not: they lead from many different pasts to the same present.
    """

    def state(rates: Callable[[World], Mapping[str, Mapping[str, Any]]]) -> Rule:
        statement = (rates.__doc__ or "").strip()
        if not statement:
            raise ChemError(f"rule '{rates.__name__}' needs a docstring saying what it claims")
        return Rule(rates.__name__, statement, rates, reverses)

    return state if rates is None else state(rates)


@dataclass(eq=False)
class _Stretch:
    """A time during which nobody changed the world by hand, so its rules settle everything.

    The state at a tick depends only on the start and on how far away the tick is, and not on
    the order in which a program asks. So going back leads to exactly the state that was there.
    """

    tick: Quantity
    rules: tuple[Rule, ...]
    start: int
    """The tick at which this stretch starts, counted from time zero."""
    stepped: bool
    """Whether the start itself came out of steps in time."""
    earlier: World | None
    """The world just before it was changed by hand, if it had a past."""
    known: dict[int, Things] = field(default_factory=dict)


@dataclass(frozen=True, eq=False)
class World:
    """Everything that exists in a program's world at one moment. Read a thing as `world.ball`.

    Nothing changes a world. Each method gives another one, and this one stays as it was.
    """

    _stretch: _Stretch
    _ticks: int | Fraction
    """The time, counted in ticks. It falls between two only inside a step."""
    _things: Things

    @property
    def tick(self) -> Quantity:
        """The smallest unit of time here."""
        return self._stretch.tick

    @property
    def time(self) -> Quantity:
        """The time now."""
        return self.tick * self._ticks

    @property
    def rules(self) -> tuple[Rule, ...]:
        """What makes this world change."""
        return self._stretch.rules

    @property
    def things(self) -> Things:
        """Everything in this world, by name."""
        if self._stretch.stepped or self._ticks != self._stretch.start:
            note(steps=True)
        return MappingProxyType(dict(self._things))

    def __getattr__(self, name: str) -> Thing:
        """Look up a thing."""
        if name.startswith("_"):
            raise AttributeError(name)
        if name not in self._things:
            known = ", ".join(self._things) or "nothing"
            raise ChemError(f"there is no '{name}' in this world, only: {known}")
        return self.things[name]

    def __eq__(self, other: object) -> bool:
        """Whether two worlds hold the same things in the same state at the same time."""
        if not isinstance(other, World):
            return NotImplemented
        return self.time == other.time and dict(self.things) == dict(other.things)

    def __hash__(self) -> int:
        return hash((self.time, tuple(self._things)))

    def __str__(self) -> str:
        return f"world at {self.time}: {', '.join(self._things) or 'empty'}"

    def add(self, name: str, what: Thing) -> World:
        """Put something into the world, under a name of its own."""
        if not name.isidentifier() or name.startswith("_") or hasattr(World, name):
            raise ChemError(f"'{name}' cannot name a thing in a world; choose another name")
        if name in self._things:
            raise ChemError(f"there already is a '{name}' in this world; choose another name")
        if not isinstance(what, Thing):
            raise ChemError(f"'{name}' must be a thing, such as thing('ball', ...), not {what!r}")
        return self._changed({**self._things, name: what}, self.rules)

    def let(self, *rules: Rule) -> World:
        """Let these rules act from now on, together with those that already do."""
        every = list(self.rules)
        for one in rules:
            if not isinstance(one, Rule):
                raise ChemError(f"{one!r} is not a rule; mark the function with @rule")
            if any(one is other for other in every):
                raise ChemError(f"rule '{one.name}' already acts here, and would count twice")
            every.append(one)
        return self._changed(self._things, tuple(every))

    def finer(self, parts: int) -> World:
        """The same world with each tick cut into equal parts, to see whether an answer settles."""
        if not isinstance(parts, int) or isinstance(parts, bool) or parts < 1:
            raise ChemError(f"a tick can be cut into 1, 2, 3, ... parts, not {parts!r}")
        return self._changed(self._things, self.rules, parts)

    def _changed(self, things: Things, rules: tuple[Rule, ...], parts: int = 1) -> World:
        """This moment, changed by hand. The past stays as it was."""
        old, now = self._stretch, int(self._ticks)
        untouched = now == old.start
        new = _Stretch(
            tick=old.tick / parts,
            rules=rules,
            start=now * parts,
            stepped=old.stepped or not untouched,
            earlier=old.earlier if untouched else self,
        )
        new.known[new.start] = things
        return World(new, new.start, things)

    def after(self, time: Quantity) -> World:
        """The world this much later."""
        return self._at(self._ticks + self._count(time, longer_than_none=True))

    def before(self, time: Quantity) -> World:
        """The world this much earlier.

        If it has been there, that is exactly what it was. Before its start, the rules are followed
        backwards, which is an error unless all of them can be.
        """
        return self._at(self._ticks - self._count(time, longer_than_none=True))

    def at(self, time: Quantity) -> World:
        """The world at this time on its clock."""
        return self._at(self._count(time))

    def _count(self, time: Quantity, longer_than_none: bool = False) -> int:
        """How many ticks a time has, which must be a whole number."""
        if not isinstance(time, Quantity) or time.dimension != _MILLISECOND.dimension:
            raise ChemError(f"{time} is not a time, such as quantity('5 ms')")
        if time.ball is not None:
            raise ChemError(
                f"a world needs an exact time, and {time} is not; round it to a number of ticks"
            )
        ticks = time.value / self.tick.value
        if longer_than_none and ticks < 0:
            raise ChemError(f"{time} is negative; use `after` for later and `before` for earlier")
        if ticks.denominator != 1:
            low = ticks.numerator // ticks.denominator
            raise ChemError(
                f"{time} falls between two ticks; this world ticks every {self.tick}, "
                f"so ask for {self.tick * low} or {self.tick * (low + 1)}"
            )
        return ticks.numerator

    def _at(self, target: int | Fraction) -> World:
        stretch, target = self._stretch, int(target)
        if target < stretch.start and stretch.earlier is not None:
            return stretch.earlier.at(self.tick * target)
        way = 1 if target >= stretch.start else -1
        if way < 0:
            for one in stretch.rules:
                if not one.reverses:
                    raise ChemError(
                        f"cannot go back before the start at {self.tick * stretch.start}: "
                        f"rule '{one.name}' does not say that it reverses, "
                        "so many pasts could have led here"
                    )
        # Start from the nearest state on the way there, so every path gives the same answer.
        near: dict[int, Things] = {**stretch.known, int(self._ticks): self._things}
        now = max((n for n in near if n * way <= target * way), key=lambda n: n * way)
        things = near[now]
        while now != target:
            things = _forward(stretch, now, things) if way > 0 else _back(stretch, now, things)
            now += way
            if (now - stretch.start) % _KEEP_EVERY == 0:
                stretch.known[now] = things
        return World(stretch, target, things)


def world(tick: Quantity = _MILLISECOND) -> World:
    """An empty world at time zero. Its clock ticks in milliseconds unless told otherwise.

    Put things in with `add`, say what happens to them with `let`, and move with `after`, `before`,
    and `at`.
    """
    if not isinstance(tick, Quantity) or tick.dimension != _MILLISECOND.dimension:
        raise ChemError(f"a tick must be a time, such as quantity('1 ms'), not {tick!r}")
    if tick.ball is not None or tick.value <= 0:
        raise ChemError(f"a tick must be exact and longer than nothing, and {tick} is not")
    start: Things = {}
    return World(_Stretch(tick, (), 0, False, None, {0: start}), 0, start)


def _rates(stretch: _Stretch, time: int | Fraction, things: Things) -> Rates:
    """Ask every rule how fast things change, and add up the answers."""
    seen, total = World(stretch, time, things), Rates()
    for one in stretch.rules:
        found = one.rates(seen)
        if not isinstance(found, Mapping):
            raise ChemError(
                f"rule '{one.name}' must return rates, such as "
                f"{{'ball': {{'place': speed}}}}, not {found!r}"
            )
        for name, rates in found.items():
            if name not in things:
                raise ChemError(f"rule '{one.name}' changes '{name}', which is not in this world")
            if not isinstance(rates, Mapping):
                raise ChemError(f"rule '{one.name}' must give '{name}' a rate for each property")
            known = things[name].properties
            for key, rate in rates.items():
                where = f"rule '{one.name}' changes '{name}.{key}'"
                if key not in known:
                    raise ChemError(f"{where}, which it does not have")
                rate = _fitting(where, known[key], rate)
                held = total.setdefault(name, {})
                held[key] = _sum(held[key], rate) if key in held else rate
    return total


def _fitting(where: str, value: Any, rate: Any) -> Any:
    """Check that a rate is of a kind that can change this value."""
    if isinstance(value, tuple | list):
        if not isinstance(rate, tuple | list) or len(rate) != len(value):
            raise ChemError(f"{where}, which has {len(value)} parts, so its rate needs as many")
        return tuple(_fitting(where, v, r) for v, r in zip(value, rate, strict=True))
    if isinstance(value, Mapping):
        if not isinstance(rate, Mapping) or rate.keys() != value.keys():
            names = ", ".join(map(str, value))
            raise ChemError(f"{where}, which needs a rate for each of: {names}")
        return {name: _fitting(where, v, rate[name]) for name, v in value.items()}
    if isinstance(value, float | complex) or isinstance(rate, float | complex):
        raise ChemError(f"{where} with a rounded float; use exact numbers or quantities")
    if isinstance(value, _COMPLEX) or isinstance(rate, _COMPLEX):
        now, turning = _as_amplitude(value), _as_amplitude(rate)
        if now is None or turning is None:
            raise ChemError(f"{where} by {rate!r}, which is not a number or quantity")
        _fitting(where, now.re, turning.re)
        return turning
    number = as_quantity(value)
    if number is None:
        return rate  # Something with arithmetic of its own, such as a grid.
    speed = as_quantity(rate)
    if speed is None:
        raise ChemError(f"{where} by {rate!r}, which is not a number or quantity")
    if (speed * _MILLISECOND).dimension != number.dimension:
        raise ChemError(f"{where}, which is {number}, by {speed}: that is not the same per time")
    return speed


_COMPLEX = (Amplitude, Algebraic)


def _as_amplitude(value: object) -> Amplitude | None:
    """Read a number that may be complex, with a bound on its error if it has one."""
    found = value.rounded() if isinstance(value, Algebraic) else value
    if isinstance(found, Amplitude):
        return found
    real = as_quantity(found)
    return None if real is None else Amplitude(real, real * 0)


def _each(act: Callable[..., Any], first: Any, *others: Any) -> Any:
    """Do the same to every number of some values that are all built alike."""
    if isinstance(first, tuple | list):
        return tuple(_each(act, *parts) for parts in zip(first, *others, strict=True))
    if isinstance(first, Mapping):
        return {name: _each(act, v, *(o[name] for o in others)) for name, v in first.items()}
    return act(first, *others)


def _sum(a: Any, b: Any) -> Any:
    return _each(lambda x, y: x + y, a, b)


def _middle(x: Quantity) -> Quantity:
    """The middle of the bounds. They say nothing once something has moved in steps."""
    found = middle(x)
    assert isinstance(found, Quantity)
    return found


def _moved(things: Things, rates: Rates, time: Quantity) -> Things:
    """Where things are after changing at these rates for a time."""

    def along(value: Any, rate: Any) -> Any:
        after = value + rate * time
        if isinstance(after, Amplitude):
            return Amplitude(_middle(after.re), _middle(after.im))
        return _middle(after) if isinstance(after, Quantity) else after

    return {
        name: Thing(
            one.name,
            {
                **one.properties,
                **{
                    key: _each(along, one.properties[key], rate)
                    for key, rate in rates[name].items()
                },
            },
        )
        if name in rates
        else one
        for name, one in things.items()
    }


def _step(
    stretch: _Stretch, now: int, things: Things, way: int
) -> tuple[Things, tuple[Rates, Rates, Rates, Rates]]:
    """One tick forward or back, and the four rates it found along the way."""
    time, half = stretch.tick * way, Fraction(way, 2)
    first = _rates(stretch, now, things)
    second = _rates(stretch, now + half, _moved(things, first, time / 2))
    third = _rates(stretch, now + half, _moved(things, second, time / 2))
    last = _rates(stretch, now + way, _moved(things, third, time))
    stages = (first, second, third, last)
    for rates in stages[1:]:
        if [(n, *r) for n, r in rates.items()] != [(n, *r) for n, r in first.items()]:
            raise ChemError("a rule must change the same properties all through a tick")

    def weighed(a: Any, b: Any, c: Any, d: Any) -> Any:
        return (a + (b + c) * 2 + d) * Fraction(1, 6)

    mean = {
        name: {key: _each(weighed, *(stage[name][key] for stage in stages)) for key in rates}
        for name, rates in first.items()
    }
    return _moved(things, mean, time), stages


def _forward(stretch: _Stretch, now: int, things: Things) -> Things:
    return _step(stretch, now, things, 1)[0]


def _back(stretch: _Stretch, now: int, things: Things) -> Things:
    """One tick back. A rule only says that it reverses, so go forward again and look."""
    past, stages = _step(stretch, now, things, -1)
    again = _forward(stretch, now - 1, past)
    for name, rates in stages[0].items():
        for key in rates:
            parts = list(_numbers(things[name].properties[key]))
            back = list(_numbers(again[name].properties[key]))
            if None in parts or None in back:
                raise ChemError(f"cannot go back: nothing can check that '{name}.{key}' returns")
            gap = sum(abs(a - b) for a, b in zip(parts, back, strict=True))
            rate = sum(abs(x) for stage in stages for x in _numbers(stage[name][key]))
            most = _RETURN * rate * stretch.tick.value + _ROUNDING * sum(map(abs, parts))
            if gap > most:
                raise ChemError(
                    f"cannot go back from {stretch.tick * now}: one tick back and one forward "
                    f"does not return '{name}.{key}' to where it was; "
                    "try a finer tick, or a later start"
                )
    return past


def _numbers(value: Any) -> Iterable[Any]:
    """The plain numbers in a value, in SI units, with `None` for anything else."""
    if isinstance(value, tuple | list):
        for part in value:
            yield from _numbers(part)
    elif isinstance(value, Mapping):
        for part in value.values():
            yield from _numbers(part)
    else:
        # Both parts of every number, as a real one may become complex on the way.
        number = _as_amplitude(value)
        yield None if number is None else number.re.value
        yield None if number is None else number.im.value
