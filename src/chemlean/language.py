"""The vocabulary of the language: what a `*.chem.py` program is written with.

Chemistry is built from variables. `H - O - H` draws atoms with bonds, and `H * 2 + O` only
counts them. `molecule(...)` makes a substance of either, and substances combine into mixtures
and reactions with `+` and `>>`. Where a substance is expected, atoms will do, so
`mass(H * 2 + O)` works.
"""

import sys
from bisect import bisect_right
from collections.abc import Callable, Iterable, Mapping
from dataclasses import dataclass, field
from fractions import Fraction
from inspect import signature
from itertools import accumulate
from random import Random
from types import MappingProxyType
from typing import Any, TypeVar, overload

from chemlean.bonding import Fragment
from chemlean.branches import every_path
from chemlean.chemistry import Mixture, Reaction, Species, Structure, differences
from chemlean.discovery import kept as kept
from chemlean.discovery import reasons as reasons
from chemlean.discovery import rising as rising
from chemlean.errors import ChemError
from chemlean.evidence import Evidence, body_of, gather, leave_out, shown_here, use_theorem
from chemlean.flows import encloses as encloses
from chemlean.flows import enclosure as enclosure
from chemlean.genotypes import read_genotypes as read_genotypes
from chemlean.graphs import match, without_marks
from chemlean.intervals import along_segment as along_segment
from chemlean.intervals import increases as increases
from chemlean.intervals import mean_value as mean_value
from chemlean.intervals import taylor_bound as taylor_bound
from chemlean.prover import Usable
from chemlean.prover import greatest as greatest
from chemlean.prover import integral as integral
from chemlean.prover import least as least
from chemlean.sequences import dna as dna
from chemlean.sequences import protein as protein
from chemlean.sequences import read_fasta as read_fasta
from chemlean.sequences import rna as rna
from chemlean.series import geometric_sum as geometric_sum
from chemlean.series import power_series_tail as power_series_tail
from chemlean.solver import solve
from chemlean.units import Quantity, agrees, as_quantity

Atoms = Structure | Fragment
"""Atoms that are not a substance yet: a formula, or a drawing with bonds."""

Matter = Atoms | Species | Mixture
"""Anything made of atoms. Atoms that are not a substance yet count as one molecule."""


def _not_text(value: object, example: str) -> ChemError:
    return ChemError(f"cannot use {value!r} here; build it from variables, such as {example}")


def molecule(atoms: Atoms) -> Species:
    """Make a neutral substance, such as `molecule(H - O - H)`.

    `molecule(H * 2 + O)` gives only its formula, which is enough to balance and weigh it.
    """
    if isinstance(atoms, Structure):
        return Species(atoms)
    if not isinstance(atoms, Fragment):
        raise _not_text(atoms, "molecule(H - O - H) or molecule(H * 2 + O)")
    result = Species.drawn(atoms.graph())
    if result.charge:
        raise ChemError(f"the charges in {atoms} add up to {result.charge:+}; use ion(...) for it")
    return result


def ion(atoms: Atoms, charge: int | None = None) -> Species:
    """Make a charged substance, such as `ion(S + O * 4, -2)` or `ion(O(H, charge=-1))`.

    A drawing says which atoms are charged, so the charge need not be given again.
    """
    if not isinstance(atoms, Atoms) or not isinstance(charge, int | None):
        raise _not_text((atoms, charge), "ion(S + O * 4, -2)")
    if isinstance(atoms, Structure):
        if charge is None:
            raise ChemError(f"say which charge {atoms} has, such as ion({atoms}, -1)")
        result = Species(atoms, charge)
    else:
        result = Species.drawn(atoms.graph())
        if charge is not None and charge != result.charge:
            raise ChemError(
                f"the charges drawn in {atoms} add up to {result.charge}, not {charge}; "
                "put charge= on the atoms that have one"
            )
    if result.charge == 0:
        raise ChemError(f"an ion has a charge; use molecule(...) for neutral {atoms}")
    return result


def _species(value: Atoms | Species) -> Species:
    if isinstance(value, Fragment):
        return Species.drawn(value.graph())
    return value if isinstance(value, Species) else molecule(value)


def formula(value: Atoms | Species) -> Species:
    """What a substance is made of, without its bonds, so that isomers are equal."""
    found = _species(value)
    return Species(found.structure, found.charge)


def same_bonds(a: Fragment | Species, b: Fragment | Species) -> bool:
    """Whether two drawings join the same atoms, whichever way round those are.

    Mirror images have the same bonds, and so do cis and trans forms.
    """
    graphs = [_species(value).graph for value in (a, b)]
    if any(graph is None for graph in graphs):
        raise ChemError("only substances drawn with bonds can have the same ones")
    left, right = (without_marks(graph) for graph in graphs if graph is not None)
    return match(left, right) is not None


def _mixture(value: Matter) -> Mixture:
    return value if isinstance(value, Mixture) else Mixture({_species(value): 1})


def _reaction(value: Reaction) -> Reaction:
    if not isinstance(value, Reaction):
        raise _not_text(value, "2 * hydrogen + oxygen >> 2 * water")
    return value


def reaction(value: Reaction) -> Reaction:
    """State a reaction, raising `ChemError` unless it conserves every element and charge."""
    result = _reaction(value)
    if problems := result.imbalances:
        raise ChemError("\n  ".join([f"not balanced: {result}", *problems]))
    return result


def balanced(value: Reaction) -> bool:
    """Whether a reaction conserves every element and the charge."""
    return not _reaction(value).imbalances


def balance(value: Reaction) -> Reaction:
    """Find the smallest coefficients that balance a reaction, ignoring any it has."""
    return solve(_reaction(value))


def exact(text: str | int | Fraction) -> Fraction:
    """Write an exact number, such as `exact("18.015")`. Exact values stay as they are."""
    if isinstance(text, float):
        raise ChemError(f'write exact("{text}") with quotes, so that no digits are lost')
    if isinstance(text, bool) or not isinstance(text, str | int | Fraction):
        raise ChemError(f'{text!r} is not an exact number; write one such as exact("18.015")')
    try:
        return Fraction(text)
    except (ValueError, ZeroDivisionError) as error:
        raise ChemError(f"'{text}' is not a number") from error


def mass(value: Matter) -> Fraction:
    """Molar mass in g/mol, or the mass of a mixture in grams if its amounts are moles."""
    return _mixture(value).mass


def charge(value: Matter) -> int:
    """Net charge."""
    return _mixture(value).charge


def count(element: Atoms, value: Matter) -> int:
    """Count the atoms of an element, such as `count(O, water)`.

    This includes every isotope, unless you name one, as in `count(H(isotope=2), water)`.
    """
    found = _species(element).atoms if isinstance(element, Atoms) else {}
    if list(found.values()) != [1]:
        raise ChemError(f"cannot count '{element}': name one element, such as count(O, water)")
    (wanted,) = found
    return sum(
        n
        for e, n in _mixture(value).atoms.items()
        if e.number == wanted.number and wanted.isotope in (None, e.isotope)
    )


def amount(of: Atoms | Species, within: Matter) -> int:
    """How much of a species a mixture holds."""
    return _mixture(within).amounts.get(_species(of), 0)


def conserved(before: Matter, after: Matter) -> bool:
    """Whether two mixtures have the same atoms and the same charge."""
    return not differences(_mixture(before), _mixture(after))


def simulate(reactions: Iterable[Reaction], start: Matter, steps: int) -> Mixture:
    """Fire balanced reactions up to `steps` times, always the first one that can fire.

    This is stoichiometry only: there are no rates, temperatures, or equilibria. It
    stops early once no reaction has all its reactants.
    """
    if steps < 0:
        raise ChemError("the number of steps cannot be negative")
    checked = [reaction(r) for r in reactions]
    current = _mixture(start)
    for _ in range(steps):
        fired = (r.fire(current) for r in checked)
        after = next((result for result in fired if result is not None), None)
        if after is None:
            break
        current = after
    return current


def describe(value: Matter) -> str:
    """Summarize the atoms, charge, and mass of a species or mixture."""
    subject = _mixture(value)
    atoms = ", ".join(f"{element}: {n}" for element, n in subject.atoms.items())
    try:
        # Standard weights have at most four decimal places, so this loses nothing.
        tenthousandths = round(subject.mass * 10_000)
        sign, whole, part = "-" * (tenthousandths < 0), *divmod(abs(tenthousandths), 10_000)
        weight = f"{sign}{whole}.{part:04d}".rstrip("0").rstrip(".") + " g/mol"
    except ChemError as error:
        weight = f"unknown ({error})"
    return f"{subject}\n  atoms: {atoms or 'none'}\n  charge: {subject.charge}\n  mass: {weight}"


@dataclass(frozen=True)
class Theorem(Usable):
    """A statement that was checked and holds, but for the steps that its evidence says are missing.

    Call it inside another claim to build on it. That claim then rests on all that this one does.
    Nothing then checks that the two speak of the same things. `show(..., using=[theorem])` and
    `joined` do check that.
    """

    name: str
    statement: str
    evidence: Evidence
    shown: tuple[object, ...] = field(default=(), compare=False, repr=False)
    """What `show`, `lasts`, `gronwall`, `happens`, `settles`, `joined` showed in it."""

    def __call__(self) -> bool:
        """Use this theorem as a step of another claim."""
        use_theorem(self.name, self.evidence, sys._getframe(1).f_code)
        return True


def sorry(why: str = "") -> bool:
    """Stand in for a step of a proof that nobody has found yet, and say what it has to show.

    It counts as true, so that the rest of a proof can be written and checked before it is
    complete. The claim, and each one that uses it, then says that it rests on `sorry`. Write it in
    the claim itself, and not in a helper:

        @theorem
        def no_orbit_lasts():
            return falls_inwards() and sorry("it also has to lose energy")
    """
    caller = sys._getframe(1)
    leave_out(why, caller.f_code, caller.f_lineno)
    return True


def theorem(claim: Callable[[], bool]) -> Theorem:
    """Check a claim, raising `TheoremError` unless it returns `True`.

    Use it as a decorator. The claim is checked by computing it, once, on the spot:

        @theorem
        def water_is_neutral():
            return charge(H * 2 + O) == 0
    """
    name, body = getattr(claim, "__name__", repr(claim)), body_of(claim)
    if body is None:
        raise ChemError(
            f"a theorem is a plain function, so take the other decorator away from '{name}'"
        )

    def wrong(result: object) -> str | None:
        if not isinstance(result, bool):
            return f"theorem '{name}' must return True or False, not {result!r}"
        return None if result else f"theorem '{name}' is false"

    with gather(f"theorem '{name}'", body) as evidence:
        every_path(f"theorem '{name}'", body, evidence, claim, wrong)
        shown = shown_here()
    return Theorem(name, (claim.__doc__ or "").strip(), evidence, shown)


@dataclass(frozen=True)
class Main:
    """Where a program starts when it is run, rather than used by another."""

    name: str
    statement: str
    start: Callable[[], object]


def main(start: Callable[[], object]) -> Main:
    """Mark the function that a program starts from. A program has at most one.

    `chemlean` calls it last, once everything else in the program has been checked and holds.
    It is not called when another program builds on this one with `use`:

        @main
        def weigh_water():
            print(describe(water))
    """
    if signature(start).parameters:
        raise ChemError(f"'{start.__name__}' is where the program starts, so it takes no arguments")
    return Main(start.__name__, (start.__doc__ or "").strip(), start)


@dataclass(frozen=True)
class Law:
    """A rule of nature, stated as a test that a concrete case passes or fails.

    `when` takes the same case and says whether it is inside the law's range.
    """

    name: str
    statement: str
    test: Callable[..., bool]
    when: Callable[..., bool] | None = None

    def applies(self, *case: object) -> bool:
        """Whether a concrete case is inside the range of this law."""
        return in_range(self.name, self.when, case)

    def __call__(self, *case: object) -> bool:
        """Whether a concrete case obeys this law. It is an error outside the law's range."""
        if not self.applies(*case):
            reason = " ".join((self.when.__doc__ or "").split())
            raise ChemError(f"law '{self.name}' does not cover this case; it holds when: {reason}")
        return _yes_or_no(self.name, self.test(*case))


def in_range(name: str, when: Callable[..., bool] | None, case: tuple[object, ...]) -> bool:
    """Whether a case is inside a range, which is everything if there is none."""
    return when is None or _yes_or_no(name, when(*case))


def _yes_or_no(name: str, answer: object) -> bool:
    if not isinstance(answer, bool):
        raise ChemError(f"'{name}' must return True or False, not {answer!r}")
    return answer


@overload
def law(test: Callable[..., bool], /) -> Law:
    """Used bare, `@law` turns a test function into a `Law` with no range."""


@overload
def law(*, when: Callable[..., bool]) -> Callable[[Callable[..., bool]], Law]:
    """Used as `@law(when=...)`, gives the range in which the law holds."""


def law(
    test: Callable[..., bool] | None = None, /, *, when: Callable[..., bool] | None = None
) -> Law | Callable[[Callable[..., bool]], Law]:
    """State a law of nature. Its docstring says what it claims and when it applies.

    Chemlean takes a law as given: defining one does not show that nature obeys it.

        @law
        def charge_is_conserved(r):
            "A reaction neither creates nor destroys net charge."
            return charge(r.reactants) == charge(r.products)

    If the range of a law can be computed, give it as `@law(when=...)`: a function that takes
    the same case, with a docstring that names the range. Cases outside it are then errors.
    """
    if test is None:
        return lambda test: _law(test, when)
    return _law(test, when)


def _law(test: Callable[..., bool], when: Callable[..., bool] | None) -> Law:
    statement = (test.__doc__ or "").strip()
    if not statement:
        raise ChemError(f"law '{test.__name__}' needs a docstring saying what it claims")
    if when is not None and not (when.__doc__ or "").strip():
        raise ChemError(f"the range of law '{test.__name__}' needs a docstring naming it")
    return Law(test.__name__, statement, test, when)


@dataclass(frozen=True)
class Thing:
    """Something that exists, with what is known about it. Read a property as `x.mass`.

    Nobody can change it later. Programs that use a library share the things in it.
    """

    name: str
    properties: Mapping[str, Any]

    def __post_init__(self) -> None:
        """Keep the properties where nobody else can write."""
        object.__setattr__(self, "properties", MappingProxyType(dict(self.properties)))

    def __getattr__(self, key: str) -> Any:
        """Look up a property."""
        if key.startswith("_") or key == "properties":
            raise AttributeError(key)
        if key not in self.properties:
            known = ", ".join(self.properties) or "nothing"
            raise ChemError(f"{self.name} has no '{key}' on record, only: {known}")
        return self.properties[key]

    def __hash__(self) -> int:
        return hash(self.name)

    def __reduce__(self) -> tuple[type["Thing"], tuple[str, dict[str, Any]]]:
        """Copy a thing by making it again, as what keeps others from writing cannot be copied."""
        return Thing, (self.name, dict(self.properties))

    def __str__(self) -> str:
        return self.name


def thing(name: str, /, **properties: object) -> Thing:
    """Define something that exists, such as `thing("photon", charge=0, spin=1)`."""
    return Thing(name, properties)


Outcome = TypeVar("Outcome")


def sample(
    chances: Mapping[Outcome, int | Fraction | Quantity], n: int, seed: int
) -> list[Outcome]:
    """Draw `n` outcomes at random. The same seed always gives the same draws.

    `chances` maps each outcome to its probability, and they must add up to 1. If they
    carry errors, the draws use the middle of each bound.
    """
    if n < 0:
        raise ChemError("the number of draws cannot be negative")
    sizes = [as_quantity(chance) for chance in chances.values()]
    if any(size is None or any(size.dimension) or size.value < 0 for size in sizes):
        raise ChemError("each chance must be an exact number or quantity, and not negative")
    known = [size for size in sizes if size is not None]
    if not agrees(sum(known, Quantity(Fraction(0))), 1):
        raise ChemError(f"the chances add up to {sum(known, Quantity(Fraction(0)))}, not 1")
    ends = list(accumulate(size.value for size in known))
    generator, outcomes = Random(seed), list(chances)
    # Scaling by the last end spreads any error in the total over every outcome.
    return [outcomes[bisect_right(ends, _draw(generator) * ends[-1])] for _ in range(n)]


def _draw(generator: Random) -> Fraction:
    """A number from 0 up to but not including 1."""
    return Fraction(generator.getrandbits(64), 2**64)
