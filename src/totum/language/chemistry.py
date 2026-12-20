"""Words for substances and reactions: `molecule`, `ion`, `reaction`, `balance`, `mass`, ...

Chemistry is built from variables. `H - O - H` draws atoms with bonds, and `H * 2 + O` only
counts them. `molecule(...)` makes a substance of either, and substances combine into mixtures
and reactions with `+` and `>>`. Where a substance is expected, atoms will do, so
`mass(H * 2 + O)` works.
"""

import dis
import sys
from bisect import bisect_right
from collections.abc import Callable, Iterable, Mapping, Sequence
from copy import deepcopy
from dataclasses import dataclass
from dataclasses import field as dataclass_field
from fractions import Fraction
from inspect import CO_ASYNC_GENERATOR, CO_COROUTINE, CO_GENERATOR, signature
from itertools import accumulate
from random import Random
from types import CodeType, FunctionType, MappingProxyType
from typing import Any, overload
from totum.algebra.markov import (
    finite_state_projection_certificate as finite_state_projection_certificate,
)
from totum.certificates import Refused, _check_gene_reaction
from totum.checking.evidence import (
    Evidence,
    assume,
    begin_stating,
    body_of,
    declarations_here,
    end_stating,
    gather,
    keep_shown,
    leave_out,
    note,
    shown_here,
    stating,
    use_theorem,
)
from totum.checking.library_inputs import boolean_number, check_case
from totum.chemistry.bonding import Fragment
from totum.chemistry.graphs import match, without_marks
from totum.chemistry.networks import Exchange
from totum.chemistry.solver import solve
from totum.chemistry.species import Mixture, Reaction, Species, Structure, differences
from totum.errors import ChemError, TheoremError
from totum.laws.derivations import LawDeclaration, declare
from totum.motions.flows import _check_motion_example
from totum.numbers.agreement import agrees
from totum.numbers.units import Quantity, as_quantity
from totum.prover import (
    Claim,
    Guard,
    Unknown,
    Usable,
    _as_claims,
    _case_for_example,
    _instance_counterexample,
    _mentions,
    _unknown_evidence,
    partial,
)
from totum.prover.branches import every_path, reached_by
from totum.prover.motion import Shown
from totum.prover.proofs import Proof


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
    if (
        not isinstance(atoms, Atoms)
        or not isinstance(charge, int | None)
        or isinstance(charge, bool)
    ):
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
    """What a substance is made of, without its bonds, so that isomers are equal.

    `formula(molecule(H - O - H))` is `H2O` with no bonds, so isomers compare equal.
    It takes atoms, a drawing, or a species, and raises `ChemError` for anything else.
    """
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
    if isinstance(value, Exchange):
        raise ChemError("an exchange belongs in a network; give reaction() a balanced reaction")
    if not isinstance(value, Reaction):
        raise _not_text(value, "2 * hydrogen + oxygen >> 2 * water")
    return value


def reaction(value: Reaction) -> Reaction:
    """State a reaction, raising `ChemError` unless it conserves every element and charge.

    `reaction(2 * hydrogen + oxygen >> 2 * water)` gives back the same reaction. The error lists
    each element or charge that differs, so it says what to change. Use `balance` to find the
    coefficients instead, and `balanced` to ask without an error.
    """
    result = _reaction(value)
    if problems := result.imbalances:
        raise ChemError("\n  ".join([f"not balanced: {result}", *problems]))
    return result


def balanced(value: Reaction) -> bool:
    """Whether a reaction conserves every element and the charge, as `True` or `False`.

    It never raises for an unbalanced reaction. It raises `ChemError` only if its argument is not
    a reaction written with `>>`.
    """
    return not _reaction(value).imbalances


def balance(value: Reaction) -> Reaction:
    """Find the smallest whole coefficients that balance a reaction, ignoring any it has.

    `balance(methane + oxygen >> carbon_dioxide + water)` gives `CH4 + 2 O2 -> CO2 + 2 H2O`. The
    answer is checked with `balanced` before it is returned. It raises `ChemError` if no positive
    coefficients balance the reaction, or if they are not unique because the reaction combines
    several independent ones.
    """
    return solve(_reaction(value))


def mass(value: Matter) -> Fraction:
    """Molar mass in g/mol, or the mass of a mixture in grams if its amounts are moles.

    `mass(H * 2 + O)` is the exact `Fraction` 3603/200, that is 18.015 g/mol, from standard
    atomic weights, with no unit attached. It takes atoms, a species, or a mixture. It raises
    `ChemError` for an element that has no standard weight, and says where to look its mass up.
    """
    return _mixture(value).mass


def charge(value: Matter) -> int:
    """Net charge of atoms, a species, or a mixture, as a whole number of elementary charges.

    `charge(ion(S + O * 4, -2))` is `-2`, and `charge(molecule(H * 2 + O))` is `0`.
    """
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
    """How many of a species a mixture holds, as a whole number. It is 0 if the mixture lacks it.

    `amount(water, 2 * water + oxygen)` is 2. Species are compared as drawn, so a formula without
    bonds is a different species from a drawing of the same atoms.
    """
    return _mixture(within).amounts.get(_species(of), 0)


def conserved(before: Matter, after: Matter) -> bool:
    """Whether two mixtures have the same atoms and the same charge, as `True` or `False`.

    It compares what is conserved in a reaction, so `conserved(reaction.reactants,
    reaction.products)` is the same question as `balanced(reaction)`.
    """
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
    """Summarize the atoms, charge, and mass of a species or mixture, as text for printing.

    The text has the formula, the count of each element, the charge, and the molar mass in g/mol.
    If an element has no standard weight, the mass line says `unknown` and why, rather than
    raising. Use `mass`, `charge`, and `count` to compare values, and not this text.
    """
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
