"""Things with properties, and drawing a sample from a distribution of them: `thing`, `sample`."""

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

    def __reduce__(self) -> tuple[type[Thing], tuple[str, dict[str, Any]]]:
        """Copy a thing by making it again, as what keeps others from writing cannot be copied."""
        return Thing, (self.name, dict(self.properties))

    def __str__(self) -> str:
        return self.name


def thing(name: str, /, **properties: object) -> Thing:
    """Define something that exists, such as `thing("photon", charge=0, spin=1)`.

    Each keyword is a property that others read as `photon.spin`. The name comes first, and is
    positional only. Reading a property that was not given raises `ChemError` and lists those
    that were. Nobody can write to a thing afterwards, and two things are equal only by name.
    """
    return Thing(name, properties)


def sample[Outcome](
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
