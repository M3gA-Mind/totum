"""Where a program starts: `@main`."""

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
class Main:
    """Where a program starts when it is run, rather than used by another.

    `@main` gives one of these. It holds the function and its name and docstring, and is not
    called for you by anything but the `totum` command.
    """

    name: str
    statement: str
    start: Callable[[], object]


def main(start: Callable[[], object]) -> Main:
    """Mark the function that a program starts from. A program has at most one.

    `totum` calls it last, once everything else in the program has been checked and holds.
    It is not called when another program builds on this one with `use`:

        @main
        def weigh_water():
            print(describe(water))
    """
    if signature(start).parameters:
        raise ChemError(f"'{start.__name__}' is where the program starts, so it takes no arguments")
    return Main(start.__name__, (start.__doc__ or "").strip(), start)
