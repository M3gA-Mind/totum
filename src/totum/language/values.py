"""Words that make or change values: `exact` numbers and `pulled_back` metrics."""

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


def exact(text: str | int | Fraction) -> Fraction:
    """Write an exact number, such as `exact("18.015")`. Exact values stay as they are.

    It takes a string of digits (with a point, a fraction such as `"1/3"`, or an exponent such as
    `"1e-3"`), an `int`, or a `Fraction`, and returns a `Fraction`. It refuses a float, with a
    message that shows the quoted form to write, and any text that is not a number. A float
    literal in a program is refused before the program runs, so use this for every decimal.
    """
    if isinstance(text, float):
        raise ChemError(f'write exact("{text}") with quotes, so that no digits are lost')
    if isinstance(text, bool) or not isinstance(text, str | int | Fraction):
        raise ChemError(f'{text!r} is not an exact number; write one such as exact("18.015")')
    try:
        return Fraction(text)
    except (ValueError, ZeroDivisionError) as error:
        raise ChemError(f"'{text}' is not a number") from error


def pulled_back(
    metric: Callable[..., Sequence[Sequence[object]]],
    to: Callable[..., Sequence[object]],
) -> Callable[..., list[list[Unknown]]]:
    """Return the metric in the new coordinates, using the Jacobian of x = to(y).

    Call the result with distinct real unknowns, one per new coordinate, under the domain
    conditions for the map and metric. The source metric is square, with one row per old
    coordinate. A coordinate change requires a nonsingular Jacobian on the overlap.
    The tensor pull-back itself is also defined for maps with singular Jacobians.
    """

    def in_new_coordinates(*event: Unknown) -> list[list[Unknown]]:
        if not event or any(not isinstance(axis, Unknown) for axis in event):
            raise ChemError("give one independent real unknown per new coordinate")
        point = to(*event)
        table = metric(*point)
        if not point or len(table) != len(point) or any(len(row) != len(point) for row in table):
            raise ChemError("give a square metric with one row and column per old coordinate")
        jacobian = [[partial(x, axis) for x in point] for axis in event]
        if any(axis.top == earlier.top for i, axis in enumerate(event) for earlier in event[:i]):
            raise ChemError("give distinct independent unknowns for the new coordinates")

        # Each row above is a tangent vector in the old coordinates.
        lowered = [
            [sum(component * g for component, g in zip(tangent, row, strict=True)) for row in table]
            for tangent in jacobian
        ]
        return [
            [
                sum(
                    (component * g for component, g in zip(tangent[1:], row[1:], strict=True)),
                    tangent[0] * row[0],
                )
                for row in lowered
            ]
            for tangent in jacobian
        ]

    return in_new_coordinates
