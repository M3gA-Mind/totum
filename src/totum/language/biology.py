"""Words for biology that are also steps of a proof: `show_gene_reaction`."""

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


def show_gene_reaction(data: dict[str, object], *, enabled: bool) -> bool:
    """Certify translation and a Boolean gene rule under explicit cited assignments.

    The data include public coding sequences. Use the cells_gene_reactions library to
    prepare them. The certificate retains the input and checks no bibliographic claims.
    """
    copied = deepcopy(data)
    copied["enabled"] = enabled
    try:
        cited, _ = _check_gene_reaction(copied)
    except Refused as error:
        raise ChemError(str(error)) from None
    assume(cited, sys._getframe(1).f_code)
    keep_shown(Shown("gene_reaction", (), gene_reaction=copied))
    return True
