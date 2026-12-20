"""Exact checks for nondegenerate Hopf bifurcations of planar polynomial families.

`hopf_at` takes two polynomial rates, a parameter, and an exact point, and has `certificates/`
check that the trace of the Jacobian vanishes, the determinant is positive, the trace crosses
zero in the stated direction, and the first Lyapunov coefficient has the stated sign.
"""

from collections.abc import Sequence
from fractions import Fraction

from totum.algebra.box_roots import _polynomial_system, _variables, _write_polynomial
from totum.certificates import Refused
from totum.certificates.lyapunov import _check_hopf_certificate
from totum.checking.evidence import keep_shown
from totum.errors import ChemError
from totum.motions.stability import _number
from totum.prover import Shown, Unknown


def hopf_at(
    rates: Sequence[Unknown],
    variables: Sequence[Unknown],
    parameter: Unknown,
    point: Sequence[int | Fraction],
    *,
    kind: str,
    crossing: str,
) -> bool:
    """Show a nondegenerate planar Hopf bifurcation at an exact point.

    Supply the two dimensionless polynomial rates in state variable order, the parameter, and
    the two equilibrium coordinates followed by the parameter value. The trace of the state
    Jacobian vanishes there, and the determinant is positive. The trace derivative along the
    local equilibrium branch must be positive for crossing="increasing", or negative for
    crossing="decreasing". The first Lyapunov coefficient must be negative for
    kind="supercritical", or positive for kind="subcritical".
    """
    if len(variables) != 2 or len(rates) != 2:
        raise ChemError("a Hopf family has two state variables and two rates")
    if len(point) != 3:
        raise ChemError("the Hopf point has two state coordinates followed by the parameter")
    names = _variables([*variables, parameter])
    polynomials = _polynomial_system(rates, names, "Hopf rate")
    values = [_number(value, "Hopf point coordinates") for value in point]
    witness: dict[str, object] = {
        "polynomials": [_write_polynomial(poly) for poly in polynomials],
        "point": [str(value) for value in values],
        "kind": kind,
        "crossing": crossing,
    }
    try:
        _check_hopf_certificate(witness)
    except Refused as error:
        raise ChemError(str(error)) from error
    keep_shown(Shown("hopf", (), hopf=witness))
    return True
