"""Certified Euler integrals and reflection for complex Gamma."""

from dataclasses import dataclass
from typing import Literal

from totum.errors import ChemError
from totum.numbers.functions import cos, sin, sinh
from totum.prover.core.claims import Claim
from totum.prover.core.domains import _is_defined
from totum.prover.core.state import _PLAIN, _Name, _new_waves
from totum.prover.core.unknowns import (
    Unknown,
    _alone,
    _formula,
    _in_parts,
    _is_shown,
    _key,
    _named,
    _one,
)
from totum.prover.core.waves import analytic, pi_angle
from totum.prover.polynomials import Polynomial


@dataclass(frozen=True)
class _ComplexRule:
    kind: str
    arguments: tuple[Polynomial, ...]
    inputs: tuple[Unknown, ...]
    side: int
    abel: bool
    conditions: tuple[Claim, ...]
    equations: tuple[tuple[Unknown, Unknown], ...]
    dependencies: tuple[Unknown, ...]
    norm: Unknown | None


_names_by_rule: dict[tuple[object, ...], _Name] = {}


def _parts(*values: object) -> tuple[Unknown, ...]:
    parts = []
    for value in values:
        part = _formula(value)
        if part is None or any(part.dimension):
            raise ChemError("complex Gamma needs exact, dimensionless real and imaginary parts")
        if not _is_defined(part):
            raise ChemError("a complex Gamma argument must have a value")
        parts.append(part)
    return tuple(parts)


def _require(condition: Claim, message: str) -> Claim:
    if not _is_shown(condition):
        raise ChemError(message)
    return condition


def _component(
    kind: str,
    args: tuple[Unknown, ...],
    conditions: tuple[Claim, ...],
    equations: tuple[tuple[Unknown, Unknown], ...] = (),
    *,
    side: int = 0,
    abel: bool = False,
    dependencies: tuple[Unknown, ...] = (),
    norm: Unknown | None = None,
) -> Unknown:
    arguments = tuple(_in_parts(arg) for arg in args)
    key = (kind, tuple(map(_key, arguments)), side, abel)
    with _new_waves:
        name = _names_by_rule.get(key)
        if name is None:
            # Each equation gives the multiplier of this atom and its right-hand side.
            name = _named(f"{kind}({', '.join(map(str, args))})", _PLAIN)
            name.complex_rule = _ComplexRule(
                kind, arguments, args, side, abel, conditions, equations, dependencies, norm
            )
            _names_by_rule[key] = name
    needs = frozenset({name.number}).union(*(arg.needs for arg in args))
    return Unknown(_one(name), {}, _PLAIN, needs=needs)


def complex_gamma(real: object, imag: object) -> tuple[Unknown, Unknown]:
    """Return real and imaginary parts of Gamma on Re s > 0 and the nonzero imaginary axis."""
    a, y = _parts(real, imag)
    if not _in_parts(a):
        _require(y**2 > 0, "Gamma on the imaginary axis needs a nonzero imaginary part")
        re, im = complex_gamma(1, y)
        # Gamma(1+iy) = iy Gamma(iy).
        return im * y / y**2 + a, -re * y / y**2 + a
    positive = _require(
        a > 0, "complex Gamma needs Re s > 0; for a nonzero imaginary argument pass 0 as Re s"
    )
    if not _in_parts(y):
        return analytic(a, "gamma") + y, y
    return (
        _component("gamma_re", (a, y), (positive,)),
        _component("gamma_im", (a, y), (positive,)),
    )


def gamma_integral(
    real: object,
    imag: object,
    b_real: object,
    b_imag: object,
    *,
    abel: bool = False,
    branch: Literal["principal"] = "principal",
) -> tuple[Unknown, Unknown]:
    """Integrate x**(s-1) exp(-b*x) on x > 0, as a pair of real formulas.

    Give the real and imaginary parts of s and b. Use the principal logarithm of b.
    Re s must be positive. For purely imaginary b, the ordinary integral requires
    Re s < 1 and b != 0. With abel=True take the limit from positive real damping.
    """
    if branch != "principal":
        raise ChemError("the Gamma integral uses the principal branch of log(b)")
    if type(abel) is not bool:
        raise ChemError("abel must be True or False")
    a, y, r, w = _parts(real, imag, b_real, b_imag)
    positive = _require(a > 0, "the Gamma integral needs Re s > 0 at zero")
    side = 0
    conditions: tuple[Claim, ...]
    # The contour is recorded with the atom, and its domain is replayed with every use.
    if (r == 0).proof() is not None:
        if (w > 0).proof() is not None:
            side = 1
        elif (-w > 0).proof() is not None:
            side = -1
        else:
            raise ChemError("the Gamma integral needs nonzero b with a known imaginary sign")
        conditions = (positive, r == 0, side * w > 0)
        if not abel:
            conditions += (
                _require(1 - a > 0, "the ordinary oscillatory integral needs Re s < 1 at infinity"),
            )
        angle = side * pi_angle / 2
    else:
        conditions = (
            positive,
            _require(r > 0, "the Gamma integral needs Re b > 0 or Re b = 0; Re b < 0 is excluded"),
        )
        angle = analytic(w / r, "atan")
    radius_log = (r**2 + w**2).logarithm() / 2
    # A proved r = 0 is enough for the branch, even when r is a symbolic expression.
    magnitude = (y * angle - a * radius_log).exponential()
    phase = -(a * angle + y * radius_log)
    c, d = cos(phase), sin(phase)
    re, im = complex_gamma(a, y)
    one = _parts(1)[0]
    args = (a, y, r, w)
    dependencies = (angle, radius_log, magnitude, c, d, re, im)
    real_part = _component(
        "gamma_integral_re",
        args,
        conditions,
        ((one, magnitude * (re * c - im * d)),),
        side=side,
        abel=abel,
        dependencies=dependencies,
        norm=magnitude**2 * (re**2 + im**2),
    )
    imag_part = _component(
        "gamma_integral_im",
        args,
        conditions,
        ((one, magnitude * (re * d + im * c)),),
        side=side,
        abel=abel,
        dependencies=dependencies,
    )
    real_name, imag_name = _alone(real_part), _alone(imag_part)
    assert real_name is not None and imag_name is not None
    real_name.complex_partner = imag_name.number
    return real_part, imag_part


def gamma_axis_norm(imag: object) -> Unknown:
    """Return |Gamma(i*y)| squared, with the recurrence and reflection identities for y != 0."""
    (y,) = _parts(imag)
    nonzero = _require(y**2 > 0, "Gamma reflection needs y != 0")
    re, im = complex_gamma(1, y)
    return _component(
        "gamma_axis_norm",
        (y,),
        (nonzero,),
        ((y**2, re**2 + im**2), (y * sinh(pi_angle * y), pi_angle)),
    )
