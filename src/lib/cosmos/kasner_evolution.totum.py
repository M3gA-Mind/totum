"""Check a numerical vacuum Einstein evolution in the expanding axisymmetric Kasner model.

Use proper time (unit lapse and zero shift) and diagonal, homogeneous spatial slices on a
periodic three-torus. The scale factors start at one. Write the directional logarithmic
rates as Hx, Hy = Hz, their sum as S, and Hy - Hx as D. In units G = c = 1 the spatial
Ricci equations give S' = -S² and D' = -SD. The Hamiltonian constraint is
G_tt = (S² - D²)/3, and all momentum constraints vanish by homogeneity. On the branch
S, D > 0 the constraint gives D = S. With exact initial trace s > 0, the vacuum trace
is s/(1 + st), with scale factors (1 + st) to the powers -1/3, 2/3, 2/3.

The input is a finite table of exact (time, S, D) nodes. Its piecewise linear reconstruction
defines the continuum residual; both one-sided values at time steps are covered. There is
no spatial discretization. The comparison observable is Hy at the last supplied proper time.
"""

from itertools import pairwise as _pairwise

_einstein = use("einstein_equations")


def _flow(value, time):
    """The exact trace flow starting at a positive value."""
    return value / (1 + time * value)


def _product_controls(x, y, u, v):
    """Quadratic Bernstein coefficients of the product of two affine functions."""
    return x * u, (x * v + y * u) / 2, y * v


def check_expansion(initial_trace, nodes):
    """Bound the final transverse expansion and audit the reconstructed vacuum equations.

    Give a positive exact initial trace and at least two (time, trace, shear difference)
    triples. Time starts at zero and strictly increases. Both rates stay strictly positive.
    Returns expansion and its absolute error bound, the uniform absolute trace_residual,
    shear_residual and Hamiltonian constraint, and three trace error contributions
    initial_error, step_defect and discretization. Residuals and constraint have units
    of inverse time squared; expansion, error and the contributions have units of inverse time.
    """
    initial_trace = exact(initial_trace)
    if initial_trace <= 0:
        raise ChemError("give a positive initial trace for expanding Kasner evolution")
    if not isinstance(nodes, (list, tuple)) or len(nodes) < 2:
        raise ChemError("give at least two Kasner time nodes")
    if any(not isinstance(row, (list, tuple)) or len(row) != 3 for row in nodes):
        raise ChemError("each Kasner node must give time, trace and shear difference")
    rows = [tuple(exact(value) for value in row) for row in nodes]
    if rows[0][0] != 0:
        raise ChemError("Kasner time nodes must start at zero")
    if any(trace <= 0 or shear <= 0 for _, trace, shear in rows):
        raise ChemError("Kasner nodes must have positive trace and shear difference")

    initial_error = abs(rows[0][1] - initial_trace)
    step_defect = discretization = trace_residual = shear_residual = constraint = 0
    for (start, trace, shear), (end, next_trace, next_shear) in _pairwise(rows):
        step = end - start
        if step <= 0:
            raise ChemError("Kasner node times must strictly increase")
        trace_slope = (next_trace - trace) / step
        shear_slope = (next_shear - shear) / step
        trace_square = _product_controls(trace, next_trace, trace, next_trace)
        shear_square = _product_controls(shear, next_shear, shear, next_shear)
        mixed = _product_controls(trace, next_trace, shear, next_shear)
        # The Bernstein weights are nonnegative and sum to one over the entire step.
        trace_residual = max(trace_residual, *(abs(trace_slope + a) for a in trace_square))
        shear_residual = max(shear_residual, *(abs(shear_slope + a) for a in mixed))
        constraint = max(
            constraint, *(abs(a - b) / 3 for a, b in zip(trace_square, shear_square, strict=True))
        )

        # The exact flow contracts trace errors. The Euler defect at the left node and
        # the exact-flow correction to Euler therefore accumulate additively.
        step_defect += step * abs(trace_slope + trace**2)
        discretization += step**2 * trace**3

    _, trace, shear = rows[-1]
    # Hy = 2 S / 3 + (D - S) / 3 and |D - S| / 3 = |G_tt| / (S + D).
    error = 2 * (initial_error + step_defect + discretization) / 3 + constraint / (trace + shear)
    return thing(
        "Kasner expansion check",
        expansion=(trace + shear) / 3,
        error=error,
        trace_residual=trace_residual,
        shear_residual=shear_residual,
        constraint=constraint,
        initial_error=initial_error,
        step_defect=step_defect,
        discretization=discretization,
    )


@theorem
def exact_trace_flow_controls_each_time_step():
    """Check the trace solution, contraction identity and Euler correction."""
    s, v, h, slope = (unknown(name) for name in ("s", "v", "h", "slope"))
    with given(s > 0, v > 0, h >= 0, example=[s == 1, v == 2, h == 1, slope == -4]):
        after = _flow(s, h)
        return (
            show(partial(after, h) == -(after**2))
            and show(after > 0)
            and show(_flow(v, h) - after == (v - s) / ((1 + h * v) * (1 + h * s)))
            and show((1 + h * v) * (1 + h * s) >= 1)
            and show(v + h * slope - _flow(v, h) == h * (slope + v**2) - h**2 * v**3 / (1 + h * v))
            and show(1 + h * v >= 1)
        )


@theorem
def reconstructed_rates_give_the_vacuum_residuals():
    """Compare the reduced equations with full curvature for an off-shell metric jet."""
    trace, shear = exact(3), exact(1)
    trace_rate, shear_rate = exact(-3), exact(-4)
    x, y = (trace - 2 * shear) / 3, (trace + shear) / 3
    dx, dy = (trace_rate - 2 * shear_rate) / 3, (trace_rate + shear_rate) / 3

    def metric(t, _x, _y, _z):
        # At t = 0, scale factors are one and their logarithmic rates have the given jets.
        a, b = 1 + x * t + (dx + x**2) * t**2 / 2, 1 + y * t + (dy + y**2) * t**2 / 2
        return [[-1, 0, 0, 0], [0, a**2, 0, 0], [0, 0, b**2, 0], [0, 0, 0, b**2]]

    curvature = _einstein.Curvature(metric, (0, 0, 0, 0))
    rx, ry, rz = (curvature.ricci[i][i] for i in (1, 2, 3))
    return (
        rx + ry + rz == trace_rate + trace**2
        and ry - rx == shear_rate + trace * shear
        and curvature.einstein[0][0] == (trace**2 - shear**2) / 3
        and all(curvature.einstein[0][i] == 0 for i in (1, 2, 3))
    )
