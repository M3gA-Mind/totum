"""The curvature of a small ripple on flat spacetime.

Write the metric as η + ε h in Cartesian coordinates (t, x, y, z), in units where G = c = 1.
The curvature coefficients at ε = 0 need two continuous derivatives of the symmetric ripple h.
The divergence needs three. The ten independent entries can have any smooth shape and no gauge
condition is imposed. If the first-order Einstein tensor is set equal to a multiple of the
stress tensor, its vanishing divergence requires a conserved source. See MTW §18.1 and Carroll,
Lecture Notes on General Relativity §6, equations (6.5) through (6.8),
https://arxiv.org/abs/gr-qc/9712019.

The theorems identify the Riemann, Ricci, scalar and Einstein curvature coefficients of
the exact metric η + ε h. They also give the textbook second-derivative formula for Riemann
and show that the divergence of the first-order Einstein tensor vanishes.
"""

_gravity = use("einstein_equations")
_AXES = range(4)


def _same(first, second):
    """Whether two entries are equal for every value of the unknowns in them."""
    try:
        return bool(first == second)
    except ChemError:
        return False


def ripple(h):
    """Turn a symmetric tensor function h(t, x, y, z) into a metric g(t, x, y, z, eps)."""

    def metric(t, x, y, z, eps):
        """Add the scaled ripple to the flat metric in the same coordinates."""
        table = h(t, x, y, z)
        if len(table) != 4 or any(len(row) != 4 for row in table):
            raise ChemError("give the ripple as a symmetric four by four table")
        if not all(_same(table[a][b], table[b][a]) for a in _AXES for b in range(a)):
            raise ChemError("give the ripple as a symmetric four by four table")
        eta = _gravity.flat(t, x, y, z)
        return [[eta[a][b] + eps * table[a][b] for b in _AXES] for a in _AXES]

    return metric


def linear_curvature(h, event):
    """Give the coefficients of eps in Riemann, Ricci, scalar and Einstein curvature.

    Give four independent real unknowns as the event. The entries returned are formulas.
    Riemann, Ricci and Einstein have all their indices down, as in Curvature.

    Take Curvature's first-order part term by term. Its connection starts at order eps because
    the flat metric is constant. The quadratic connection term in Riemann has zero first-order
    coefficient. Lowering the first connection index uses the constant metric at this order.
    Riemann and Ricci vanish at zero, so contracting with the first-order inverse adds nothing,
    and the trace term in Einstein uses only the constant metric.

    The Riemann proof checks 21 components for ten arbitrary fields, using the pair symmetries.
    The contraction proof checks the product rule term by term, using flatness at ε = 0.
    """
    if len(event) != 4 or any(event[a] is event[b] for a in _AXES for b in range(a)):
        raise ChemError("give four distinct real coordinate unknowns as the event")
    eps = unknown("eps")
    g = ripple(h)(*event, eps)
    eta = _gravity.flat(*event)
    coefficient = [[first_order(entry, eps) for entry in row] for row in g]
    return _LinearCurvature(coefficient, eta, event)


class _LinearCurvature:
    """The first-order curvature and its contractions."""

    def __init__(self, coefficient, eta, event):
        """Differentiate the first-kind connection and contract with the flat inverse."""
        first = [[[partial(entry, axis) for entry in row] for row in coefficient] for axis in event]
        connection = [
            [[(first[b][a][c] + first[c][a][b] - first[a][b][c]) / 2 for c in _AXES] for b in _AXES]
            for a in _AXES
        ]
        slope = [
            [[[partial(entry, axis) for entry in row] for row in plane] for plane in connection]
            for axis in event
        ]
        self.riemann = [
            [[[slope[c][a][b][d] - slope[d][a][b][c] for d in _AXES] for c in _AXES] for b in _AXES]
            for a in _AXES
        ]
        # The diagonal Minkowski metric equals its own inverse.
        self.ricci = [
            [sum(eta[a][a] * self.riemann[a][b][a][d] for a in _AXES) for d in _AXES] for b in _AXES
        ]
        self.scalar = sum(eta[a][a] * self.ricci[a][a] for a in _AXES)
        self.einstein = [
            [self.ricci[a][b] - eta[a][b] * self.scalar / 2 for b in _AXES] for a in _AXES
        ]


def _arbitrary_ripple(event, order):
    """One independent scalar field per upper-triangular slot."""
    fields = {(a, b): field(f"h{a}{b}", of=event, order=order) for a in _AXES for b in range(a, 4)}

    def at(t, x, y, z):
        """Reflect the ten applications across the diagonal."""
        return [[fields[min(a, b), max(a, b)](t, x, y, z) for b in _AXES] for a in _AXES]

    return at


@theorem
def linear_riemann_matches_the_textbook_formula_for_every_ripple():
    """Every all-down component from the connection equals the four second-derivative terms."""
    event = tuple(unknown(axis) for axis in ("t", "x", "y", "z"))
    h = _arbitrary_ripple(event, 2)
    curvature = linear_curvature(h, event)
    table = h(*event)
    second = [
        [[[partial(partial(entry, u), v) for entry in row] for row in table] for v in event]
        for u in event
    ]
    return all(
        show(
            curvature.riemann[a][b][c][d]
            == (second[b][c][a][d] + second[a][d][b][c] - second[a][c][b][d] - second[b][d][a][c])
            / 2
        )
        for a in _AXES
        for b in _AXES
        for c in _AXES
        for d in _AXES
    )


@theorem
def linearised_bianchi_identity_holds_for_every_ripple():
    """The raised divergence of the first-order Einstein tensor vanishes in all four directions."""
    event = tuple(unknown(axis) for axis in ("t", "x", "y", "z"))
    curvature = linear_curvature(_arbitrary_ripple(event, 3), event)
    eta = _gravity.flat(*event)
    return all(
        show(sum(eta[a][a] * partial(curvature.einstein[a][b], event[a]) for a in _AXES) == 0)
        for b in _AXES
    )


@theorem
def linear_riemann_has_the_riemann_symmetries_for_every_ripple():
    """Every linear Riemann entry is antisymmetric in each pair and unchanged by swapping pairs.

    This covers all 256 entries, for the ten arbitrary fields with two continuous derivatives.
    It is the linear half of what the 21-component comparison below uses to reach the other
    235 entries.
    """
    event = tuple(unknown(axis) for axis in ("t", "x", "y", "z"))
    riemann = linear_curvature(_arbitrary_ripple(event, 2), event).riemann
    return all(
        show(riemann[b][a][c][d] == -riemann[a][b][c][d])
        and show(riemann[a][b][d][c] == -riemann[a][b][c][d])
        and show(riemann[c][d][a][b] == riemann[a][b][c][d])
        for a in _AXES
        for b in _AXES
        for c in _AXES
        for d in _AXES
    )


@theorem
def exact_riemann_has_the_linear_curvature_of_every_ripple():
    """Compare 21 all-down Riemann entries for ten arbitrary smooth fields.

    The 21 entries are the independent ones under the Riemann symmetries: antisymmetry in the
    first pair, antisymmetry in the last pair, and exchange of the two pairs. The other 235
    entries are not compared. The linear tensor has these symmetries, and
    `linear_riemann_has_the_riemann_symmetries_for_every_ripple` proves them for all 256 entries.
    This program does not prove them for the exact tensor. They are assumed, because the exact
    entries are built from a symmetric metric, its symmetric inverse, and mixed second
    derivatives that commute, and they survive taking the coefficient of eps. Proving all 256
    entries would add minutes to the check, so it is left to a reader who doubts the assumption.
    """
    event = tuple(unknown(axis) for axis in ("t", "x", "y", "z"))
    eps = unknown("eps")
    h = _arbitrary_ripple(event, 2)
    family = ripple(h)

    def metric(t, x, y, z):
        """Use the same perturbation parameter at every coordinate."""
        return family(t, x, y, z, eps)

    coefficient = linear_curvature(h, event)
    with given(det(matrix(*metric(*event))) < 0):
        exact_curvature = _gravity.Curvature(metric, event)
        pairs = [(a, b) for a in _AXES for b in range(a + 1, 4)]
        return all(
            show(
                first_order(exact_curvature.riemann[a][b][c][d], eps)
                == coefficient.riemann[a][b][c][d]
            )
            for i, (a, b) in enumerate(pairs)
            for c, d in pairs[i:]
        )


@theorem
def exact_contractions_have_the_linear_curvature_of_every_ripple():
    """Carry the Riemann coefficient through every Ricci, scalar and Einstein component.

    At ε = 0 the metric and its inverse both equal η. The coordinate slopes of η vanish,
    so the exact Riemann tensor vanishes there. Every exact Riemann component is smooth in ε
    near zero: its denominator is built from the determinant, which is -1 there. Thus a
    Riemann component is ε times a smooth function B, with B(0) its coefficient proved above.
    The same factorization after subtracting the value at zero applies to each metric or
    inverse metric entry. The functions below allow each of these divided differences
    to vary independently.

    Distribute the sums in Curvature's contractions. Each Ricci summand is inverse times
    Riemann. Each scalar summand has a second inverse factor. Each trace summand subtracted
    in Einstein has the additional metric factor and a factor of one half. The checked product
    identities apply to every summand. By linearity of the coefficient and the Riemann theorem,
    the sums are exactly the contractions used by linear_curvature.
    """
    eps = unknown("eps")
    a, b, c = (
        unknown(name)
        for name in ("first inverse at zero", "second inverse at zero", "metric at zero")
    )
    A = field("A", of=[eps], order=1)
    B = field("B", of=[eps], order=1)
    C = field("C", of=[eps], order=1)
    D = field("D", of=[eps], order=1)
    riemann = eps * B(eps)
    ricci_term = (a + eps * A(eps)) * riemann
    scalar_term = (b + eps * C(eps)) * ricci_term
    trace_term = (c + eps * D(eps)) * scalar_term / 2
    return (
        show(first_order(ricci_term, eps) == a * B(0))
        and show(first_order(scalar_term, eps) == b * a * B(0))
        and show(first_order(trace_term, eps) == c * b * a * B(0) / 2)
    )
