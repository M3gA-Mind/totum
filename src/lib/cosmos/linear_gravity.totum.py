"""The curvature of a small ripple on flat spacetime.

Write the metric as η + ε h in Cartesian coordinates (t, x, y, z), in units where G = c = 1.
The curvature coefficients at ε = 0 need two continuous derivatives of the symmetric ripple h.
The divergence needs three. The ten independent entries can have any smooth shape and no gauge
condition is imposed. If the first-order Einstein tensor is set equal to a multiple of the
stress tensor, its vanishing divergence requires a conserved source. See MTW §18.1 and Carroll,
Lecture Notes on General Relativity §6, equations (6.5) through (6.8),
https://arxiv.org/abs/gr-qc/9712019.

What the theorems prove, for every ripple of that kind:

- The first-order Riemann tensor of `linear_curvature` equals the textbook second-derivative
  formula, in all 256 entries, and has the Riemann symmetries.
- The first-order part of the exact Riemann tensor of `einstein_equations.Curvature`, for the
  metric η + ε h, equals `linear_curvature`'s Riemann in 21 entries: the independent ones under
  the Riemann symmetries. The symmetries of the exact tensor are assumed, not proved.
- The divergence of the first-order Einstein tensor vanishes.

What they do not prove: that the first-order parts of the exact Ricci, scalar and Einstein
curvature equal those of `linear_curvature`. That is an argument, set out in the docstring of
`linear_curvature`, and the program does not check it. The only theorem about contractions is
a product rule on abstract fields, with no `Curvature` in it.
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

    The Riemann coefficient is checked against `Curvature` in 21 entries, as the theorem
    `exact_riemann_has_the_linear_curvature_of_every_ripple` says. The Ricci, scalar and Einstein
    coefficients are not checked against `Curvature`. They rest on this argument, whose steps
    Totum does not check:

    1. The exact Riemann tensor vanishes at ε = 0, because the flat metric is constant.
    2. Each exact Riemann entry is ε times a function that is smooth in ε near zero, because
       its denominators come from the determinant, which is -1 there.
    3. The exact metric and inverse metric are smooth in ε, and equal η at ε = 0.
    4. Each summand of a contraction is a product of such factors, so its coefficient of ε
       is the value at zero of the smooth factors times the Riemann coefficient. The theorem
       `coefficient_of_a_product_with_a_factor_that_vanishes_at_zero` checks this product rule
       for abstract fields only.
    5. The coefficient of a sum is the sum of the coefficients.
    6. Lowering an index, the quadratic connection term and the trace term, as `Curvature`
       builds them, behave as this paragraph says. The code that does this is read, not
       compared with this function.
    7. The 235 Riemann entries not compared follow from the symmetries, which are assumed for
       the exact tensor.

    This function takes the same coefficient term by term. The connection starts at order ε.
    The quadratic connection term in Riemann has no first-order part. Riemann and Ricci vanish
    at zero, so contracting with the first-order inverse adds nothing, and the trace term in
    Einstein uses only the constant metric.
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
def coefficient_of_a_product_with_a_factor_that_vanishes_at_zero():
    """Give the coefficient of ε in a chain of products when the last factor is ε times a field.

    This is only algebra on abstract fields A, B, C and D of one unknown. It says that if
    R = ε B(ε), then the coefficient of ε in (a + ε A) R is a B(0), and likewise for the
    next two products with a second inverse factor and a metric factor and one half.

    It is the product rule behind the contractions in `linear_curvature`, and nothing else.
    `Curvature` does not appear, so this does not show that the exact Ricci, scalar or
    Einstein curvature has the coefficient that `linear_curvature` gives. The steps that
    would show it are listed in the docstring of `linear_curvature` and are not checked.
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
