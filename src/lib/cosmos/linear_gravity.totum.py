"""The curvature of a small ripple on flat spacetime.

Write the metric as η + ε h in Cartesian coordinates (t, x, y, z), in units where G = c = 1.
The curvature coefficients at ε = 0 need two continuous derivatives of the symmetric ripple h.
The divergence needs three. The ten independent entries can have any smooth shape and no gauge
condition is imposed. If the first-order Einstein tensor is set equal to a multiple of the
stress tensor, its vanishing divergence requires a conserved source. See MTW §18.1 and Carroll,
Lecture Notes on General Relativity §6, equations (6.5) through (6.8),
https://arxiv.org/abs/gr-qc/9712019.

What is proved, and what is not. `linear_curvature` is defined by the linearised formulas
below: the first-order Riemann tensor is built from the first-order connection, and Ricci and
Einstein from it with the flat metric. The theorems show that, for every ripple, this Riemann
tensor is the textbook second-derivative expression and that the divergence of its Einstein
tensor vanishes. That `linear_curvature` equals `first_order` of the exact `Curvature` of
`eta + eps * h` is checked for one closed-form diagonal ripple only, in the tests. It is not a
theorem for every ripple, because `Curvature` cannot yet differentiate metric entries that
contain field applications and `first_order` cannot yet take a formula that contains `partial`
steps. tinyhumansai/totum#626 tracks it.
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

    The result is defined by these formulas. Its equality with the first-order part of the
    exact Curvature is checked for one closed-form ripple, not proved for every ripple.

    On CPython 3.14, the full Curvature took 47 ms for the diagonal test h_tt = x**2
    and refused a diagonal field h_tt = F(t, x, y, z) in 3 ms. Its symbolic slope uses
    change, which refuses field applications. These timings exclude library loading.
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
def exact_riemann_has_the_linear_curvature_of_every_ripple():
    """Compare the 21 independent all-down Riemann entries for ten arbitrary smooth fields.

    Both tensors are antisymmetric in the first pair and in the last pair, and unchanged
    by exchanging the two pairs. For exact curvature these are the Levi-Civita Riemann
    symmetries, which are preserved by taking a coefficient. For linear curvature they follow
    from the textbook second-derivative formula, symmetry of h, and equality of mixed partials.
    """
    event = tuple(unknown(axis) for axis in ("t", "x", "y", "z"))
    eps = unknown("eps")
    h = _arbitrary_ripple(event, 2)
    family = ripple(h)

    def metric(t, x, y, z):
        """Use the same perturbation parameter at every coordinate."""
        return family(t, x, y, z, eps)

    coefficient = linear_curvature(h, event)
    with given(_gravity._determinant(metric(*event)) < 0):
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
