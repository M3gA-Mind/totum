"""The curvature of a small ripple on flat spacetime.

Write the metric as η + ε h in Cartesian coordinates (t, x, y, z), in units where G = c = 1.
The curvature coefficients at ε = 0 need two continuous derivatives of the symmetric ripple h.
The divergence and the curvature of a gauge ripple need three derivatives of the underlying
fields. In Lorenz gauge the trace-reversed ripple obeys a wave equation; the theorems check the
identity behind it, and the step that the divergence terms vanish is not yet checked (see below).
The linearised Bianchi identity requires a conserved source when the Einstein tensor is set
equal to a multiple of the stress tensor. See MTW §18.1 and Carroll, Spacetime and Geometry
§7.2 and Lecture Notes on General Relativity §6, https://arxiv.org/abs/gr-qc/9712019.

The linear Riemann tensor equals the textbook formula. Both the exact and linear Riemann
tensors have the pair symmetries, and the Riemann, Ricci, scalar and Einstein coefficients
agree with the exact curvature. The first-order Einstein tensor has zero divergence.
The first-order Riemann tensor of a pure-gauge ripple vanishes, including Eddington's
coordinate waves of any slowness. The gauge theorems check the divergence terms relating
the Einstein tensor and wave operator, and the shift of that divergence by -□ξ.

The general Lorenz-gauge wave equation and reaching Lorenz gauge by a coordinate shift
need derivative premises in `given` (tinyhumansai/totum#629). `lorenz_wave_operator` checks
the needed vanishing terms for a supplied ripple. The dust example uses one closed-form
ripple.
"""

_gravity = use("einstein_equations")
_AXES = range(4)


def _same(first, second):
    """Whether two entries are equal for every value of the unknowns in them."""
    if first is second:
        return True
    try:
        return bool(first == second)
    except ChemError:
        return False


def ripple(h):
    """Turn a symmetric tensor function h(t, x, y, z) into a metric g(t, x, y, z, eps)."""

    def metric(t, x, y, z, eps):
        """Add the scaled ripple to the flat metric in the same coordinates."""
        table = _ripple_table(h, (t, x, y, z))
        eta = _gravity.flat(t, x, y, z)
        return [[eta[a][b] + eps * table[a][b] for b in _AXES] for a in _AXES]

    return metric


def _ripple_table(h, event):
    """Read and check a symmetric four by four ripple."""
    table = h(*event)
    if len(table) != 4 or any(len(row) != 4 for row in table):
        raise ChemError("give the ripple as a symmetric four by four table")
    if not all(_same(table[a][b], table[b][a]) for a in _AXES for b in range(a)):
        raise ChemError("give the ripple as a symmetric four by four table")
    return table


def _check_event(event):
    """Require four distinct coordinate slots before differentiating."""
    if len(event) != 4 or any(event[a] is event[b] for a in _AXES for b in range(a)):
        raise ChemError("give four distinct real coordinate unknowns as the event")


def gauge_ripple(xi):
    """Return a ripple with entries ∂_a ξ_b + ∂_b ξ_a.

    Give four covector component functions of (t, x, y, z). Evaluate the ripple on four
    distinct real coordinate unknowns. Its curvature needs three continuous derivatives
    of the component functions.
    """
    if len(xi) != 4:
        raise ChemError("give four covector component functions for the gauge ripple")

    def h(t, x, y, z):
        """Differentiate the covector and add its transposed derivative."""
        event = (t, x, y, z)
        _check_event(event)
        values = [component(*event) for component in xi]
        slopes = [[partial(values[b], event[a]) for b in _AXES] for a in _AXES]
        symmetric = {(a, b): slopes[a][b] + slopes[b][a] for a in _AXES for b in range(a, 4)}
        return [[symmetric[min(a, b), max(a, b)] for b in _AXES] for a in _AXES]

    return h


def linear_curvature(h, event):
    """Give the coefficients of eps in Riemann, Ricci, scalar and Einstein curvature.

    Give four independent real unknowns as the event. The entries returned are formulas.
    Riemann, Ricci and Einstein have all their indices down, as in Curvature.
    The result's metric is the flat background used in the first-order stress tensor.

    The exact metric and inverse equal the Minkowski metric at eps = 0, where the exact
    Riemann tensor vanishes. The exact connection products have zero first coefficient
    there. The theorem for Riemann compares the 21 independent entries, and the exact and
    linear symmetries cover the rest. The contractions theorem compares every Ricci and
    Einstein entry and the scalar, using checked sum and product rules on the arithmetic
    that builds Curvature. Its first-order trace term uses the flat metric.
    """
    _check_event(event)
    # The family η + ε h is affine in ε. Its coefficient is h even when h contains
    # coordinate derivatives, as it does for a gauge ripple.
    return _LinearCurvature(_ripple_table(h, event), _gravity.flat(*event), event)


class _LinearCurvature:
    """The first-order curvature and its contractions."""

    def __init__(self, coefficient, eta, event):
        """Differentiate the first-kind connection and contract with the flat inverse."""
        self.metric = eta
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


def trace_reversed(h, event):
    """Give h̄_ab = h_ab - η_ab tr(h)/2 for a symmetric ripple in Cartesian coordinates."""
    _check_event(event)
    table, eta = _ripple_table(h, event), _gravity.flat(*event)
    trace = sum(eta[a][a] * table[a][a] for a in _AXES)
    return [[table[a][b] - eta[a][b] * trace / 2 for b in _AXES] for a in _AXES]


def _divergence(table, eta, event):
    """Raise the derivative index with the inverse flat metric and contract the first slot."""
    return [sum(eta[a][a] * partial(table[a][b], event[a]) for a in _AXES) for b in _AXES]


def _box(formula, eta, event):
    """Apply the Cartesian wave operator -∂_t² + ∂_x² + ∂_y² + ∂_z²."""
    return sum(eta[a][a] * partial(partial(formula, event[a]), event[a]) for a in _AXES)


def _lorenz_data(h, event):
    """Build the divergence and its first derivatives and keep the trace reversal."""
    bar, eta = trace_reversed(h, event), _gravity.flat(*event)
    divergence = _divergence(bar, eta, event)
    slope = [[partial(divergence[b], axis) for b in _AXES] for axis in event]
    return bar, divergence, slope


def lorenz_wave_operator(h, event):
    """Give □ h̄ for a twice continuously differentiable ripple in Lorenz gauge.

    Check that the divergence of h̄ and its first derivatives vanish at the supplied
    event under the current assumptions. In Lorenz gauge they vanish throughout the domain.
    """
    bar, divergence, slope = _lorenz_data(h, event)
    if not all(_same(entry, 0) for entry in divergence + [v for row in slope for v in row]):
        raise ChemError(
            "the wave form requires the Lorenz condition and its first derivatives to vanish"
        )
    eta = _gravity.flat(*event)
    return [[_box(bar[a][b], eta, event) for b in _AXES] for a in _AXES]


@theorem
def pure_gauge_ripples_have_no_curvature():
    """For every C³ covector ξ, every first-order Riemann component of its gauge ripple is zero."""
    event = tuple(unknown(axis) for axis in ("t", "x", "y", "z"))
    xi = tuple(field(f"xi{a}", of=event, order=3) for a in _AXES)
    curvature = linear_curvature(gauge_ripple(xi), event)
    return all(
        show(entry == 0)
        for cube in curvature.riemann
        for plane in cube
        for row in plane
        for entry in row
    )


@theorem
def einstein_tensor_and_wave_operator_differ_by_divergence_terms():
    """For every C² ripple, 2 G¹_ab + □h̄_ab = ∂_a D_b + ∂_b D_a - η_ab ∂^c D_c.

    Here D_b = ∂^a h̄_ab is the divergence of the trace-reversed ripple, and □ is the flat wave
    operator -∂_t² + ∇² in coordinates with c = 1. Both sides are checked as formulas in the
    ten independent second-derivative fields of h, for all sixteen components.

    What follows, and what is not checked. If the Lorenz condition D_b = 0 holds on a
    neighborhood, the first derivatives of D vanish there, so the right side is zero and
    G¹_ab = -□h̄_ab/2. In vacuum that is □h̄_ab = 0. Totum does not check this last step:
    it needs a premise about derivatives of D, and a `given` cannot yet state one. That is
    tinyhumansai/totum#629. `lorenz_wave_operator` carries it out for one ripple at a time,
    refusing a ripple whose divergence and its first derivatives are not zero.
    """
    event = tuple(unknown(axis) for axis in ("t", "x", "y", "z"))
    h = _arbitrary_ripple(event, 2)
    bar, _, slope = _lorenz_data(h, event)
    eta = _gravity.flat(*event)
    einstein = linear_curvature(h, event).einstein
    wave = [[_box(bar[a][b], eta, event) for b in _AXES] for a in _AXES]
    contraction = sum(eta[a][a] * slope[a][a] for a in _AXES)
    return all(
        show(2 * einstein[a][b] + wave[a][b] == slope[a][b] + slope[b][a] - eta[a][b] * contraction)
        for a in _AXES
        for b in _AXES
    )


@theorem
def linear_riemann_has_the_riemann_symmetries_for_every_ripple():
    """Every linear Riemann entry is antisymmetric in each pair and unchanged by swapping pairs.

    This covers all 256 entries, for the ten arbitrary fields with two continuous derivatives.
    Together with the exact symmetries, this extends the 21 comparisons to all entries.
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
def the_gauge_change_shifts_the_divergence_by_box_xi():
    """For every C² ripple h and C² covector ξ, subtracting the gauge ripple of ξ from h changes
    the divergence of h̄ from D_b to D_b - □ξ_b.

    This is the transformation law of the divergence, checked as a formula for all four
    components.

    What follows, and what is not checked. If ξ solves □ξ_b = D_b, the new divergence is
    zero, so the new ripple is in Lorenz gauge. Totum does not check that step: the premise
    □ξ_b = D_b is an equation between derivatives, which a `given` cannot yet state
    (tinyhumansai/totum#629). Neither does it check that such a ξ exists; that is the
    solvability of a wave equation with a source.
    """
    event = tuple(unknown(axis) for axis in ("t", "x", "y", "z"))
    h = _arbitrary_ripple(event, 2)
    xi = tuple(field(f"xi{a}", of=event, order=2) for a in _AXES)
    gauge = gauge_ripple(xi)
    eta = _gravity.flat(*event)
    before = _divergence(trace_reversed(h, event), eta, event)
    boxes = [_box(component(*event), eta, event) for component in xi]

    def shifted(*point):
        """Apply the coordinate change with the minus sign."""
        original, shift = h(*point), gauge(*point)
        return [[original[a][b] - shift[a][b] for b in _AXES] for a in _AXES]

    after = _divergence(trace_reversed(shifted, event), eta, event)
    return all(show(after[b] == before[b] - boxes[b]) for b in _AXES)


@theorem
def a_gauge_wave_of_any_slowness_is_transported_and_flat():
    """A C³ profile of t - k z gives a gauge ripple whose entries obey k ∂_t + ∂_z = 0.

    So each entry is a function of t - k z, and for k ≠ 0 it travels along z at the signed
    coordinate speed v = 1/k. The theorem holds for an unknown k, so every speed is covered,
    including speeds above 1. The first-order Riemann tensor of the ripple vanishes, so the
    wave carries no curvature. Eddington's coordinate waves have no physical propagation speed.
    See Eddington (1922), https://doi.org/10.1098/rspa.1922.0085.

    Not checked: that the entries are functions of t - k z alone, which is read from the
    transport equation, and that v = 1/k. Both are standard facts about the equation.
    """
    event = tuple(unknown(axis) for axis in ("t", "x", "y", "z"))
    t, _, _, z = event
    slowness = unknown("k", description="reciprocal of the signed coordinate speed")
    profile = field("profile", of=[t], order=3)

    def traveling(t, x, y, z):
        """Write the phase t - z/v as t - k*z."""
        return profile(t - slowness * z)

    h = gauge_ripple((traveling, lambda *_: 0, lambda *_: 0, lambda *_: 0))
    curvature = linear_curvature(h, event)
    transport = all(
        show(slowness * partial(entry, t) + partial(entry, z) == 0)
        for row in h(*event)
        for entry in row
    )
    flat = all(
        show(entry == 0)
        for cube in curvature.riemann
        for plane in cube
        for row in plane
        for entry in row
    )
    return transport and flat


@theorem
def the_wave_equation_with_matter_holds_for_a_constant_dust_ripple():
    """For dust at rest with constant density, □ h̄_ab = -16π T_ab and G¹_ab = 8π T_ab agree.

    The ripple h = diag(-d x²/2, ...) of the unknown density d (scaled by 8π, as in
    matter_tells_space_how_to_curve) is in Lorenz gauge: `lorenz_wave_operator` refuses it
    otherwise. The theorem checks that the real first-order Einstein tensor of this ripple
    equals the scaled dust stress in all sixteen components, and that the real wave operator
    on its trace reversal equals -2 times that stress in all sixteen components. At first
    order the stress uses the flat metric.

    This is one closed-form ripple, not a theorem for every ripple. That Lorenz gauge makes
    G¹ = -□h̄/2 for every ripple is the step that needs derivative premises
    (tinyhumansai/totum#629); see
    `einstein_tensor_and_wave_operator_differ_by_divergence_terms`.
    """
    event = tuple(unknown(axis) for axis in ("t", "x", "y", "z"))
    # At rest, scaled dust has just its time-time stress component. Trace-reversing
    # the diagonal h below yields h̄_tt = -density*x² and zero spatial components.
    density = unknown("density_times_8pi")
    motion = (-1, 0, 0, 0)

    def h(t, x, y, z):
        """Give the diagonal ripple of a constant dust source at rest."""
        return [[-density * x**2 / 2 if a == b else 0 for b in _AXES] for a in _AXES]

    curvature = linear_curvature(h, event)
    wave = lorenz_wave_operator(h, event)
    return _gravity.matter_tells_space_how_to_curve(curvature, density, 0, motion) and all(
        show(wave[a][b] == -2 * density * motion[a] * motion[b]) for a in _AXES for b in _AXES
    )


def _exact_ripple():
    """Build the exact metric family on ten arbitrary fields and one amplitude."""
    event = tuple(unknown(axis) for axis in ("t", "x", "y", "z"))
    eps = unknown("eps")
    h = _arbitrary_ripple(event, 2)
    family = ripple(h)

    def metric(t, x, y, z):
        """Use the same perturbation parameter at every coordinate."""
        return family(t, x, y, z, eps)

    return event, eps, h, metric


@theorem
def exact_riemann_has_the_riemann_symmetries_for_every_ripple():
    """Check the exact all-down symmetries by reducing each entry to an ordered pair of pairs.

    Each sign or exchange moves the indices toward the 21 ordered representatives.
    Entries with a repeated index in a pair vanish. The exact metric has negative determinant.
    """
    event, _, _, metric = _exact_ripple()
    with given(det(matrix(*metric(*event))) < 0):
        riemann = _gravity.Curvature(metric, event).riemann
        for a in _AXES:
            for b in _AXES:
                for c in _AXES:
                    for d in _AXES:
                        entry = riemann[a][b][c][d]
                        if a == b or c == d:
                            show(entry == 0)
                        elif a > b:
                            show(entry == -riemann[b][a][c][d])
                        elif c > d:
                            show(entry == -riemann[a][b][d][c])
                        elif (a, b) > (c, d):
                            show(entry == riemann[c][d][a][b])
        return True


@theorem
def exact_riemann_has_the_linear_curvature_of_every_ripple():
    """Check the flat values and compare the 21 independent Riemann coefficients."""
    event, eps, h, metric = _exact_ripple()
    coefficient = linear_curvature(h, event)
    eta = _gravity.flat(*event)
    determinant = det(matrix(*metric(*event)))
    show(first_order(determinant, eps, factored=True).value == -1)
    with given(determinant < 0):
        exact_curvature = _gravity.Curvature._factored_at_zero(metric, event, eps)
        pairs = [(a, b) for a in _AXES for b in range(a + 1, 4)]
        return all(
            show(exact_curvature.metric[a][b].value == eta[a][b])
            and show(exact_curvature.inverse[a][b].value == eta[a][b])
            for a in _AXES
            for b in _AXES
        ) and all(
            show(exact_curvature.riemann[a][b][c][d].value == 0)
            and show(
                exact_curvature.riemann[a][b][c][d].coefficient == coefficient.riemann[a][b][c][d]
            )
            for i, (a, b) in enumerate(pairs)
            for c, d in pairs[i:]
        )


@theorem
def exact_contractions_have_the_linear_curvature_of_every_ripple():
    """Check every Ricci and Einstein coefficient and the scalar coefficient of Curvature."""
    event, eps, h, metric = _exact_ripple()
    coefficient = linear_curvature(h, event)
    with given(det(matrix(*metric(*event))) < 0):
        curvature = _gravity.Curvature._factored_at_zero(metric, event, eps)
        return (
            all(
                show(curvature.ricci[a][b].coefficient == coefficient.ricci[a][b])
                for a in _AXES
                for b in _AXES
            )
            and show(curvature.scalar.coefficient == coefficient.scalar)
            and all(
                show(curvature.einstein[a][b].coefficient == coefficient.einstein[a][b])
                for a in _AXES
                for b in _AXES
            )
        )
