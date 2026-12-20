"""The curvature of a small ripple on flat spacetime.

Write the metric as η + ε h in Cartesian coordinates (t, x, y, z), in units where G = c = 1.
The curvature coefficients at ε = 0 need two continuous derivatives of the symmetric ripple h.
The divergence and the curvature of a gauge ripple need three derivatives of the underlying
fields. In Lorenz gauge the trace-reversed ripple obeys a wave equation. The linearised Bianchi
identity requires a conserved source when the Einstein tensor is set equal to a multiple of the
stress tensor. See MTW §18.1 and Carroll, Spacetime and Geometry §7.2 and Lecture Notes on
General Relativity §6,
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
def lorenz_gauge_turns_einsteins_equations_into_the_wave_equation():
    """For every C² ripple, Lorenz gauge gives G¹_ab = -□ h̄_ab/2.

    The condition ∂^a h̄_ab = 0 holds on a neighborhood, so its first derivatives vanish.
    The proof first checks the derivative identity, then uses its values in a pointwise
    algebraic implication.
    In vacuum this is equivalent to □ h̄_ab = 0. The flat operator is -∂_t² + ∇² in
    coordinates with c = 1, or -∂_t²/c² + ∇² in ordinary time, so the speed is c.
    """
    event = tuple(unknown(axis) for axis in ("t", "x", "y", "z"))
    h = _arbitrary_ripple(event, 2)
    bar, _, slope = _lorenz_data(h, event)
    eta = _gravity.flat(*event)
    einstein = linear_curvature(h, event).einstein
    wave = [[_box(bar[a][b], eta, event) for b in _AXES] for a in _AXES]
    contraction = sum(eta[a][a] * slope[a][a] for a in _AXES)

    # Keeping the divergence terms also checks which terms the Lorenz condition removes.
    identity = all(
        show(2 * einstein[a][b] + wave[a][b] == slope[a][b] + slope[b][a] - eta[a][b] * contraction)
        for a in _AXES
        for b in _AXES
    )
    component = unknown("G", description="an Einstein tensor component at the event")
    box = unknown("box", description="the wave operator on the corresponding component of h bar")
    correction = unknown(
        "correction", description="the divergence-derivative correction in the checked identity"
    )
    with given(2 * component + box == correction, correction == 0):
        return identity and show(component == -box / 2)


@theorem
def a_supplied_gauge_solution_reaches_lorenz_gauge():
    """Subtract the gauge ripple of ξ to reach Lorenz gauge when □ ξ_b = ∂^a h̄_ab.

    The existence of a smooth solution ξ of that PDE is given. This theorem checks the
    implication for any supplied solution, at every point where the PDE holds. It checks
    the transformation law for the divergence before applying the pointwise PDE premise.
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
    identity = all(show(after[b] == before[b] - boxes[b]) for b in _AXES)
    old_divergence = unknown("old_divergence", description="one component of the old divergence")
    new_divergence = unknown("new_divergence", description="the corresponding new divergence")
    box = unknown("box_xi", description="the wave operator on that component of xi")
    with given(new_divergence == old_divergence - box, box == old_divergence):
        return identity and show(new_divergence == 0)


@theorem
def gauge_waves_move_at_any_speed_and_carry_no_curvature():
    """A C³ profile of t - z/v travels along z at any nonzero signed coordinate speed v.

    Its first-order Riemann tensor vanishes. Eddington's coordinate waves have no physical
    propagation speed. See Eddington (1922), https://doi.org/10.1098/rspa.1922.0085.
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
    speed = unknown("v", description="signed coordinate speed along z")
    time_slope = unknown("time_slope", description="time derivative of a ripple component")
    space_slope = unknown("space_slope", description="z derivative of the same ripple component")
    with given(
        slowness * speed == 1,
        slowness * time_slope + space_slope == 0,
        example=[slowness == 1, speed == 1, time_slope == 0, space_slope == 0],
    ):
        return transport and flat and show(time_slope + speed * space_slope == 0)


@theorem
def the_lorenz_wave_equation_with_matter():
    """In Lorenz gauge, □ h̄_ab = -16π T_ab is equivalent to G¹_ab = 8π T_ab.

    For a perfect fluid, use the density and pressure scaled by 8π as in
    matter_tells_space_how_to_curve. At first order the stress uses the flat metric.
    The equivalence is pointwise and uses the same Lorenz condition as in vacuum.
    """
    event = tuple(unknown(axis) for axis in ("t", "x", "y", "z"))
    component = unknown("G", description="one first-order Einstein tensor component")
    box = unknown("box", description="the wave operator on that trace-reversed component")
    scaled_stress = unknown("scaled_stress", description="8 pi times the corresponding stress")
    with given(component == -box / 2):
        with given(component == scaled_stress):
            forward = show(box == -2 * scaled_stress)
        with given(box == -2 * scaled_stress):
            backward = show(component == scaled_stress)

    # At rest, scaled dust has just its time-time stress component. Trace-reversing
    # the diagonal h below yields h̄_tt = -density*x² and zero spatial components.
    density = unknown("density_times_8pi")

    def h(t, x, y, z):
        """Give the diagonal ripple of a constant dust source at rest."""
        return [[-density * x**2 / 2 if a == b else 0 for b in _AXES] for a in _AXES]

    curvature = linear_curvature(h, event)
    wave = lorenz_wave_operator(h, event)
    return (
        forward
        and backward
        and _gravity.matter_tells_space_how_to_curve(curvature, density, 0, (-1, 0, 0, 0))
        and show(wave[0][0] == -2 * density)
    )
