"""The curvature of a small ripple on flat spacetime.

Write the metric as η + ε h in Cartesian coordinates (t, x, y, z), in units where G = c = 1.
The curvature coefficients at ε = 0 need two continuous derivatives of the symmetric ripple h.
The divergence and the curvature of a gauge ripple need three derivatives of the underlying
fields. In Lorenz gauge the trace-reversed ripple obeys a wave equation under the
first-order Einstein equation with matter.
The linearised Bianchi identity requires a conserved source when the Einstein tensor is set
equal to a multiple of the stress tensor. See MTW §18.1 and Carroll, Spacetime and Geometry
§7.2 and Lecture Notes on General Relativity §6, https://arxiv.org/abs/gr-qc/9712019.

What is proved, and what is not. `linear_curvature` is defined by the linearised formulas
below: the first-order Riemann tensor is built from the first-order connection, and Ricci and
Einstein from it with the flat metric.

What the theorems prove, for every ripple of that kind:

- The first-order Riemann tensor of `linear_curvature` equals the textbook second-derivative
  formula, in all 256 entries, and has the Riemann symmetries.
- The first-order part of the exact Riemann tensor of `einstein_equations.Curvature`, for the
  metric η + ε h, equals `linear_curvature`'s Riemann in 21 entries: the independent ones under
  the Riemann symmetries. The symmetries of the exact tensor are assumed, not proved.
- The divergence of the first-order Einstein tensor vanishes.
- The first-order Riemann tensor of every pure-gauge ripple vanishes, including Eddington's
  coordinate waves of any slowness.
- The identity 2 G¹ + □h̄ = (divergence terms) for the Einstein tensor and the wave operator on
  the trace-reversed ripple, and the law that a gauge shift changes the divergence by -□ξ.
- Given vanishing divergence derivatives, G¹ = -□h̄/2. Given the first-order
  field equation, this gives the wave equation with matter.
- Given a shift that solves □ξ = D, the shifted divergence vanishes. A shift with vanishing
  first derivatives of its transport residual gives a transported gauge ripple.

What they do not prove:

- That the first-order parts of the exact Ricci, scalar and Einstein curvature equal those of
  `linear_curvature`. That is an argument, set out in the docstring of `linear_curvature`, and
  the program does not check it. The only theorem about contractions is a product rule on
  abstract fields, with no `Curvature` in it. They are compared with the exact curvature in a
  test for one closed-form diagonal ripple only.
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


def _lorenz_premises(slope, a, b):
    """Take the divergence derivatives that enter this Einstein component."""
    if a == b:
        return tuple(slope[c][c] == 0 for c in _AXES)
    return slope[a][b] == 0, slope[b][a] == 0


@theorem
def lorenz_gauge_turns_einsteins_equations_into_the_wave_equation():
    """In Lorenz gauge, G¹_ab = -□h̄_ab/2 for every C² ripple.

    Each off-diagonal claim uses ∂_a D_b = ∂_b D_a = 0 at the event. Each diagonal
    claim uses ∂_c D_c = 0 for each c. These premises hold wherever the divergence D
    vanishes on a neighborhood.
    """
    event = tuple(unknown(axis) for axis in ("t", "x", "y", "z"))
    h = _arbitrary_ripple(event, 2)
    bar, _, slope = _lorenz_data(h, event)
    eta = _gravity.flat(*event)
    einstein = linear_curvature(h, event).einstein
    for a in _AXES:
        for b in _AXES:
            wave = _box(bar[a][b], eta, event)
            with given(*_lorenz_premises(slope, a, b)):
                show(2 * einstein[a][b] == -wave)
    return True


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


def _gauge_divergences():
    """Build the original divergence, the wave operator of the shift and the shifted divergence."""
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
    return before, boxes, after


@theorem
def the_gauge_change_shifts_the_divergence_by_box_xi():
    """For every C² ripple h and C² covector ξ, subtracting the gauge ripple of ξ from h changes
    the divergence of h̄ from D_b to D_b - □ξ_b.

    This is the transformation law of the divergence, checked as a formula for all four
    components.

    """
    before, boxes, after = _gauge_divergences()
    return all(show(after[b] == before[b] - boxes[b]) for b in _AXES)


@theorem
def a_supplied_gauge_solution_reaches_lorenz_gauge():
    """If □ξ_b = D_b at the event, subtracting the gauge ripple makes the new D_b zero there.

    Apply this at every event where the supplied ξ solves the wave equation with source D.
    The claim assumes a supplied solution of that wave equation.
    """
    before, boxes, after = _gauge_divergences()
    for b in _AXES:
        with given(boxes[b] == before[b]):
            show(after[b] == 0)
    return True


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
def the_gauge_ripple_inherits_transport():
    """A covector transported on a neighborhood gives a gauge ripple obeying the same transport.

    The covector has two continuous derivatives. For constant k, the claim for each
    component assumes that the two relevant first derivatives of (k ∂_t + ∂_z)ξ
    vanish at the event.
    """
    event = tuple(unknown(axis) for axis in ("t", "x", "y", "z"))
    t, _, _, z = event
    k = unknown("k")
    xi = tuple(field(f"xi{a}", of=event, order=2) for a in _AXES)

    def transport(formula):
        """Apply the constant transport operator along the t and z coordinates."""
        return k * partial(formula, t) + partial(formula, z)

    residuals = [transport(component(*event)) for component in xi]
    h = gauge_ripple(xi)(*event)
    for a in _AXES:
        for b in _AXES:
            wave = transport(h[a][b])
            with given(
                partial(residuals[a], event[b]) == 0,
                partial(residuals[b], event[a]) == 0,
            ):
                show(wave == 0)
    return True


@theorem
def the_lorenz_wave_equation_with_matter():
    """If G¹_ab = 8π T_ab in Lorenz gauge, then □h̄_ab = -16π T_ab.

    Assume a C² ripple, the same vanishing divergence derivatives as in the Lorenz
    reduction, and the first-order field equation at the event. Write each symmetric
    source entry as 8π T_ab.
    """
    event = tuple(unknown(axis) for axis in ("t", "x", "y", "z"))
    h = _arbitrary_ripple(event, 2)
    bar, _, slope = _lorenz_data(h, event)
    eta = _gravity.flat(*event)
    einstein = linear_curvature(h, event).einstein
    stress = {(a, b): unknown(f"scaled stress {a}{b}") for a in _AXES for b in range(a, 4)}
    for a in _AXES:
        for b in _AXES:
            source = stress[min(a, b), max(a, b)]
            wave = _box(bar[a][b], eta, event)
            with given(*_lorenz_premises(slope, a, b), einstein[a][b] == source):
                show(wave == -2 * source)
    return True


@theorem
def the_wave_equation_with_matter_holds_for_a_constant_dust_ripple():
    """For dust at rest with constant density, □ h̄_ab = -16π T_ab and G¹_ab = 8π T_ab agree.

    The ripple h = diag(-d x²/2, ...) of the unknown density d (scaled by 8π, as in
    matter_tells_space_how_to_curve) is in Lorenz gauge: `lorenz_wave_operator` refuses it
    otherwise. The theorem checks that the real first-order Einstein tensor of this ripple
    equals the scaled dust stress in all sixteen components, and that the real wave operator
    on its trace reversal equals -2 times that stress in all sixteen components. At first
    order the stress uses the flat metric.

    This is a closed-form example of `the_lorenz_wave_equation_with_matter`.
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
