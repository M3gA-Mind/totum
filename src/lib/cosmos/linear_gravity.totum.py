"""The curvature of a small ripple on flat spacetime.

Write the metric as η + ε h in Cartesian coordinates (t, x, y, z), in units where G = c = 1.
The curvature coefficients at ε = 0 need two continuous derivatives of the symmetric ripple h.
The divergence and the curvature of a gauge ripple need three derivatives of the underlying
fields. In Lorenz gauge the trace-reversed ripple obeys a wave equation under the
first-order Einstein equation with matter.
The linearised Bianchi identity requires a conserved source when the Einstein tensor is set
equal to a multiple of the stress tensor. See MTW §18.1 and Carroll, Spacetime and Geometry
§7.2 and Lecture Notes on General Relativity §6, https://arxiv.org/abs/gr-qc/9712019.

The first-order Riemann tensor equals the textbook formula, and the Einstein tensor has zero
divergence. The first-order Riemann tensor of a pure-gauge ripple vanishes, including
Eddington's coordinate waves of any slowness. The gauge theorems check the divergence terms
relating the Einstein tensor and wave operator, and the shift of that divergence by -□ξ.

What the theorems prove, for every ripple of that kind:

- The first-order Riemann tensor of `linear_curvature` equals the textbook second-derivative
  formula, in all 256 entries, and has the Riemann symmetries.
- The exact Riemann tensor of `einstein_equations.Curvature`, for the metric η + ε h, has the
  Riemann symmetries: each entry is zero or plus or minus one of 21 independent entries.
- In those 21 entries, the exact `Curvature(...).riemann` itself has value 0 and coefficient of
  ε equal to `linear_curvature`'s, found by `first_order` on the whole formula. The exact
  inverse metric has the Minkowski value at ε = 0.
- The factored construction of the exact curvature, `Curvature.values_and_first_coefficients`,
  has value 0 and the coefficient of `linear_curvature` in all 256 Riemann entries. Its Ricci,
  scalar and Einstein coefficients equal those of `linear_curvature` in every entry. In the 21
  entries, its pairs equal `first_order` of the entries of `Curvature(...)`.
- The divergence of the first-order Einstein tensor vanishes.
- The first-order Riemann tensor of every pure-gauge ripple vanishes, including Eddington's
  coordinate waves of any slowness.
- The identity 2 G¹ + □h̄ = (divergence terms) for the Einstein tensor and the wave operator on
  the trace-reversed ripple, and the law that a gauge shift changes the divergence by -□ξ.
- Given vanishing divergence derivatives, G¹ = -□h̄/2. Given the first-order
  field equation, this gives the wave equation with matter.
- Given a shift that solves □ξ = D, the shifted divergence vanishes. A shift with vanishing
  first derivatives of its transport residual gives a transported gauge ripple.

For a vacuum cosine mode in Lorenz gauge, the covector is null when the amplitude is
nonzero. Nonzero null covectors give two physical polarizations after residual gauge.
A weak Brinkmann wave admits a local transverse traceless chart, and a plus wave
changes the two transverse radii of a free-fall ring by opposite fractions at first order.
See MTW §§35.4 to 35.6 and Carroll, Spacetime and Geometry §7.4.

For a symmetric stress tensor, the program checks the pointwise mass, dipole and tensor virial
balances. Integrating them gives the source-moment relations for a conserved source that
vanishes at the boundary of a fixed spatial box throughout the time interval.

A black hole that does not spin does not stretch: its tidal Love numbers are zero
(Binnington and Poisson, Phys. Rev. D 80, 084018, 2009). The applied static tide of degree l,
r^l (1 - 2M/r) F(2 - l, -l; -2l; 2M/r), is a polynomial in r and M. For l = 2 to 6 it solves
the static field equation outside the hole (Damour and Nagar, Phys. Rev. D 80, 084035, eq. 35)
for every r and M, so it has no part that falls off as r^-(l+1). Hinderer's k_2 of that tide,
from `neutron_stars.love_number`, is zero. The law is refused for a spinning hole, which the
source does not treat.

What they do not prove:

- That the contraction theorem is about `Curvature`. It is about the factored construction.
  That construction runs the same functions as `Curvature` (the connection, the Riemann formula
  and the contractions) on pairs of a value and a coefficient, and nothing checks that the
  pairs of Ricci, scalar and Einstein equal `first_order` of the entries of
  `Curvature(...).ricci`, `.scalar` and `.einstein`. So the exact Ricci, scalar and Einstein
  coefficients are not compared with `linear_curvature` here, except for one closed-form
  diagonal ripple in a test.
- That the 235 Riemann entries of `Curvature(...)` outside the 21 have the coefficients of
  `linear_curvature`. That follows from the exact symmetries and the 21 comparisons, by an
  argument that is written in the theorem and not checked.
- The Lorenz-gauge wave equation G¹ = -□h̄/2 without derivative premises. The theorem proves
  it under supplied premises about the divergence derivatives. The gauge result assumes a
  solution of the sourced wave equation at the event. The dust example is checked in full for
  one closed-form ripple.
- The integration of the source-moment balances over a box. Totum checks the pointwise
  identities, and has no rule for integrating arbitrary fields with derivative premises.
- That the other solutions of the static field equation, the response that a Love number
  measures, grow as a logarithm at the horizon. That is taken from Binnington and Poisson, as
  are the magnetic Love numbers. The tide is checked for degrees 2 to 6, not every degree.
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
        table = _symmetric_table(h, (t, x, y, z), "ripple")
        eta = _gravity.flat(t, x, y, z)
        return [[eta[a][b] + eps * table[a][b] for b in _AXES] for a in _AXES]

    return metric


def _symmetric_table(tensor, event, name):
    """Read and check a symmetric four by four tensor."""
    table = tensor(*event)
    if len(table) != 4 or any(len(row) != 4 for row in table):
        raise ChemError(f"give the {name} as a symmetric four by four table")
    if not all(_same(table[a][b], table[b][a]) for a in _AXES for b in range(a)):
        raise ChemError(f"give the {name} as a symmetric four by four table")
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

    The exact metric and inverse equal the Minkowski metric at eps = 0, and the exact Riemann
    tensor vanishes there. The theorem for Riemann checks this and the coefficient of eps in
    all 256 entries of the factored construction of the exact curvature, and in the 21
    independent entries of `Curvature(...)` itself. The contractions theorem compares every
    Ricci and Einstein entry and the scalar of the factored construction, using checked sum and
    product rules, with a flat trace term. That construction is built by the same functions as
    `Curvature`, but nothing checks that its contractions equal `first_order` of the
    contractions of `Curvature(...)`.
    """
    _check_event(event)
    # The family η + ε h is affine in ε. Its coefficient is h even when h contains
    # coordinate derivatives, as it does for a gauge ripple.
    return _LinearCurvature(_symmetric_table(h, event, "ripple"), _gravity.flat(*event), event)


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


def _arbitrary_symmetric_tensor(event, order, name="h"):
    """One independent scalar field per upper-triangular slot."""
    fields = {
        (a, b): field(f"{name}{a}{b}", of=event, order=order) for a in _AXES for b in range(a, 4)
    }

    def at(t, x, y, z):
        """Reflect the ten applications across the diagonal."""
        return [[fields[min(a, b), max(a, b)](t, x, y, z) for b in _AXES] for a in _AXES]

    return at


@theorem
def linear_riemann_matches_the_textbook_formula_for_every_ripple():
    """Every all-down component from the connection equals the four second-derivative terms."""
    event = tuple(unknown(axis) for axis in ("t", "x", "y", "z"))
    h = _arbitrary_symmetric_tensor(event, 2)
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
    curvature = linear_curvature(_arbitrary_symmetric_tensor(event, 3), event)
    eta = _gravity.flat(*event)
    return all(
        show(sum(eta[a][a] * partial(curvature.einstein[a][b], event[a]) for a in _AXES) == 0)
        for b in _AXES
    )


def _source_divergence(stress, event):
    """Contract the coordinate derivative with the first upper index of the stress tensor."""
    return [sum(partial(stress[a][b], event[a]) for a in _AXES) for b in _AXES]


def require_conserved_source(source, event):
    """Require ∂_a T^ab = 0 for a supplied symmetric contravariant stress tensor.

    Give a callable of four distinct symbolic Cartesian coordinates (t, x, y, z) with c = 1.
    The test needs one continuous derivative. It checks the divergence as a formula under the
    current assumptions and raises ChemError if a component cannot be shown to vanish.
    The boundary condition for integrating source moments is separate.
    """
    _check_event(event)
    stress = _symmetric_table(source, event, "stress tensor")
    for b, residual in enumerate(_source_divergence(stress, event)):
        if not _same(residual, 0):
            raise ChemError(f"source conservation requires ∂_a T^a{b} = 0")


def _spatial_divergence(flux, event):
    """Take the Cartesian divergence of the three spatial flux components."""
    return sum(partial(component, axis) for component, axis in zip(flux, event[1:], strict=True))


def _second_moment_balance(weight, gradient, stress, event):
    """Build the second time derivative plus the divergence of its time and stress fluxes."""
    time = event[0]
    flux = (
        weight * partial(stress[k][0], time)
        + sum(slope * stress[k][i] for i, slope in enumerate(gradient, start=1))
        for k in range(1, 4)
    )
    return partial(partial(weight * stress[0][0], time), time) + _spatial_divergence(flux, event)


@theorem
def source_mass_and_dipole_divergence_identities():
    """Check the pointwise mass and mass-dipole balances for arbitrary symmetric C² stress.

    Use Cartesian Minkowski coordinates with c = 1, and write C^b = ∂_a T^ab.
    The first mass balance has residual C^0. The first dipole balance has residual x^i C^0
    and momentum density T^0i. The second dipole balance has residual x^i ∂_t C^0 + C^i.
    Totum checks these identities with the residuals present, without a premise that they vanish.

    If C vanishes throughout a fixed spatial box and T vanishes on its boundary throughout
    the time interval, the divergence theorem removes the fluxes. The boundary condition also
    makes ∂_t T vanish there. Then d/dt ∫T^00 = 0 and d/dt ∫x^i T^00 = ∫T^0i, with
    d²/dt² ∫x^i T^00 = 0. This is the conservation argument against mass monopole and dipole
    radiation at linear order. The integration step is explained here because Totum's
    integral rules do not handle arbitrary fields on a spatial box. See Maggiore,
    Gravitational Waves, vol. 1, §3.2, equations (3.42) through (3.49).
    """
    event = tuple(unknown(axis) for axis in ("t", "x", "y", "z"))
    time = event[0]
    stress = _arbitrary_symmetric_tensor(event, 2, "T")(*event)
    residual = _source_divergence(stress, event)
    momentum = [stress[k][0] for k in range(1, 4)]

    return show(
        partial(stress[0][0], time) + _spatial_divergence(momentum, event) == residual[0]
    ) and all(
        show(
            partial(event[i] * stress[0][0], time)
            + _spatial_divergence((event[i] * entry for entry in momentum), event)
            == stress[0][i] + event[i] * residual[0]
        )
        and show(
            _second_moment_balance(
                event[i], [1 if k == i else 0 for k in range(1, 4)], stress, event
            )
            == event[i] * partial(residual[0], time) + residual[i]
        )
        for i in range(1, 4)
    )


@theorem
def source_tensor_virial_divergence_identity():
    """Check the pointwise tensor virial balance for all nine spatial pairs of a C² stress.

    In Cartesian Minkowski coordinates with c = 1, let C^b = ∂_a T^ab. The second time
    derivative of x^i x^j T^00 plus the spatial divergence of
    x^i x^j ∂_t T^k0 + x^j T^ki + x^i T^kj equals
    2 T^ij + x^i x^j ∂_t C^0 + x^j C^i + x^i C^j, using symmetry of T.

    When T is conserved throughout a fixed spatial box and vanishes on its boundary
    throughout the time interval, the residuals and boundary flux vanish. Integrating
    gives d²/dt² ∫x^i x^j T^00 = 2 ∫T^ij. This is the second mass moment before trace
    removal. The divergence identity is checked pointwise because Totum's integral rules
    do not handle arbitrary fields on a spatial box. See Maggiore, Gravitational Waves,
    vol. 1, equation (3.52), and Einstein, Über Gravitationswellen (1918), pp. 154 to 167.
    """
    event = tuple(unknown(axis) for axis in ("t", "x", "y", "z"))
    stress = _arbitrary_symmetric_tensor(event, 2, "T")(*event)
    residual = _source_divergence(stress, event)
    time_residual = partial(residual[0], event[0])
    return all(
        show(
            _second_moment_balance(
                event[i] * event[j],
                [(event[j] if k == i else 0) + (event[i] if k == j else 0) for k in range(1, 4)],
                stress,
                event,
            )
            == 2 * stress[i][j]
            + event[i] * event[j] * time_residual
            + event[j] * residual[i]
            + event[i] * residual[j]
        )
        for i in range(1, 4)
        for j in range(1, 4)
    )


def trace_reversed(h, event):
    """Give h̄_ab = h_ab - η_ab tr(h)/2 for a symmetric ripple in Cartesian coordinates."""
    _check_event(event)
    table, eta = _symmetric_table(h, event, "ripple"), _gravity.flat(*event)
    return _reverse_table(table, eta)


def _reverse_table(table, eta):
    """Trace-reverse a tensor table with the Cartesian flat metric."""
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
    h = _arbitrary_symmetric_tensor(event, 2)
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
    """At an event where the first derivatives of the divergence vanish, G¹_ab = -□h̄_ab/2.

    This holds for every C² ripple. Each off-diagonal claim uses ∂_a D_b = ∂_b D_a = 0 at the
    event. Each diagonal claim uses ∂_c D_c = 0 for each c. These premises are about the event
    alone. They hold in Lorenz gauge, where D vanishes on a neighborhood, but the proof uses
    only the derivatives at the event.
    """
    event = tuple(unknown(axis) for axis in ("t", "x", "y", "z"))
    h = _arbitrary_symmetric_tensor(event, 2)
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
    Together with the exact symmetries, this extends the 21 comparisons to all entries.
    """
    event = tuple(unknown(axis) for axis in ("t", "x", "y", "z"))
    riemann = linear_curvature(_arbitrary_symmetric_tensor(event, 2), event).riemann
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
    h = _arbitrary_symmetric_tensor(event, 2)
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


_PLANE_SLOTS = tuple((a, b) for a in _AXES for b in range(a, 4))
_PLANE_ETA = _gravity.flat(0, 0, 0, 0)


def _plane_amplitude(entries):
    """Fill the lower triangle from the ten independent amplitudes."""
    slots = dict(zip(_PLANE_SLOTS, entries, strict=True))
    return matrix(*(tuple(slots[min(a, b), max(a, b)] for b in _AXES) for a in _AXES))


def _raise_plane_vector(k):
    """Raise the covector index in Cartesian Minkowski coordinates."""
    return vector(*(_PLANE_ETA[a][a] * k[a] for a in _AXES))


def _plane_phase(k, event):
    """Contract a constant wave covector against the event."""
    return sum(k[a] * event[a] for a in _AXES)


def _cosine_ripple(amplitude, k):
    """Build the metric ripple from its constant trace-reversed amplitude."""
    h = _reverse_table(amplitude.rows, _PLANE_ETA)

    def at(*event):
        """Evaluate the metric ripple at one event."""
        phase = cos(_plane_phase(k, event))
        return [[entry * phase for entry in row] for row in h]

    return at


def vacuum_plane_wave(amplitude, wave_vector):
    """Give a vacuum cosine ripple from a symmetric trace-reversed amplitude and covector.

    Give constant exact real entries in flat Cartesian coordinates with c = 1.
    The amplitude must satisfy the Lorenz condition, and the wave covector must be null
    whenever the amplitude is nonzero. A zero covector gives a constant ripple.
    """
    bar = matrix(*_symmetric_table(lambda: amplitude, (), "ripple"))
    k = vector(*wave_vector)
    if len(k) != 4:
        raise ChemError("give four covector components for the vacuum plane wave")
    raised = _raise_plane_vector(k)
    if not all(_same(entry, 0) for entry in bar @ raised):
        raise ChemError("a vacuum plane wave requires a Lorenz-gauge amplitude")
    if not _same(_plane_phase(raised, k), 0) and not all(
        _same(bar.rows[a][b], 0) for a, b in _PLANE_SLOTS
    ):
        raise ChemError("a nonzero vacuum plane wave requires a null wave vector")
    return _cosine_ripple(bar, k)


@theorem
def a_cosine_plane_wave_reduces_the_lorenz_and_vacuum_equations():
    """Differentiate h̄ = A cos(k·x) for all ten amplitudes and four covector components.

    Its raised divergence is -(A k↑) sin(k·x), and its wave operator is -k² A cos(k·x).
    For k ≠ 0, the sine factor is not identically zero: its gradient at the origin is k.
    The cosine is one at the origin, including when k = 0. Thus the equations on the
    entire wave are equivalent to the equations on the constant coefficients. The
    derivative of the divergence carries the same four Lorenz coefficients, so those
    conditions also make all derivative terms in the Einstein tensor identity vanish.
    """
    event = tuple(unknown(axis) for axis in ("t", "x", "y", "z"))
    k = vector(*(unknown(f"k{a}") for a in _AXES))
    amplitude = _plane_amplitude(unknown(f"A{a}{b}") for a, b in _PLANE_SLOTS)
    raised = _raise_plane_vector(k)
    norm = _plane_phase(raised, k)
    lorenz = amplitude @ raised
    phase = _plane_phase(k, event)
    bar, divergence, slope = _lorenz_data(_cosine_ripple(amplitude, k), event)
    return (
        all(show(divergence[b] == -lorenz[b] * sin(phase)) for b in _AXES)
        and all(show(slope[a][b] == -k[a] * lorenz[b] * cos(phase)) for a in _AXES for b in _AXES)
        and all(
            show(_box(bar[a][b], _PLANE_ETA, event) == -norm * amplitude.rows[a][b] * cos(phase))
            for a, b in _PLANE_SLOTS
        )
    )


@theorem
def a_vacuum_plane_wave_has_a_null_wave_vector():
    """The vacuum cosine coefficients force k² = 0 whenever any amplitude entry is nonzero.

    The proof names an arbitrary nonzero entry a of the symmetric amplitude. The
    coefficient equation is the same for each of the ten choices. The resulting
    equality |k_spatial|² = k_t² gives unit phase speed in c = 1 coordinates for
    nonzero k. At k = 0 the ripple is constant and has no phase speed.
    """
    amplitude = unknown("a", description="any nonzero entry of the trace-reversed amplitude")
    k = vector(*(unknown(f"k{a}") for a in _AXES))
    norm = _plane_phase(_raise_plane_vector(k), k)
    with given(amplitude != 0, norm * amplitude == 0):
        return show(norm == 0) and show(sum(k[a] ** 2 for a in range(1, 4)) == k[0] ** 2)


def _plane_gauge(k, shift):
    """Trace-reversed amplitude of gauge_ripple for ξ = shift sin(k·x)."""
    table = [[k[a] * shift[b] + k[b] * shift[a] for b in _AXES] for a in _AXES]
    return matrix(*_reverse_table(table, _PLANE_ETA))


@theorem
def a_null_sine_shift_is_residual_gauge():
    """Check the gauge amplitude and homogeneous wave equation for a sine coordinate shift.

    Its derivative has the cosine phase of the ripple. The Lorenz coefficient of the
    shift is k² times the shift covector amplitude, which vanishes for any null k.
    """
    event = tuple(unknown(axis) for axis in ("t", "x", "y", "z"))
    k = vector(*(unknown(f"k{a}") for a in _AXES))
    shift = vector(*(unknown(f"b{a}") for a in _AXES))
    phase = _plane_phase(k, event)
    raised = _raise_plane_vector(k)
    norm = _plane_phase(raised, k)

    def component(a):
        """Form one covector component at an arbitrary event."""
        return lambda *point: shift[a] * sin(_plane_phase(k, point))

    bar = trace_reversed(gauge_ripple(tuple(component(a) for a in _AXES)), event)
    gauge = _plane_gauge(k, shift)
    divergence = gauge @ raised
    return (
        all(show(bar[a][b] == gauge.rows[a][b] * cos(phase)) for a, b in _PLANE_SLOTS)
        and all(
            show(_box(shift[b] * sin(phase), _PLANE_ETA, event) == -norm * shift[b] * sin(phase))
            for b in _AXES
        )
        and all(show(divergence[b] == norm * shift[b]) for b in _AXES)
    )


@theorem
def a_null_plane_wave_has_exactly_two_polarizations():
    """In a frame aligned with a nonzero null wave, the physical kernel is plus and cross.

    The four Lorenz constraints on the ten entries of h̄ have rank four. The four
    residual gauge parameters can give an arbitrary change to the time row of h
    because the gauge-to-time-row matrix has rank four. Setting that row to zero
    therefore selects a unique representative in each gauge class. The combined
    eight constraints have rank eight and their checked kernel is spanned by
    h_xx = -h_yy and h_xy = h_yx. In this kernel h and h̄ agree.
    """
    frequency = unknown("q", description="nonzero time component of the null covector")
    k = vector(frequency, 0, 0, -frequency)
    raised = _raise_plane_vector(k)
    amplitudes = [_plane_amplitude(int(i == j) for i in range(10)) for j in range(10)]
    # Work with the entries of h, so the four gauge conditions are coordinate rows.
    lorenz = transpose(
        matrix(*(matrix(*_reverse_table(h.rows, _PLANE_ETA)) @ raised for h in amplitudes))
    )
    time_rows = transpose(matrix(*(h.rows[0] for h in amplitudes)))
    fixed = matrix(*time_rows.rows, *lorenz.rows)
    gauge_fix = transpose(
        matrix(
            *(
                _reverse_table(
                    _plane_gauge(k, vector(*(int(a == b) for a in _AXES))).rows, _PLANE_ETA
                )[0]
                for b in _AXES
            )
        )
    )
    plus = vector(*(int((a, b) == (1, 1)) - int((a, b) == (2, 2)) for a, b in _PLANE_SLOTS))
    cross = vector(*(int((a, b) == (1, 2)) for a, b in _PLANE_SLOTS))
    with given(frequency != 0):
        kernel = null_space(fixed)
        return (
            rank(lorenz) == 4
            and rank(gauge_fix) == 4
            and len(kernel) == 2
            # The normalized kernel uses xy and yy as its free coordinates.
            and all(show(kernel[0][i] == cross[i]) for i in range(len(_PLANE_SLOTS)))
            and all(show(kernel[1][i] == -plus[i]) for i in range(len(_PLANE_SLOTS)))
        )


@theorem
def spatial_rotations_preserve_the_plane_wave_constraints():
    """Rotate the wave, amplitude and shift together and preserve gauge equivalence.

    Each spatial coordinate plane rotation is orthogonal and fixes time. The checked
    identities transport the null, Lorenz and time-row constraints and the gauge map.
    Any nonzero spatial direction can be rotated onto z using two such rotations:
    first rotate its xy projection onto x (or leave it at zero), then rotate in xz.
    Thus the aligned kernel and gauge ranks apply to every nonzero null covector.
    """
    k = vector(*(unknown(f"k{a}") for a in _AXES))
    shift = vector(*(unknown(f"b{a}") for a in _AXES))
    bar = _plane_amplitude(unknown(f"A{a}{b}") for a, b in _PLANE_SLOTS)
    cosine, sine = unknown("C"), unknown("S")
    with given(cosine**2 + sine**2 == 1):
        for i, j in ((1, 2), (1, 3)):
            rows = [[int(a == b) for b in _AXES] for a in _AXES]
            rows[i][i], rows[i][j] = cosine, -sine
            rows[j][i], rows[j][j] = sine, cosine
            rotation = matrix(*rows)
            inverse = transpose(rotation)
            product = rotation @ inverse
            assert all(show(product.rows[a][b] == int(a == b)) for a, b in _PLANE_SLOTS)
            moved_k, moved_shift = rotation @ k, rotation @ shift
            moved_bar = rotation @ bar @ inverse
            moved_gauge = _plane_gauge(moved_k, moved_shift)
            gauge = rotation @ _plane_gauge(k, shift) @ inverse
            before = rotation @ (bar @ _raise_plane_vector(k))
            after = moved_bar @ _raise_plane_vector(moved_k)
            before_time = rotation @ vector(*_reverse_table(bar.rows, _PLANE_ETA)[0])
            after_time = _reverse_table(moved_bar.rows, _PLANE_ETA)[0]
            assert show(
                _plane_phase(moved_k, _raise_plane_vector(moved_k))
                == _plane_phase(k, _raise_plane_vector(k))
            )
            assert all(show(after[b] == before[b]) for b in _AXES)
            assert all(show(after_time[b] == before_time[b]) for b in _AXES)
            assert all(show(moved_gauge.rows[a][b] == gauge.rows[a][b]) for a, b in _PLANE_SLOTS)
    return True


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
    """At an event, a transported covector gives a gauge ripple obeying the same transport there.

    The covector has two continuous derivatives. For constant k, the claim for each
    component assumes that the two relevant first derivatives of (k ∂_t + ∂_z)ξ
    vanish at the event. The claim is pointwise.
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
    h = _arbitrary_symmetric_tensor(event, 2)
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


def _exact_ripple():
    """Build the exact metric family on ten arbitrary fields and one amplitude."""
    event = tuple(unknown(axis) for axis in ("t", "x", "y", "z"))
    eps = unknown("eps")
    h = _arbitrary_symmetric_tensor(event, 2)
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


def _agrees_at_zero(entry, pair, linear, eps):
    """Show that `first_order` of a whole entry has the linear and the factored coefficient."""
    part = first_order(entry, eps)
    return (
        show(part == linear)
        and show(part == pair.coefficient)
        and show(first_order(eps * entry, eps) == pair.value)
    )


@theorem
def exact_riemann_has_the_linear_curvature_of_every_ripple():
    """Compare the Riemann coefficients of the exact metric with `linear_curvature`.

    What is checked, for ten arbitrary fields with two continuous derivatives:

    - In all 256 entries, the factored construction of the exact curvature
      (`Curvature.values_and_first_coefficients`) has value 0 at ε = 0 and its coefficient of ε
      equals `linear_curvature`'s Riemann entry. Its metric and inverse have the Minkowski
      value at ε = 0.
    - In the 21 entries that are independent under the Riemann symmetries, the coefficient of
      ε in the Riemann entry of `Curvature(metric, event)` itself, found by `first_order` on
      the whole formula, equals `linear_curvature`'s entry and the coefficient of the factored
      construction. Their value at ε = 0, from `first_order` of ε times the entry, is the
      factored construction's value, and so is 0. The exact inverse has the Minkowski value at
      ε = 0 in all sixteen entries.

    The other 235 entries of `Curvature` are not compared with `first_order` of their own
    formulas. `exact_riemann_has_the_riemann_symmetries_for_every_ripple` shows that each one is
    zero or plus or minus one of the 21, and `first_order` of a formula and of its negation
    differ by a sign, so the 235 follow. That last step is an argument, not a checked claim.
    """
    event, eps, h, metric = _exact_ripple()
    coefficient = linear_curvature(h, event)
    eta = _gravity.flat(*event)
    determinant = det(matrix(*metric(*event)))
    show(first_order(determinant, eps, factored=True).value == -1)
    with given(determinant < 0):
        factored = _gravity.Curvature.values_and_first_coefficients(metric, event, eps)
        exact = _gravity.Curvature(metric, event)
        pairs = [(a, b) for a in _AXES for b in range(a + 1, 4)]
        independent = [(a, b, c, d) for i, (a, b) in enumerate(pairs) for c, d in pairs[i:]]
        return (
            all(
                show(factored.metric[a][b].value == eta[a][b])
                and show(factored.inverse[a][b].value == eta[a][b])
                and show(first_order(eps * exact.inverse[a][b], eps) == eta[a][b])
                for a in _AXES
                for b in _AXES
            )
            and all(
                show(factored.riemann[a][b][c][d].value == 0)
                and show(
                    factored.riemann[a][b][c][d].coefficient == coefficient.riemann[a][b][c][d]
                )
                for a in _AXES
                for b in _AXES
                for c in _AXES
                for d in _AXES
            )
            and all(
                _agrees_at_zero(
                    exact.riemann[a][b][c][d],
                    factored.riemann[a][b][c][d],
                    coefficient.riemann[a][b][c][d],
                    eps,
                )
                for a, b, c, d in independent
            )
        )


@theorem
def exact_contractions_have_the_linear_curvature_of_every_ripple():
    """Check every Ricci and Einstein coefficient and the scalar coefficient of Curvature."""
    event, eps, h, metric = _exact_ripple()
    coefficient = linear_curvature(h, event)
    with given(det(matrix(*metric(*event))) < 0):
        curvature = _gravity.Curvature.values_and_first_coefficients(metric, event, eps)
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


def _plus_ripple(profile):
    """Return the transverse traceless ripple with h_xx = -h_yy = profile(t-z)."""

    def h(t, x, y, z):
        """Put the profile on the two transverse diagonal entries."""
        value = profile(t - z)
        return [[0, 0, 0, 0], [0, value, 0, 0], [0, 0, -value, 0], [0, 0, 0, 0]]

    return h


@theorem
def brinkmanns_exact_wave_is_plus_polarized_at_first_order():
    """Pull back the exact Brinkmann metric of shape ε F″/2, for any C³ profile F.

    Use new coordinates (u, v, X, Y) with u = t - z and v = (t + z)/2 at ε = 0.
    Keep u fixed and set the old coordinates to x = (1 + ε F/2) X,
    y = (1 - ε F/2) Y and (t + z)/2 = v + ε F'(X² - Y²)/4.
    This is a local chart for sufficiently small ε because its Jacobian is invertible
    at ε = 0. The coefficient of ε in the pulled-back metric has just
    h_XX = F(u), h_YY = -F(u). Returning to Cartesian time and longitudinal
    coordinates leaves these transverse components unchanged.
    """
    u, v, x, y, eps = (unknown(axis) for axis in ("u", "v", "X", "Y", "eps"))
    profile = field("F", of=[u], order=3)

    shape_at_u = eps * partial(partial(profile(u), u), u) / 2

    def shape(phase):
        """At a pulled-back event the Brinkmann phase is the unchanged u."""
        show(phase == u)
        return shape_at_u

    def to_brinkmann(u, v, x, y):
        """Map Rosen-like coordinates to the Cartesian Brinkmann chart of wave."""
        scale = eps * profile(u) / 2
        shifted_v = v + eps * partial(profile(u), u) * (x**2 - y**2) / 4
        return shifted_v + u / 2, (1 + scale) * x, (1 - scale) * y, shifted_v - u / 2

    pulled = pulled_back(_gravity.wave(shape), to_brinkmann)(u, v, x, y)
    diagonal = (0, 0, profile(u), -profile(u))
    return all(
        show(first_order(pulled[a][b], eps) == (diagonal[a] if a == b else 0))
        for a in _AXES
        for b in _AXES
    )


@theorem
def a_plus_wave_stretches_and_squeezes_a_ring():
    """A small free-fall ring in a C² plus wave has opposite first-order arm strains.

    For the transverse traceless ripple h_xx = F(t-z) = -h_yy, the signed fractional
    changes of the two axial radii are F/2 and -F/2 relative to the unperturbed ring.
    Choose the rest congruence in these coordinates. Its infinitesimal separations
    solve the linear geodesic-deviation equation in the local orthonormal axes,
    with initial deviations and velocities obtained from these same scale factors.
    This is infinitesimal separation and first order in wave strength, in units c = 1.
    See gravitational_waves.they_shook_the_earth_by_less_than_a_proton for the
    corresponding [detector arm strain](https://tinyhumansai.github.io/totum/library/gravitational_waves/#they_shook_the_earth_by_less_than_a_proton).
    """
    event = tuple(unknown(axis) for axis in ("t", "x", "y", "z"))
    t = event[0]
    profile = field("F", of=[t], order=2)
    h = _plus_ripple(profile)
    perturbation = h(*event)
    curvature = linear_curvature(h, event)
    axes = range(1, 4)
    radius = tuple(unknown(axis) for axis in ("X0", "Y0", "Z0"))
    strain = (perturbation[1][1] / 2, perturbation[2][2] / 2, 0)
    # Squaring the first-order orthonormal scales gives the TT spatial metric.
    eps = unknown("eps")
    scales = tuple(1 + eps * value for value in strain)
    spatial_metric = all(
        show(first_order(scales[i - 1] ** 2, eps) == perturbation[i][i]) for i in axes
    )
    # R^i_{0j0} raises a spatial index with the background metric. The Riemann
    # coefficient already has order one, so multiply by the unperturbed separation.
    deviation = [strain[i - 1] * radius[i - 1] for i in axes]
    tidal_equation = all(
        show(
            partial(partial(deviation[i - 1], t), t)
            == -sum(curvature.riemann[i][0][j][0] * radius[j - 1] for j in axes)
        )
        for i in axes
    )
    # In TT coordinates h_0a = 0, hence the rest congruence has no coordinate
    # acceleration: Γ^i_00 = ∂_0 h_i0 - ∂_i h_00 / 2 = 0.
    at_rest = all(
        show(partial(perturbation[i][0], t) - partial(perturbation[0][0], event[i]) / 2 == 0)
        for i in axes
    )
    return spatial_metric and tidal_equation and at_rest and show(strain[0] == -strain[1])


# How much a black hole that does not spin stretches in a static tidal field: not at all.
_BINNINGTON_POISSON = (
    "Binnington and Poisson, Relativistic theory of tidal Love numbers, Phys. Rev. D 80, 084018"
    " (2009), doi:10.1103/PhysRevD.80.084018, arXiv:0906.1366, Sec. I, eqs. 1.6 to 1.8; Damour"
    " and Nagar, Relativistic tidal properties of neutron stars, Phys. Rev. D 80, 084035 (2009),"
    " doi:10.1103/PhysRevD.80.084035, arXiv:0906.0096, eq. 35"
)


def _whole_degree(degree):
    """Refuse a multipole degree that is not a whole number from 2 up."""
    if not isinstance(degree, int) or isinstance(degree, bool) or degree < 2:
        raise ChemError("the degree l of a tidal field must be a whole number from 2 up")


def hole_tide(degree, r, mass):
    """The applied tide of degree l around a still hole of mass M, at areal radius r.

    This is r^l f F(2 - l, -l; -2l; 2M/r), with f = 1 - 2M/r, in units with G = c = 1. It is
    r^l A_1 / f, where A_1 = f^2 F(2 - l, -l; -2l; 2M/r) is Binnington and Poisson's eq. 1.7a. The
    hypergeometric series ends after l - 1 terms, so the tide is a polynomial of degree l in r
    and M. It is finite at the horizon r = 2M, where it is zero, and it has no term that falls
    off as r^-(l+1), the part that a Love number measures.
    """
    _whole_degree(degree)
    total = 0
    coefficient = exact(1)
    for n in range(degree - 1):
        total = total + coefficient * (2 * mass) ** n * r ** (degree - 1 - n) * (r - 2 * mass)
        coefficient = coefficient * (2 - degree + n) * (n - degree) / ((n - 2 * degree) * (n + 1))
    return total


def static_tide_residual(tide, r, mass, degree):
    """What is left of the static, even-parity field equation outside a still mass.

    Damour and Nagar's eq. 35 in x = r/M - 1, (x^2 - 1) H'' + 2 x H' - (l (l + 1) + 4 / (x^2 -
    1)) H = 0, multiplied by r^2 (r - 2M)^2 / M^2 so that no denominator is left:
    r^2 (r - 2M)^2 H'' + 2 r (r - M)(r - 2M) H' - (l (l + 1) r (r - 2M) + 4 M^2) H, with
    derivatives in r. A tide solves the equation where this is zero.
    """
    _whole_degree(degree)
    return (
        r**2 * (r - 2 * mass) ** 2 * partial(partial(tide, r), r)
        + 2 * r * (r - mass) * (r - 2 * mass) * partial(tide, r)
        - (degree * (degree + 1) * r * (r - 2 * mass) + 4 * mass**2) * tide
    )


def hole_tide_slope(compactness):
    """y = r H'/H of the degree-2 hole tide H = r (r - 2M), at compactness C = M/r.

    It is 2 (1 - C) / (1 - 2C), for 0 < C < 1/2, outside the horizon."""
    if not 0 < compactness < exact("1/2"):
        raise ChemError("the compactness must be above zero and below a half, outside the horizon")
    return 2 * (1 - compactness) / (1 - 2 * compactness)


def _a_still_hole(love, spin, degree):
    """The hole does not spin, and the degree is a whole number from 2.

    Binnington and Poisson treat a hole that does not spin. A spinning hole is outside this
    source, so the law is refused for it."""
    return spin == 0 and isinstance(degree, int) and not isinstance(degree, bool) and degree >= 2


@law(when=_a_still_hole, source=_BINNINGTON_POISSON)
def vanishing_love_numbers(love, spin, degree):
    """A black hole that does not spin has tidal Love numbers of zero.

    That holds for the electric and the magnetic Love numbers at every degree l from 2. Around
    a body, the static tide is the sum of the applied part r^l A_1 and the response
    k (R/r)^(l+1) B_1. Each B_n grows as a logarithm at r = 2M, so a horizon that stays smooth
    leaves no room for a response, and k = 0 (Binnington and Poisson, Sec. I)."""
    return love == 0


@theorem
def the_tide_of_a_still_hole_solves_the_field_equation_outside_it():
    """For l = 2 to 6, Binnington and Poisson's applied tide solves Damour and Nagar's equation.

    The tide is a polynomial in r and M for each of these degrees, so it has no term in
    r^-(l+1). That holds for every r and M, with no sample points. For l = 2 it is
    r (r - 2M), and for l = 3 it is r (r - 2M)(r - M). Both are zero at the horizon."""
    r, mass = unknown("r"), unknown("M")
    return (
        all(
            show(static_tide_residual(hole_tide(degree, r, mass), r, mass, degree) == 0)
            for degree in range(2, 7)
        )
        and show(hole_tide(2, r, mass) == r * (r - 2 * mass))
        and show(hole_tide(3, r, mass) == r * (r - 2 * mass) * (r - mass))
    )


@theorem
def hinderers_love_number_vanishes_for_the_tide_of_a_hole():
    """Hinderer's k_2, fed the slope of the hole's tide, is zero at every compactness.

    `neutron_stars.love_number` matches a star's inner field to the two outer solutions, and
    gives k_2 from y = R H'(R)/H(R) at its surface. Its numerator carries the factor
    2 + 2 C (y - 1) - y, and the slope y = 2 (1 - C) / (1 - 2C) of the tide r (r - 2M) makes
    that factor zero for every C between 0 and 1/2. The library's own k_2 is zero at C = 1/10,
    1/5, 1/3 and 9/20, and the law accepts that. A star's slope gives a Love number above zero,
    as the GW170817 theorem there finds. The law holds at any degree for a hole that does not
    spin, and is refused for a spin of a half and for a degree of 1."""
    c = unknown("compactness")
    with given(c > 0, 2 * c < 1, example=[c == exact("1/5")]):
        slope = 2 * (1 - c) / (1 - 2 * c)
        none_left = show(2 + 2 * c * (slope - 1) - slope == 0)
    stars = use("neutron_stars")
    law = vanishing_love_numbers
    loves = [
        stars.love_number(each, hole_tide_slope(each))
        for each in (exact("1/10"), exact("1/5"), exact("1/3"), exact("9/20"))
    ]
    return (
        none_left
        and all(law(love, 0, 2) for love in loves)
        and law.applies(0, 0, 5)
        and not law.applies(0, exact("1/2"), 2)
        and not law.applies(0, 0, 1)
    )
