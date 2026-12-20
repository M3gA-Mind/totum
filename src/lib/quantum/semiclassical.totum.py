"""What a stationary quantum wave says about passing a barrier and fitting inside a well.

Use the integral of the momentum across a forbidden interval for the WKB transmission.
Inside a well use the integral between turning points for the Bohr-Sommerfeld rule.
The quantum virial theorem relates the mean kinetic and potential energies of a bound state.
The core equation is `schrodinger.stationary`. See `energy_slopes` for Hellmann-Feynman.
"""

from fractions import Fraction as _Fraction

_calculus = use("calculus")
_constants = use("constants")
_schrodinger = use("schrodinger")
_wells = use("wells")
_planck = _constants.planck
_energy_dimension = quantity("1 J").dimension
_action_dimension = quantity("1 J s").dimension
_half = exact("1/2")


def _level_number(level):
    return isinstance(level, int) and not isinstance(level, bool) and level >= 0


def _kind(value, dimension):
    return isinstance(value, Quantity) and value.dimension == dimension


def _allowed_action(level, action):
    """The level is a nonnegative integer and the one-way action is positive, in J s."""
    return _level_number(level) and _kind(action, _action_dimension) and action > 0 * action


@law(
    when=_allowed_action,
    source=(
        "David Tong, Topics in Quantum Mechanics lecture notes, "
        "https://davidtong.org/teaching/topics-in-quantum-mechanics/, §2.2.4, "
        "Bohr-Sommerfeld Quantisation"
    ),
)
def bohr_sommerfeld(level, action):
    """The one-way action is (n + 1/2) h/2, where n counts levels from zero.

    Supply the integral of sqrt(2 m (E - V)) between the two simple turning points of a
    smooth one-dimensional well. The wave must vary rapidly compared with the potential
    away from the turning points for the general approximation. Matching the stationary
    wave to its two decaying tails adds a phase of pi/4 at each end. The rule is exact for
    the harmonic and Morse potentials. See also `wells.level_by_area` for the tested range
    and error of the power-law approximation.

    The certificate from `schrodinger.stationary` is open under issue #321. It needs
    symbolic wave equations, asymptotic solutions and turning-point matching.
    """
    return agrees(action, _planck * (level + _half) / 2)


def _morse_scales(depth, step):
    if not all(_kind(value, _energy_dimension) and value > 0 * value for value in (depth, step)):
        raise ChemError("the Morse depth and harmonic step must be positive energies in J")


def morse_action(energy, depth, step):
    """The one-way action for V(x) = D (1 - exp(-a x))^2 at energy 0 < E < D.

    The harmonic step is hbar a sqrt(2 D / m). Substitute u = 1 - exp(-a x) in the
    integral. The ends are +/-sqrt(E/D), and the factor from dx is 1/(a (1 - u)).
    The resulting action in units of h/2 is (2 D / step) (1 - sqrt(1 - E/D)).
    """
    _morse_scales(depth, step)
    if not _kind(energy, _energy_dimension) or not 0 * energy < energy < depth:
        raise ChemError("the Morse energy must be strictly between the well bottom and its depth")
    # Rationalize 1 - sqrt(1 - E/D) so the small-action limit needs no subtraction.
    return _planck * (energy / step) / (1 + sqrt(1 - energy / depth))


def morse_level(level, depth, step):
    """The exact Morse energy above the bottom, found by solving the action rule for E.

    The harmonic step is hbar a sqrt(2 D / m) for V(x) = D (1 - exp(-a x))^2.
    A bound state exists for each integer n >= 0 with n + 1/2 < 2 D / step.
    At equality the state reaches the continuum. In the stationary equation, the
    substitution y = 4 D / step exp(-a x) and factoring out y^s exp(-y/2) gives
    the associated Laguerre equation. A state decaying at both ends requires its
    polynomial to terminate at degree n, with s = 2 D / step - n - 1/2 > 0.
    """
    _morse_scales(depth, step)
    quantum = _morse_quantum(level, depth, step)
    return _morse_gap(0, quantum, depth, step)


def _morse_quantum(level, depth, step):
    if not _level_number(level):
        raise ChemError("the Morse level must be a nonnegative integer")
    quantum = level + _half
    if not quantum * step < 2 * depth:
        raise ChemError("the Morse level is outside the bound spectrum below dissociation")
    return quantum


def _morse_gap(lower, upper, depth, step):
    # Factor the difference of squares before propagating bounds on the shared inputs.
    return (upper - lower) * step * (1 - (upper + lower) * step / (4 * depth))


def morse_transition(lower, upper, depth, step):
    """The excitation energy between two bound Morse levels, with lower < upper."""
    _morse_scales(depth, step)
    first = _morse_quantum(lower, depth, step)
    last = _morse_quantum(upper, depth, step)
    if not first < last:
        raise ChemError("the upper Morse level must exceed the lower level")
    return _morse_gap(first, last, depth, step)


def _energy_kind(value):
    return _kind(value, _energy_dimension) or (
        isinstance(value, int | _Fraction) and not isinstance(value, bool)
    )


def _bound_averages(power, kinetic, potential):
    """Rational power and energy averages in J or exact atomic units, with T >= 0."""
    return (
        isinstance(power, int | _Fraction)
        and not isinstance(power, bool)
        and _energy_kind(kinetic)
        and _energy_kind(potential)
        and isinstance(kinetic, Quantity) == isinstance(potential, Quantity)
        and kinetic >= 0 * kinetic
    )


@law(
    when=_bound_averages,
    source=(
        "D. Tong, Lectures on Applications of Quantum Mechanics (Cambridge Part II, "
        "2017), https://www.damtp.cam.ac.uk/user/tong/aqm/aqm.pdf, section 6.1.3, eq "
        "(6.9): 2<T> = n<V> for V(lambda x) = lambda^n V(x), by the same dilation "
        "argument, shown there for the ground state"
    ),
)
def quantum_virial(power, kinetic, potential):
    """For a homogeneous potential of degree k, 2 <T> = k <V> in a stationary bound state.

    Supply the finite energy averages of a normalized state on unbounded space, with the
    zero of V chosen so that V(lambda x) = lambda^k V(x). The coordinate dilation must
    preserve the Hamiltonian's form domain. Under a norm-preserving dilation
    psi_lambda(x) = lambda^(d/2) psi(lambda x), the energy average is
    lambda^2 <T> + lambda^(-k) <V>. A stationary eigenstate makes this average
    stationary at lambda = 1, giving the equality. Walls or singular boundary terms
    that prevent the dilation can add terms. The numerical range checks the inputs;
    stationarity and the domain and homogeneity conditions are premises on the state.

    The certificate from `schrodinger.stationary` is open under issue #321. It needs
    functional eigenstates and differentiation of their normalized energy integrals.
    """
    return agrees(2 * kinetic, power * potential)


@theorem
def the_harmonic_action_selects_the_stationary_levels():
    """The oscillator action is pi E/omega; the stationary Hermite waves give the same levels."""
    frequency = quantity("1 Hz")
    omega = 2 * pi * frequency
    for level in range(4):
        energy = _wells.harmonic_energy(level, frequency)
        if not bohr_sommerfeld(level, pi * energy / omega):
            return False
        if not _schrodinger.stationary(
            _schrodinger.oscillator_wave(level),
            lambda x: x**2 / 2,
            energy / (_planck * frequency),
            [(exact("1/3"),), (exact("4/5"),)],
        ):
            return False
    return True


def _morse_wave(level, scale):
    """Unnormalized Morse state from the generalized Laguerre recurrence, with m = hbar = a = 1."""
    decay = scale - level - _half
    alpha = 2 * decay

    def wave(x):
        y = 2 * scale * _calculus.exponential(-x)
        before, poly = 0, 1
        for k in range(level):
            before, poly = poly, ((2 * k + 1 + alpha - y) * poly - (k + alpha) * before) / (k + 1)
        return poly * _calculus.exponential(decay * _calculus.logarithm(y) - y / 2)

    return wave


@theorem
def the_morse_action_selects_the_stationary_levels():
    """Check all four bound energies of one well against the independently constructed waves."""
    scale = exact(4)
    joule = quantity("1 J")
    depth, step = scale**2 / 2 * joule, scale * joule
    for level in range(4):
        energy = morse_level(level, depth, step)
        if not bohr_sommerfeld(level, morse_action(energy, depth, step)):
            return False
        if not _schrodinger.stationary(
            _morse_wave(level, scale),
            lambda x: scale**2 / 2 * (1 - exp(-x)) ** 2,
            energy / joule,
            [(exact("-1/3"),), (exact("4/5"),)],
        ):
            return False
    return not bohr_sommerfeld.applies(-1, morse_action(step, depth, step))


_wkb_hbar = _constants.reduced_planck


def wkb_exponent(action):
    """Twice the one-way action in units of hbar, the leading decay in log probability."""
    if not (
        isinstance(action, Quantity)
        and action.dimension == _wkb_hbar.dimension
        and action > 0 * _wkb_hbar
    ):
        raise ChemError("the barrier action must be a positive quantity in J s")
    return 2 * action / _wkb_hbar


def _large_barrier_action(action):
    """The barrier action is in units of angular momentum and exceeds hbar."""
    return (
        isinstance(action, Quantity)
        and action.dimension == _wkb_hbar.dimension
        and action > _wkb_hbar
    )


def tunnelling_probability(action):
    """The leading WKB transmission estimate for a single opaque barrier."""
    if not _large_barrier_action(action):
        raise ChemError("the barrier action must be in units of angular momentum and exceed hbar")
    return exp(-wkb_exponent(action))


def _opaque_barrier(chance, action):
    """The barrier action is in units of angular momentum and exceeds hbar."""
    return _large_barrier_action(action)


@law(
    when=_opaque_barrier,
    source=(
        "David Tong, Topics in Quantum Mechanics lecture notes, "
        "https://davidtong.org/teaching/topics-in-quantum-mechanics/, §2.2.5, "
        "Tunnelling out of a Trap"
    ),
)
def wkb_transmission(chance, action):
    """The leading WKB transmission probability is exp(-2 S / hbar).

    Supply S, the one-way integral of sqrt(2 m (V - E)) through one forbidden interval
    of the nonrelativistic stationary equation, in closed form or bounded by quadrature.
    At a simple turning point change coordinates to remove the root singularity before
    using calculus.integral. Physically this assumes a barrier with
    S much larger than hbar and slow variation over a decay length away from separated
    turning points. The range checks a necessary lower bound on S. The estimate gives
    the leading exponential and its arithmetic bounds do not cover matching factors
    or higher WKB orders. See Zwiebach, MIT 8.06 (2018), chapter 3, section 3.5.

    The derivation from schrodinger.stationary is open under issue #321. It needs symbolic
    wave and operator premises and a checked asymptotic matching rule across turning points.
    """
    return agrees(chance, tunnelling_probability(action))


@theorem
def a_parabolic_barrier_has_the_hill_wheeler_exponent():
    """At two hbar omega below the top, WKB overestimates the exact chance by under 4 ppm.

    The reference is the exact Hill-Wheeler result for the inverted oscillator, as given
    by Ahmed and Bhattacharya, arXiv:2103.07096, eq. (12). For the action use the change
    x = a sin(theta) over the forbidden interval (-a, a), so the square-root singularities
    at the turning points disappear from the quadrature.
    """
    mass_ = quantity("1 kg")
    omega = quantity("1 s^-1")
    gap = 2 * _wkb_hbar * omega
    edge = sqrt(2 * gap / mass_) / omega
    area = _calculus.integral(lambda angle: _calculus.cosine(angle) ** 2, -pi / 2, pi / 2)
    action = area * sqrt(2 * mass_ * gap) * edge
    predicted = tunnelling_probability(action)
    reference = 1 / (1 + exp(2 * pi * gap / (_wkb_hbar * omega)))
    relative_gap = predicted / reference - 1
    return (
        wkb_transmission(predicted, action)
        and not wkb_transmission(reference, action)
        and exact("3e-6") < relative_gap < exact("4e-6")
        and not wkb_transmission.applies(predicted, _wkb_hbar / 2)
    )
