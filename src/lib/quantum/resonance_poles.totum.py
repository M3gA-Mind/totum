"""Find elastic resonance poles of concentric, constant radial shells.

A resonance is purely outgoing beyond the last shell. Continue the solution regular
at the origin through all interfaces and match its value and slope to the outgoing
Riccati-Hankel wave. The matching determinant is analytic in the wave number. A
strict Krawczyk inclusion certifies a single simple zero in the supplied box. The
imaginary part of the resulting complex energy gives the decay width.

The bounds are for the given real, finite, single-channel shell potential. They cover
the series tails and arithmetic. Smooth potentials, including approximations by
shells without a bound on pole displacement, are outside this model. So are
inelastic channels, bound states on the imaginary axis, and zero-energy thresholds.

No measurement is compared. Mellish et al. (https://arxiv.org/abs/cond-mat/0610445,
Fig. 4) measured a rubidium d-wave shape resonance with smooth coupled potentials.
The aluminum neutron capture study
(https://wx1.ans.org/pubs/journals/nse/a_18376) reports a radiative capture width.
Neither supplies an independent finite, single-channel potential and matching
elastic pole measurement for this comparison.
"""

from totum.algebra.shells import shell_fraction as _shell_fraction
from totum.algebra.shells import shell_isolated_window as _isolated
from totum.algebra.shells import shell_pole as _shell_pole

_scattering = use("scattering")
_hbar = use("constants").reduced_planck


def resonance_pole(shells, orbital, box):
    """Find one simple pole in ((Re low, Re high), (Im low, Im high)).

    Give each shell as (outer radius, signed potential), using exact numbers.
    The outer radii are positive and increasing, in units of a chosen length L.
    A negative potential is a well, a positive potential a barrier, and zero is
    free space. The potential is zero past the last radius. The orbital number
    is a nonnegative integer. The box uses k in units of 1/L and must lie in
    Re k > -Im k > 0. The result gives k, center and width. The last two are in
    units of hbar²/(2 reduced_mass L²) and follow from E = k² in those units.

    Use one isolating box per pole. An empty box, a box with multiple poles, and a
    box where the interval test cannot establish uniqueness are refused. A root
    on the boundary can require moving the box. Taylor series are capped at 512
    terms and curved shells at 1024 steps per shell. Inputs are concrete.
    """
    return _shell_pole(shells, orbital, box)


def resonance_energy(shells, orbital, box, length, reduced_mass):
    """Return the center and width in energy units for a positive length and reduced mass."""
    for value, unit, name in ((length, "m", "length"), (reduced_mass, "kg", "reduced mass")):
        if not isinstance(value, Quantity) or value.dimension != quantity("1 " + unit).dimension:
            raise ChemError(f"the {name} must be a quantity in {unit} or a unit of its kind")
        if value.least <= 0:
            raise ChemError(f"the {name} must be positive")
    pole = resonance_pole(shells, orbital, box)
    scale = _hbar**2 / (2 * reduced_mass * length**2)
    return scale * pole.center, scale * pole.width


def exact_shell_fraction(shells, orbital, k):
    """Bound the exact real-axis elastic cross section divided by its unitarity area.

    Use the same shell units as resonance_pole, with real k positive.
    The incoming wave is the complex conjugate of the outgoing wave, so the
    imaginary part of the phase-normalized Jost function gives sin²(delta)
    after division by its squared size.
    """
    return _shell_fraction(shells, orbital, k)


def _window(shells, orbital, box, k):
    """The incident energy is within one full width of a certified simple pole. No other pole
    or threshold is within two full widths. The background changes the fraction of the
    unitarity area by at most 1/20 throughout the window, as checked from the Jost derivative.
    The shell-series tail bounds are trusted, and `certificates.check` does not replay the pole.
    """
    if not isinstance(k, int | type(exact(1))) or isinstance(k, bool) or k <= 0:
        return False
    pole = resonance_pole(shells, orbital, box)
    detuning = k**2 - pole.center
    if max(-detuning.least, detuning.most) >= pole.width.least:
        return False
    return _isolated(pole)


def _estimate(pole, k, length, energy_unit):
    """Evaluate the library's Breit-Wigner cross section and its unitarity area."""
    area = 4 * pi * (2 * pole.orbital + 1) * (length / k) ** 2
    center, width = energy_unit * pole.center, energy_unit * pole.width
    # The window checks a disk of radius 5/2 times the upper width bound.
    separation = energy_unit * (9 * pole.width.most / 4)
    return _scattering.breit_wigner_cross_section(
        k**2 * energy_unit, center, width, separation, area
    ), area


@law(when=_window)
def shell_breit_wigner(shells, orbital, box, k):
    """The cross-section error is at most 1/20 of the partial-wave unitarity area.

    On the real axis write F(k) = (k - k_p)(k + k_p) H(k) for the Jost function.
    Elastic unitarity gives S = conjugate(F)/F, so the pure energy pole and exact
    S-matrix differ by the factor conjugate(H)/H. This bounds the normalized area
    error by |Im H|/|H|. The segment integral of F' from k_p to k encloses the
    divided difference in H. The range checks this over the whole window.
    The comparison uses the center and width obtained by matching the shells.
    """
    pole = resonance_pole(shells, orbital, box)
    estimate, area = _estimate(pole, k, quantity("1 nm"), quantity("1 eV"))
    error = estimate - area * exact_shell_fraction(shells, orbital, k)
    return max(-error.least, error.most) <= area.least / 20


# A centrifugal resonance, with a shallow repulsive layer outside the well.
_shells = ((1, -exact("9.869")), (exact("1.01"), exact("0.01")))
_box = ((exact("0.01635477"), exact("0.01635479")), (exact("-0.00008917"), exact("-0.00008915")))
_samples = [exact(k) for k in ("0.01619", "0.01635", "0.01651")]


def _step_in_shell(start, end, height, k, u, slope, steps):
    """Step the real p-wave equation with fourth-order Runge-Kutta."""
    h = (end - start) / steps
    for n in range(steps):
        r = start + n * h
        left = 2 / r**2 + height - k**2
        middle = 2 / (r + h / 2) ** 2 + height - k**2
        right = 2 / (r + h) ** 2 + height - k**2
        a, b = h * slope, h * left * u
        c, d = h * (slope + b / 2), h * middle * (u + a / 2)
        e, f = h * (slope + d / 2), h * middle * (u + c / 2)
        g, j = h * (slope + f), h * right * (u + e)
        u += (a + 2 * c + 2 * e + g) / 6
        slope += (b + 2 * d + 2 * f + j) / 6
        u = exact(round(u * 10**32)) / 10**32
        slope = exact(round(slope * 10**32)) / 10**32
    return u, slope


def _march_phase(k, steps=512):
    """March the benchmark p-wave from near the origin and project onto free real waves.

    Match the regular solution and its slope at the last edge to the real j and n
    waves to read the phase shift on the branch from 0 to pi. The bounds do not include
    start-up, rounding, or step error in the march.
    """
    (edge, well), (outer, barrier) = _shells
    # Start both resolutions at the same radius. Starting one step from zero
    # puts the first RK stages in the region where 2/r² changes on the step scale.
    first = edge / 16
    q = (k**2 - well) * first**2
    term, value, derivative = exact(1), exact(1), exact(2)
    for order in range(1, 7):
        term *= -q / (2 * order * (2 * order + 3))
        value += term
        derivative += (2 * order + 2) * term
    u, slope = first**2 * value, first * derivative
    u, slope = _step_in_shell(first, edge, well, k, u, slope, steps)
    u, slope = _step_in_shell(edge, outer, barrier, k, u, slope, steps)

    x = k * outer
    sine, cosine = sin(x), cos(x)
    j, n = sine / x - cosine, -cosine / x - sine
    along_j = u * k * (sine - j / x) - slope * j
    along_n = u * k * (-cosine - n / x) - slope * n
    return pi / 2 - atan(along_n / along_j)


def _benchmark_window(k):
    """The incident energy is within one full width of the isolated benchmark p-wave pole.
    The shell-series tail bounds are trusted, and `certificates.check` does not replay the pole.
    """
    return _window(_shells, 1, _box, k)


@reduction(of=_march_phase, when=_benchmark_window, tried=[(k,) for k in _samples], within=1 / 20)
def benchmark_pole_phase(k):
    """Use the certified pole instead of stepping the benchmark p-wave equation.

    Both sides read the phase shift at the same incident wave number after crossing
    the two shells. The cross-section bound against exact matching excludes the
    discretization error of the independent march.
    """
    pole = resonance_pole(_shells, 1, _box)
    return pi / 2 + atan(2 * (k**2 - pole.center) / pole.width)


@theorem
def the_derived_width_follows_the_exact_cross_section():
    """Compare at the peak and on both flanks using the width derived from the shells."""
    center, width = resonance_energy(_shells, 1, _box, quantity("1 nm"), quantity("1 kg"))
    return 0 * width < width < center and all(
        shell_breit_wigner(_shells, 1, _box, k) and benchmark_pole_phase.applies(k)
        for k in _samples
    )


@theorem
def doubling_the_march_resolves_the_same_phase():
    """Doubling the steps changes the three trial phase shifts by less than 1/1000."""
    return all(abs(_march_phase(k) - _march_phase(k, 1024)) < 1 / 1000 for k in _samples)


@theorem
def the_pole_approximation_fails_outside_its_window():
    """Far from the pole the pure line shape misses over a fifth of the unitarity area."""
    k = exact("0.8")
    pole = resonance_pole(_shells, 1, _box)
    extrapolated = 1 / (1 + (2 * (k**2 - pole.center) / pole.width) ** 2)
    return (
        not shell_breit_wigner.applies(_shells, 1, _box, k)
        and not benchmark_pole_phase.applies(k)
        and exact_shell_fraction(_shells, 1, k) - extrapolated > 1 / 5
    )
