"""Collisionless phase-space transport and warm Langmuir waves in a periodic box.

Lengths are in box lengths and times in inverse plasma frequencies. Equal
charge-to-mass sheets move through a uniform, stationary neutralizing background.
Number, momentum and energy are conserved by the continuous motion. The numerical
sheet trajectory preserves number and momentum and has time-stepping error.

The linear comparison is for a small Maxwellian density ripple. It uses the
Vlasov transport law and the long-wave limits in `plasma_waves`. At k λ_D = 1/2
use the full linear response. The Bohm-Gross and leading Landau expansions are
only used in their own long-wavelength range. The comparison with Sato, Watanabe
and Maeyama (arXiv:2102.00866, §5.1) is with a dispersion calculation.
Malmberg and Wharton, Phys. Rev. Lett. 13, 184 (1964), measured spatial
damping in a driven plasma. Their Fig. 3 is reproduced on page 23 of
Bhattacharjee's 2019 Kinetic Theory slides (UCAR Heliophysics Summer School).
Near phase speed squared 2.5e17 (cm/s)^2, the measured length is about 7 cm
and the theory plotted there gives about 5 cm. These are readings from the
figure. The publisher's full text was inaccessible. The reproduced figure
provides lengths but no temporal decay or matching group-velocity data,
so no measurement validates the temporal benchmark here.
"""

from functools import cache as _cache
from itertools import groupby as _groupby
from math import factorial as _factorial

from totum.numbers.units import middle as _middle

_waves = use("plasma_waves")
_PLAIN = int | type(exact(1))
_SCALE = 2**38


def _plain(value):
    return isinstance(value, _PLAIN) and not isinstance(value, bool)


def _positive(value, name):
    if not _plain(value) or value <= 0:
        raise ChemError(f"the {name} must be a plain number above zero: {value!r}")


def _places(places):
    if not isinstance(places, list | tuple) or not places:
        raise ChemError("give a non-empty list of sheet places")
    if not all(_plain(x) and 0 <= x < 1 for x in places):
        raise ChemError("each sheet place must be a plain number from 0 up to 1")


def _speeds(places, speeds):
    if not isinstance(speeds, list | tuple) or len(speeds) != len(places):
        raise ChemError("give one speed for each sheet place")
    if not all(_plain(v) for v in speeds):
        raise ChemError("each sheet speed must be a plain number")


def _force_numerators(places, weights, length):
    """Gauss field in sorted order, with zero spatial mean and the midpoint at a jump."""
    mass = sum(weights)
    center = sum(x * w for x, w in zip(places, weights, strict=True))
    forces = [0] * len(places)
    left = 0
    for place, group in _groupby(
        sorted(range(len(places)), key=places.__getitem__), key=places.__getitem__
    ):
        coincident = list(group)
        tied = sum(weights[i] for i in coincident)
        force = (2 * left + tied - mass) * length + 2 * (center - mass * place)
        for i in coincident:
            forces[i] = force
        left += tied
    return forces


def sheet_pushes(places):
    """Give the exact acceleration of every equal sheet, including tied places."""
    _places(places)
    return [a / (2 * len(places)) for a in _force_numerators(places, [1] * len(places), 1)]


def _energy(places, speeds, weights, length, speed_unit):
    """Sum the pair field energy using the first two moments of the sheets on the left."""
    mass = sum(weights)
    left, first_moment, second_moment, field = 0, 0, 0, 0
    for x, weight in sorted(zip(places, weights, strict=True)):
        # Four times the pair potential numerator is (2(x-y)-L)^2.
        shifted = 2 * x - length
        field += weight * (left * shifted**2 - 4 * shifted * first_moment + 4 * second_moment)
        left += weight
        first_moment += weight * x
        second_moment += weight * x**2
    kinetic = sum(w * v**2 for w, v in zip(weights, speeds, strict=True))
    return kinetic / (2 * speed_unit**2) + field / (8 * mass * length**2)


def sheet_energy(places, speeds):
    """Give kinetic and electrostatic energy, with a constant choice of potential zero."""
    _places(places)
    _speeds(places, speeds)
    return _energy(places, speeds, [1] * len(places), 1, 1)


def _lattice_motion(places, speeds, weights, ticks, steps):
    """Kick, drift and kick with exact accelerations on the position lattice."""
    mass = sum(weights)
    # Positions and incoming speeds are in lattice units. Store velocities with
    # denominator 4 M ticks in those units, so neither half kick rounds.
    speed_scale = 4 * mass * ticks
    drift_scale = speed_scale * ticks
    speeds = [v * speed_scale for v in speeds]
    pushes = _force_numerators(places, weights, _SCALE)
    yield places, speeds
    for _ in range(steps):
        speeds = [v + a for v, a in zip(speeds, pushes, strict=True)]
        places = [
            (x + (v + drift_scale // 2) // drift_scale) % _SCALE
            for x, v in zip(places, speeds, strict=True)
        ]
        pushes = _force_numerators(places, weights, _SCALE)
        speeds = [v + a for v, a in zip(speeds, pushes, strict=True)]
        yield places, speeds


def follow_sheets(places, speeds, ticks, steps):
    """Give the initial state and steps of length 1/ticks, using exact rational arithmetic.

    Positions drift onto the nearest 2^-38 box-length lattice point. The initial
    places and speeds must lie on that lattice. Speeds are exact through all kicks.
    This is a numerical trajectory with unbounded-in-advance energy error.
    """
    _places(places)
    _speeds(places, speeds)
    if type(ticks) is not int or ticks <= 0:
        raise ChemError("the ticks per time unit must be a positive whole number")
    if type(steps) is not int or steps < 0:
        raise ChemError("the number of steps must be a nonnegative whole number")
    if any(x * _SCALE != round(x * _SCALE) for x in (*places, *speeds)):
        raise ChemError("start places and speeds must be multiples of 2^-38")
    mass = len(places)
    return [
        (
            tuple(exact(x) / _SCALE for x in xs),
            tuple(exact(v) / (4 * mass * ticks * _SCALE) for v in vs),
        )
        for xs, vs in _lattice_motion(
            [round(x * _SCALE) for x in places],
            [round(v * _SCALE) for v in speeds],
            [1] * mass,
            ticks,
            steps,
        )
    ]


@theorem
def sheets_conserve_number_momentum_and_energy():
    """For every sheet count, sum the two contributions from each unordered pair.

    Gauss's law gives the force per unit sheet mass as the sum of pair forces
    (1/2 - d)/N at oriented separation d modulo 1. A sheet counts once.
    Numerators of the pair accelerations cancel in momentum. Work on the pair
    is canceled by the derivative of its potential. A wrap or a crossing keeps
    potential continuous and leaves velocity continuous, so neither changes
    the invariants. At a tie, use the mean of the two one-sided forces.
    """
    count = unknown("number of sheets", above=0)
    d, v, w = (unknown(name) for name in ("separation", "first speed", "second speed"))
    half = exact("1/2")
    forward, backward = half - d, half - (1 - d)
    potential = (d - half) ** 2 / 2
    work = change(potential, [(d, v - w)])
    if not (
        show(forward + backward == 0)
        and show(work + v * forward + w * backward == 0)
        and show(count * potential / count == potential)
    ):
        return False

    def totals(i):
        push = i.family("first pair force")
        power = i.family("pair kinetic power")
        return (
            i.sum(1) == i.position,
            i.sum(push) + i.sum(-push) == 0,
            i.sum(power) + i.sum(-power) == 0,
        )

    return (
        indexed(unknown("prefix length"), totals)
        and show((0 - half) ** 2 == (1 - half) ** 2)
        and show((half + (half - 1)) / 2 == 0)
    )


@theorem
def smooth_collisionless_flow_preserves_phase_space():
    """The local phase-space flow (v,a(x,t)) has zero divergence.

    The Jacobian of a kick and drift is one for any slope of a and any step
    size. In the smooth transport equation the change of f on a characteristic
    is the time slope plus the streaming and force slopes.
    """
    x, v, a, h, g = (unknown(name) for name in ("x", "v", "a", "step", "force slope"))
    stream, force = unknown("streaming"), unknown("force slope of density")
    one = quantity("1 kg")
    return (
        show(change(v, [(x, 1)]) + change(a, [(v, 1)]) == 0)
        and show((1 + h * h * g) - h * (h * g) == 1)
        and _waves.vlasov(-stream - force, stream, one * force, one)
    )


def volterra_polynomial(free, kernel):
    """Return Taylor derivatives for u(t) = free(t) + integral(kernel(t-s) u(s), s=0..t).

    Inputs list derivatives at zero through the requested order, with one fewer
    derivative needed for the kernel. Integrating a pair of Taylor monomials
    gives j! k! / (j+k+1)!, so the derivative recurrence uses no quadrature.
    """
    if not isinstance(free, list | tuple) or not free:
        raise ChemError("give at least the constant free derivative")
    if not isinstance(kernel, list | tuple) or len(kernel) != len(free) - 1:
        raise ChemError("give one fewer kernel derivative than free derivatives")
    if not all(_plain(x) for x in (*free, *kernel)):
        raise ChemError("the derivatives must be plain numbers")
    response = []
    for n, source in enumerate(free):
        response.append(source + sum(kernel[j] * response[n - 1 - j] for j in range(n)))
    return tuple(response)


def _horner(coefficients, x):
    value = 0
    for coefficient in reversed(coefficients):
        value = coefficient + x * value
    return value


def _sample(derivatives, radius, bound, time, slope):
    """Bound the discarded powers by Cauchy's coefficient estimate on the radius."""
    n = len(derivatives) - 1
    q = abs(time) / radius
    if slope:
        coefficients = [exact(d) / _factorial(i) for i, d in enumerate(derivatives[1:])]
        error = bound * q**n * (1 + n * (1 - q)) / (radius * (1 - q) ** 2)
    else:
        coefficients = [exact(d) / _factorial(i) for i, d in enumerate(derivatives)]
        error = bound * q ** (n + 1) / (1 - q)
    return Quantity.bounded(_horner(coefficients, time), pi.dimension, error)


def volterra_steps(free, kernel, radius, bound, step, steps):
    """Sample the analytic Volterra response with a certified truncation bound.

    Supply a bound on the modulus of the solution on the complex disk of the
    given radius. This analytic premise is the caller's responsibility. Each
    sample uses the same Taylor polynomial, so no previous sample's error
    accumulates. The grid starts at zero and must end strictly inside the disk.
    """
    _positive(radius, "analytic radius")
    _positive(bound, "analytic bound")
    _positive(step, "step")
    if type(steps) is not int or steps < 0:
        raise ChemError("the number of steps must be a nonnegative whole number")
    if steps * step >= radius:
        raise ChemError("the final time must be inside the analytic radius")
    derivatives = volterra_polynomial(free, kernel)
    return tuple(_sample(derivatives, radius, bound, i * step, False) for i in range(steps + 1))


@_cache
def _maxwellian(reach, /):
    """Derivatives and a modulus bound for the normalized Maxwellian density response."""
    # Free streaming yields g=exp(-r²t²/2), and Poisson feedback has kernel -t g.
    # In the m-fold convolution over the line segment from 0 to z, the
    # Gaussian factors together are bounded by exp(r²|z|²/2): the sum of
    # squares of the segment lengths is at most |z|². The remaining
    # convolution of m factors t and a constant is |z|^(2m)/(2m)!.
    # Sum these bounds and majorize cosh(radius) by exp(radius).
    radius, order = 18, 300
    bound = _complex_bound(reach, radius)
    free = [exact(1), 0]
    for n in range(2, order + 1):
        free.append(-(n - 1) * reach**2 * free[n - 2])
    kernel = [0, *(-n * free[n - 1] for n in range(1, order))]
    return volterra_polynomial(free, kernel), radius, bound


def langmuir_response(reach, step, steps):
    """Give the linear Maxwellian density ripple on a time grid ending before 18.

    The initial perturbation is proportional to the unperturbed Maxwellian and
    has one spatial Fourier mode. Supply 0 < k λ_D ≤ 1/2 as a plain number.
    Each sample includes a Taylor truncation bound. It may widen near time 18.
    """
    _positive(reach, "Debye wave number")
    if reach > exact("1/2"):
        raise ChemError("the Debye wave number must be at most 1/2")
    _positive(step, "step")
    if type(steps) is not int or steps < 0:
        raise ChemError("the number of steps must be a nonnegative whole number")
    derivatives, radius, bound = _maxwellian(reach)
    if step * steps >= radius:
        raise ChemError("the final time must be inside the analytic radius")
    return tuple(_sample(derivatives, radius, bound, i * step, False) for i in range(steps + 1))


def _complex_bound(reach, radius):
    return exp(reach**2 * radius**2 / 2 + radius).most


def _crossing(reach, left, right):
    """Enclose a crossing and its slope inside a bracket of opposite signs."""
    derivatives, radius, bound = _maxwellian(reach)
    left, right = exact(left), exact(right)
    low = _sample(derivatives, radius, bound, left, False)
    high = _sample(derivatives, radius, bound, right, False)
    # On this real interval, a complex disk of radius one around each
    # point lies in |z| <= right+1. Cauchy bounds the second derivative.
    curvature = 2 * _complex_bound(reach, right + 1)
    if not low * high < 0:
        raise ChemError("the linear response needs opposite signs at the crossing bracket")
    rising = low < 0
    for _ in range(72):
        midpoint = (left + right) / 2
        value = _sample(derivatives, radius, bound, midpoint, False)
        if value.least <= 0 <= value.most:
            break
        if (value > 0) == rising:
            right = midpoint
        else:
            left = midpoint
    time = (left + right) / 2
    width = (right - left) / 2
    slope = _sample(derivatives, radius, bound, time, True)
    slope = Quantity.bounded(slope.value, pi.dimension, slope.error + curvature * width)
    return Quantity.bounded(time, pi.dimension, width), abs(slope)


def _wave_parameters(first, later):
    time, slope = first
    end, end_slope = later
    period = end - time
    return 2 * pi / period, log(slope / end_slope) / period


@_cache
def _linear_benchmark():
    # Third and fifth crossings, after the most rapid transients.
    reach = exact("1/2")
    return _wave_parameters(_crossing(reach, exact("23/4"), 6), _crossing(reach, 10, exact("21/2")))


_TABLE_SIZE = 4096


@_cache
def _cosines():
    return tuple(
        round(_middle(cos(2 * pi * i / _TABLE_SIZE)).value * _SCALE) for i in range(_TABLE_SIZE)
    )


def _table_cos(place, table):
    """Interpolate on the periodic table, to nearest lattice unit."""
    i, f = divmod((place % _SCALE) * _TABLE_SIZE, _SCALE)
    a, b = table[i], table[(i + 1) % _TABLE_SIZE]
    return a + ((b - a) * f + _SCALE // 2) // _SCALE


@_cache
def _sheet_benchmark(cells, ticks, /):
    """Evolve a quiet start by Gauss kicks and read its fundamental density mode."""
    table = _cosines()
    places, speeds, weights = [], [], []
    # Sample the Maxwellian out to four thermal speeds, every 1/4 thermal
    # speed. Each beam contributes its Gaussian weight. Stagger consecutive
    # beams in space to spread close encounters over the integration.
    for beam in range(-16, 17):
        velocity = exact(beam) / 4
        weight = round(_middle(exp(-(velocity**2) / 2)).value * 2**20)
        speed = round(_middle(velocity / (4 * pi)).value * _SCALE)
        stagger = (beam * exact("309/500")) % 1
        for cell in range(cells):
            place = round((cell + exact("1/2") + stagger) * _SCALE / cells)
            sine = _table_cos(place - _SCALE // 4, table)
            # Displace the uniform sheets by -0.01 sin(2πx)/(2π), the
            # first-order quiet start for a 1% density ripple.
            places.append((place - round(_middle(sine / (200 * pi)).value)) % _SCALE)
            speeds.append(speed)
            weights.append(weight)
    zeros = []
    speed_unit = 4 * sum(weights) * ticks * _SCALE
    trajectory = _lattice_motion(places, speeds, weights, ticks, 11 * ticks)
    positions, velocities = next(trajectory)
    initial_energy = _energy(positions, velocities, weights, _SCALE, speed_unit)
    initial_momentum = sum(w * v for w, v in zip(weights, velocities, strict=True))
    previous = sum(w * _table_cos(x, table) for w, x in zip(weights, positions, strict=True))
    for i, state in enumerate(trajectory, 1):
        positions, velocities = state
        mode = sum(w * _table_cos(x, table) for w, x in zip(weights, positions, strict=True))
        if previous * mode < 0:
            delta = mode - previous
            zeros.append(((i - 1 - exact(previous) / delta) / ticks, abs(delta) * ticks))
        previous = mode
    if len(zeros) < 5:
        raise ChemError("the sheet ripple did not give five zero crossings before time 11")
    final_energy = _energy(positions, velocities, weights, _SCALE, speed_unit)
    final_momentum = sum(w * v for w, v in zip(weights, velocities, strict=True))
    frequency, damping = _wave_parameters(zeros[2], zeros[4])
    return (
        frequency,
        damping,
        abs(final_energy / initial_energy - 1),
        final_momentum == initial_momentum,
    )


_CELLS = 128
_TICKS = 64


def _sheet_frequency():
    """Read the period from independently advanced sheets with k λ_D = 1/2, a 1% ripple,
    128 sheets per beam and time step 1/64.
    """
    return _sheet_benchmark(_CELLS, _TICKS)[0]


def _sheet_damping():
    """Read the slope decay from independently advanced sheets with k λ_D = 1/2, a 1% ripple,
    128 sheets per beam and time step 1/64.
    """
    return _sheet_benchmark(_CELLS, _TICKS)[1]


@reduction(of=_sheet_frequency, tried=[()], within=exact("0.01"))
def warm_wave_frequency():
    """Frequency from the linear Maxwellian response, within 1% of the sheet benchmark.

    The benchmark is a periodic fundamental mode with k λ_D = 1/2 and a
    1% initial density ripple, using 128 sheets per beam and time step 1/64.
    Frequencies are in plasma frequencies. The comparison includes the
    finite sheet count and the numerical stepping of the sheets.
    """
    return _linear_benchmark()[0]


@reduction(of=_sheet_damping, tried=[()], within=exact("0.05"))
def warm_wave_damping():
    """Positive decay rate from the linear response, within 5% of the sheet benchmark.

    The benchmark is a periodic fundamental mode with k λ_D = 1/2 and a
    1% initial density ripple, using 128 sheets per beam and time step 1/64.
    Rates are in plasma frequencies. The estimate uses the decay of the
    zero-crossing slopes over one period. It is a finite-time estimate.
    """
    return _linear_benchmark()[1]


@theorem
def the_response_matches_the_published_dispersion_calculation():
    """At k λ_D = 1/2 the real frequency and the decay rate agree with the published root.

    Sato, Watanabe and Maeyama, arXiv:2102.00866 §5.1, report 1.4156 and
    Im(ω) = -0.1533 from linear theory. The comparison allows the finite
    observation window and the published rounding.
    """
    return abs(warm_wave_frequency() - exact("1.4156")) < exact("5e-4") and abs(
        warm_wave_damping() - exact("0.1533")
    ) < exact("1e-3")


@theorem
def long_waves_approach_bohm_gross():
    """At k λ_D = 1/20 the finite-time frequency is within 0.05% of Bohm-Gross."""
    reach = exact("1/20")
    turning, _ = _wave_parameters(_crossing(reach, 7, 8), _crossing(reach, 13, 15))
    expected = sqrt(1 + 3 * reach**2)
    return (
        _waves.bohm_gross(expected, 1, reach)
        and abs(turning / expected - 1) < exact("0.0005")
        and not _waves.bohm_gross.applies(turning, 1, exact("1/2"))
        and not _waves.landau_damping.applies(-warm_wave_damping(), 1, exact("1/2"))
    )


@theorem
def the_sheet_benchmark_retains_momentum_and_checks_energy_drift():
    """The warm sheet run keeps momentum exactly and drifts under 1% in net energy.

    This checks the finite run with step 1/64 and does not bound other steps
    or launches, nor the energy at intermediate times.
    """
    _, _, net_drift, kept_momentum = _sheet_benchmark(_CELLS, _TICKS)
    return kept_momentum and net_drift < exact("0.01")
