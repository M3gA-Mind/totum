"""The equation that slow quantum particles obey (Schroedinger).

A wave function gives an amplitude for each place. It changes by

    i hbar d(psi)/dt = -hbar^2 / (2 m) (d2/dx2 + d2/dy2 + d2/dz2) psi + V psi

and a state of definite energy E keeps its shape, so that the right side is E psi. Here a
solution is checked by taking its derivatives and comparing the two sides at chosen points.

Lengths are in Bohr radii and energies in hartrees, so hbar, the mass of the electron, and the
strength of its pull are all 1. `hydrogen` gives the same energies in ordinary units.
"""

from math import factorial as _factorial

use("sources")

_calculus = use("calculus")
_d = _calculus.derivative
_constants = use("constants")
_counting = use("counting")
_hydrogen = use("hydrogen")
_matter_waves = use("matter_waves")
_particles = use("particles")
_wells = use("wells")


def laplacian(psi):
    """The sum of the second derivatives in every direction: how far psi is from its average."""
    return sum(_d(psi, i, i) for i in range(psi.count))


def energy_here(psi, potential):
    """(H psi) / psi at a point. For a state of definite energy it is the same everywhere."""
    return potential - laplacian(psi).value / (2 * psi.value)


@law(
    always=(
        "The equation holds for every state of definite energy, in every potential that does not "
        "change in time, at every point where the wave has second slopes."
    ),
    source="Schrödinger, Quantisierung als Eigenwertproblem I, doi:10.1002/andp.19263840404",
)
def stationary(wave, potential, energy, points):
    """A state of definite energy solves the equation at every point. The case names a few.

    Solving it is not enough: the wave must also be zero at any hard wall, as `ends_at_walls`
    checks, and fade far away where nothing holds it. Waves that do neither exist at any energy.
    `wave` takes one series for each coordinate, and `potential` takes plain numbers.
    """
    return all(
        agrees(energy_here(wave(*_calculus.variables(*at)), potential(*at)), energy)
        for at in points
    )


@law(
    always="A particle is never found inside a hard wall, so every wave is zero at every wall.",
    source=(
        "David Tong, Quantum Mechanics lecture notes, "
        "https://davidtong.org/teaching/quantum-mechanics/, §2.1.2, The Infinite "
        "Potential Well"
    ),
)
def ends_at_walls(wave, walls):
    """A wave is zero at a hard wall, as a particle is never found there. The case names each."""
    return all(agrees(wave(*_calculus.variables(*at)).value, 0) for at in walls)


_rate, _turning = unknown("state component rate"), unknown("rotated energy component")


@law(
    always=(
        "The equation holds for every state and every Hamiltonian, including one that varies with"
        " time."
    ),
    over=(_rate, _turning),
    agreement=True,
    source="Schrödinger, Quantisierung als Eigenwertproblem IV, doi:10.1002/andp.19263861802",
)
def time_dependent_equation(rate, turning):
    """One real component of dψ/dt = -i H(t)ψ/ℏ, in common units.

    For ψ = a + i b the real component uses (Hb)/ℏ and the imaginary
    component uses -(Ha)/ℏ. H may vary with time.
    """
    return rate, turning


_a, _b, _da, _db, _ha, _hb = (unknown(name) for name in ("a", "b", "da", "db", "Ha", "Hb"))


@law(
    over=(_a, _b, _da, _db, _ha, _hb),
    from_=(
        (time_dependent_equation, (_da, _hb)),
        (time_dependent_equation, (_db, -_ha)),
    ),
    agreement=True,
    always="The product rule for squared amplitude holds for every solution of the equation.",
)
def probability_rate(a, b, da, db, ha, hb):
    """The local rate of squared amplitude is 2(a Hb - b Ha) with H in units of hbar.

    The two premises are the real and imaginary components of the time-dependent equation.
    """
    return 2 * (a * da + b * db), 2 * (a * hb - b * ha)


def moves_as_schrodinger_says(real, imaginary, potential, points, *, time_dependent=False):
    """Check the two components of the time-dependent equation at space-time points.

    The last coordinate is time. A potential takes spatial coordinates by default.
    With time_dependent=True it also takes the time as its last argument.
    """

    def holds(at):
        """Whether the two parts of the equation hold at this point in space
        and time."""
        space_time = _calculus.variables(*at)
        a, b = real(*space_time), imaginary(*space_time)
        time = len(at) - 1

        def h(f):
            """The energy operator H applied to f: its potential energy less
            half its bending."""
            bending = sum(_d(f, i, i).value for i in range(time))
            return here * f.value - bending / 2

        here = potential(*at) if time_dependent else potential(*at[:time])
        return time_dependent_equation(_d(a, time).value, h(b)) and time_dependent_equation(
            _d(b, time).value, -h(a)
        )

    return all(holds(at) for at in points)


@law(
    always=(
        "The continuity equation holds for every solution of the Schrödinger equation with a real"
        " potential, at every point where the wave has slopes."
    ),
    source=(
        "David Tong, Quantum Mechanics lecture notes, "
        "https://davidtong.org/teaching/quantum-mechanics/, §1.2.2, Conservation of "
        "Probability"
    ),
)
def probability_flows(real, imaginary, points):
    """Chance is never lost. Where it falls, it has flowed away (the continuity equation).

    In one dimension, with the second coordinate as the time.
    """

    def holds(at):
        """Whether the chance at this place and time changes by what flows in
        or out."""
        x_t = _calculus.variables(*at)
        a, b = real(*x_t), imaginary(*x_t)

        # The chance is |psi|^2, and the current of chance is a b' - b a', in
        # these units.
        density = a * a + b * b
        flow = a * _d(b, 0) - b * _d(a, 0)
        return agrees(_d(density, 1).value + _d(flow, 0).value, 0)

    return all(holds(at) for at in points)


def laguerre(n, extra, x):
    """The polynomials that make the radial nodes of hydrogen (associated Laguerre)."""
    _counting.no_truth_values(n=n, extra=extra)
    return sum(
        exact((-1) ** k * _choose(n + extra, n - k)) / _factorial(k) * x**k for k in range(n + 1)
    )


def _choose(n, k):
    """The number of ways to choose k things from n (a binomial coefficient)."""
    return _factorial(n) // (_factorial(k) * _factorial(n - k))


def hydrogen_wave(n, angular, solid, protons=1):
    """A state of one electron around a nucleus, not yet scaled to a total chance of 1.

    `solid` gives the direction: a polynomial such as z, or x y, of degree `angular`.
    """
    _counting.no_truth_values(n=n, angular=angular, protons=protons)

    def wave(x, y, z):
        """The amplitude at this place: direction, times radial nodes, times
        a fading tail."""
        r = _calculus.root(x * x + y * y + z * z)
        size = 2 * protons * r / n
        radial = laguerre(n - angular - 1, 2 * angular + 1, size)
        return solid(x, y, z) * radial * _calculus.exponential(-size / 2)

    return wave


def pull_of(protons):
    """The potential energy of an electron near a nucleus."""
    _counting.no_truth_values(protons=protons)
    return lambda x, y, z: -protons / sqrt(x * x + y * y + z * z)


# One, give or take 1e-45. Exact fractions grow at every step, and a tiny error stops that.
_ROUND = Quantity.bounded(exact(1), pi.dimension, exact("1e-45"))


def _search_for_a_level(n, angular, protons):
    """Find the energy at which a wave around a nucleus fades away instead of growing.

    Guess an energy, start at the nucleus, and follow r psi outwards in small steps. For most
    guesses it runs off to one side. Its number of crossings through zero says whether the guess
    was too high, so the guesses can close in on the level.
    """
    # Go out far enough that the wave of a level with this n has faded.
    steps, edge = 1200, exact(n * (2 * n + 10)) / protons
    step = edge / steps * _ROUND
    places = [step * k for k in range(1, steps + 1)]

    # For u = r psi the equation is u'' = (l (l + 1) / r^2 - 2 Z / r - 2 E) u:
    # the pull of the nucleus, and the push away that comes from turning.
    wells = [angular * (angular + 1) / r**2 - 2 * protons / r for r in places]

    def crossings(energy):
        """How many times the wave crosses zero, for this guess of the
        energy."""
        # Near the nucleus the wave starts as r^(l + 1) (1 - Z r / (l + 1)).
        wave = step ** (angular + 1) * (1 - protons * step / (angular + 1))

        # The slope halfway to the second place, from the same series near the nucleus.
        later = (2 * step) ** (angular + 1) * (1 - 2 * protons * step / (angular + 1))
        slope, count_ = (later - wave) / step, 0

        # Step outwards: the slope changes by the bending that the equation asks
        # for.
        for well in wells[1:]:
            before, wave = wave, wave + slope * step
            slope += (well - 2 * energy) * wave * step
            count_ += before * wave < 0
        return count_

    # The level lies between -Z^2, below even the lowest level, and 0. A level
    # has n - l - 1 nodes, so a wave with more crossings had too much energy.
    # Halve the range 14 times.
    low, high = -(exact(protons) ** 2), exact(0)
    for _ in range(14):
        middle = (low + high) / 2
        if crossings(middle) > n - angular - 1:
            high = middle
        else:
            low = middle
    return (low + high) / 2


def _whole_numbers(n, angular, protons):
    """The numbers are whole, with protons from 1 up and n > l >= 0."""
    return all(
        (isinstance(x, int) and not isinstance(x, bool)) for x in (n, angular, protons)
    ) and (protons > 0 and 0 <= angular < n)


@reduction(
    of=_search_for_a_level,
    when=_whole_numbers,
    tried=[(1, 0, 1), (2, 0, 1), (2, 1, 1), (3, 1, 1), (1, 0, 3)],
    within=exact("0.002"),
)
def level_around_nucleus(n, angular, protons):
    """One electron around a nucleus has the energies -Z^2 / (2 n^2), in hartrees.

    The angular momentum makes no difference, which no one would guess from the equation.
    """
    return -(exact(protons) ** 2) / (2 * n**2)


def hermite(n, x):
    """The polynomials that make the nodes of a harmonic well."""
    _counting.no_truth_values(n=n)
    before, now = 0 * x, 0 * x + 1
    for k in range(n):
        before, now = now, 2 * x * now - 2 * k * before
    return now


def oscillator_wave(n):
    """A state of the harmonic well x^2 / 2, whose frequency is 1 in these units."""
    _counting.no_truth_values(n=n)
    return lambda x: hermite(n, x) * _calculus.exponential(-x * x / 2)


def packet(speed):
    """A free wave packet that starts with a spread of sqrt(1/2) and moves at this speed.

    This gives the real and the imaginary part of the amplitude, as functions of x and t.
    """
    c = _calculus

    # e^(i phase) has a cosine for its real part and a sine for its imaginary
    # part.
    def parts(wave):
        """The part of the packet that `wave`, a cosine or a sine of its
        phase, picks out."""

        def part(x, t):
            """That part at place x and time t: its size times the wave of
            its phase."""
            wide = 1 + t * t
            away = x - speed * t
            size = c.exponential(-away * away / (2 * wide) - c.logarithm(wide) / 4)
            turn = speed * x - speed**2 * t / 2 + away * away * t / (2 * wide)
            return size * wave(turn - c.arctangent(t) / 2)

        return part

    return parts(c.cosine), parts(c.sine)


_half = exact("1/2")

# Points whose distance from the middle is a whole number: 7, 9, and 13.
_PLACES = [tuple(exact(x) for x in at) for at in ((2, 3, 6), (-4, 1, 8), (3, -12, 4))]

# Points on a line, and events (x, t) in one dimension and time, where equations
# are checked.
_LINE = [(exact(x),) for x in ("1/3", "-5/4", "2")]
_EVENTS = [(exact(x), exact(t)) for x, t in (("1/2", "1/3"), ("-1", "2"), ("3", "1"))]


@theorem
def the_states_of_hydrogen_solve_the_equation():
    """Every shape up to n = 3, and one with n = 4: the energies are -1 / (2 n^2)."""
    # Each shape is n, l, and a polynomial of degree l that gives its direction.
    shapes = [
        (1, 0, lambda x, y, z: 1),
        (2, 0, lambda x, y, z: 1),
        (2, 1, lambda x, y, z: z),
        (3, 0, lambda x, y, z: 1),
        (3, 1, lambda x, y, z: x),
        (3, 2, lambda x, y, z: x * y),
        (3, 2, lambda x, y, z: 2 * z * z - x * x - y * y),
        (4, 3, lambda x, y, z: x * y * z),
    ]
    return all(
        stationary(hydrogen_wave(*shape), pull_of(1), exact(-1) / (2 * shape[0] ** 2), _PLACES)
        for shape in shapes
    )


@theorem
def a_stronger_nucleus_binds_by_the_square_of_its_charge():
    """Around a nucleus of 3 protons, the level n = 2 lies 9 times as deep as
    in hydrogen."""
    wave = hydrogen_wave(2, 1, lambda x, y, z: z, protons=3)
    return stationary(wave, pull_of(3), -9 * exact("1/8"), _PLACES)


@theorem
def these_are_the_energies_of_the_hydrogen_program():
    """A hartree is twice the Rydberg energy."""
    hartree = 2 * _hydrogen.rydberg_energy
    return agrees(hartree, _constants.hartree_energy_codata)


@theorem
def a_level_needs_more_energy_than_turning():
    """There is no state with n = 1 and l = 1."""
    return level_around_nucleus(2, 1, 1) == exact("-1/8") and not (
        level_around_nucleus.applies(1, 1, 1)
    )


@theorem
def a_shape_with_the_wrong_energy_is_refused():
    """A true state of hydrogen fails at an energy a little off, as does a shape
    that mixes two.

    So `stationary` tells solutions from what only looks like them.
    """
    return not stationary(
        hydrogen_wave(1, 0, lambda x, y, z: 1), pull_of(1), exact("-0.49"), _PLACES
    ) and not stationary(
        # x^2 alone is a mixture of two angular momenta, so it has no definite energy.
        hydrogen_wave(3, 2, lambda x, y, z: x * x),
        pull_of(1),
        exact("-1/18"),
        _PLACES,
    )


@theorem
def the_harmonic_well_has_equal_steps():
    """The levels are n + 1/2 steps, as `wells` says."""
    frequency = quantity("1 Hz")
    step = _constants.planck * frequency
    return all(
        _wells.harmonic_energy(n, frequency) == (n + _half) * step for n in range(7)
    ) and all(
        stationary(oscillator_wave(n), lambda x: x * x / 2, n + _half, _LINE) for n in range(7)
    )


@theorem
def a_box_holds_sines():
    """Between walls at 0 and pi, the sine with n bumps has energy n^2 / 2.

    One and a half bumps solve the equation too, but they break off at the far wall.
    """
    # Lengths here are in units in which the box is pi wide.
    walls = [(exact(0),), (pi,)]

    def bumps(n):
        """The wave sin(n x), with n half waves, or bumps, between the walls."""
        return lambda x: _calculus.sine(n * x)

    def solves(n):
        """Whether sin(n x) solves the equation, with no potential, at the
        energy n^2 / 2."""
        return stationary(bumps(n), lambda x: 0, n * n / 2, [(exact("5/7"),)])

    halfway = exact("3/2")
    return (
        all(solves(exact(n)) and ends_at_walls(bumps(n), walls) for n in (1, 2, 5))
        and solves(halfway)
        and not ends_at_walls(bumps(halfway), walls)
    )


@theorem
def a_free_packet_moves_and_spreads():
    """The exact solution. Its middle moves at the speed given while its width grows."""
    return all(moves_as_schrodinger_says(*packet(exact(v)), lambda x: 0, _EVENTS) for v in (0, 2))


@theorem
def the_packet_spreads_as_matter_waves_says():
    """Its density falls off as e^(-x^2 / (1 + t^2)), so the spread grows by sqrt(1 + t^2).

    In ordinary units, one unit of time is the mass times the length squared over hbar.
    """
    length = quantity("1 nm")

    # The mass of an electron, which is 1 in the units of `packet`.
    mass_ = _particles.electron.mass
    unit = mass_ * length**2 / _constants.reduced_planck
    start = length / sqrt(2)
    spread = _matter_waves.spread_after(start, mass_, 3 * unit)
    return agrees(spread / start, sqrt(1 + exact(3) ** 2))


@theorem
def a_mixture_of_two_levels_sloshes_and_keeps_its_chance():
    """Two levels of the well together: each turns at its own rate, so the sum moves."""
    c = _calculus

    def part(wave):
        """The part, real or imaginary, picked out by `wave`, a cosine or a
        sine."""

        def whole(x, t):
            """The lowest level turning at rate 1/2, and the next turning at
            rate 3/2."""
            low = oscillator_wave(0)(x) * wave(-t / 2)
            high = oscillator_wave(1)(x) * wave(-3 * t / 2)
            return low + high

        return whole

    return moves_as_schrodinger_says(
        part(c.cosine), part(c.sine), lambda x: x * x / 2, _EVENTS
    ) and probability_flows(part(c.cosine), part(c.sine), _EVENTS)


@theorem
def a_wave_that_turns_the_wrong_way_is_refused():
    """A packet whose phase turns backwards in time is not a solution, so the
    check is not empty."""
    real, imaginary = packet(exact(2))
    return not moves_as_schrodinger_says(real, lambda x, t: -imaginary(x, t), lambda x: 0, _EVENTS)


@theorem
def a_barrier_wave_matches_inside_and_outside():
    """Inside a barrier the wave fades as e^(-k x), with k^2 / 2 the energy it lacks."""
    k = exact("3/2")
    return stationary(
        lambda x: _calculus.exponential(-k * x), lambda x: exact(2), 2 - k**2 / 2, _LINE
    )
