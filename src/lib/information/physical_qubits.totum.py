"""Real things as qubits: from the properties of a particle to the pulses that make gates.

A spin one half in a magnetic field has two levels, and its charge, mass, and g say how far apart
they are. A wave at just that frequency turns the spin, for as long as it is on. So a pulse is a
gate. The same holds for two levels of an atom, the two ways that light can shake, and a
superconducting circuit, as long as the wave leaves all other levels alone.
"""

from totum.numbers.units import as_quantity, middle

_angular = use("angular_momentum")
_constants = use("constants")
_evolution = use("time_evolution")
_m = use("matrices")
_magnetic = use("magnetic_moments")
_particles = use("particles")
_polarization = use("polarization")
_q = use("qubits")
_statistical = use("statistical_mechanics")
_chains = use("spin_chains")

# The Planck constant h, and h divided by 2 pi,
# which links an energy to a rate of turning.
_h, _hbar = _constants.planck, _constants.reduced_planck
_half = exact("1/2")


def _has_units_of(x, unit):
    """Whether x is a quantity with the same units as `unit`."""
    number = as_quantity(x)
    return number is not None and number.dimension == unit.dimension


def levels(particle, g, field):
    """The energies of a particle in a magnetic field, from its spin, charge, and mass.

    There is one for each direction that its spin can have, from the highest part along the field.
    The particle must have one elementary charge, of either sign, as `magneton` says.
    """
    if abs(particle.charge) != 1:
        raise ChemError(f"{particle.name} has charge {particle.charge}, and this needs 1 or -1")

    # The magneton of this particle, e hbar / 2m: the
    # size of a magnet that its charge and mass make.
    unit = _magnetic.magneton(particle.mass)
    sign = 1 if particle.charge > 0 else -1
    return [
        _magnetic.level_energy(sign * abs(g), unit, m, field)
        for m in _angular.directions(particle.spin)
    ]


def frequency(particle, g, field):
    """The frequency that turns this particle's spin, if it can be a qubit at all."""
    found = levels(particle, g, field)
    if len(found) != 2:
        raise ChemError(f"{particle.name} has {len(found)} levels in a field, and a qubit has 2")
    if agrees(found[0], found[1]):
        raise ChemError("without a field both levels are the same, and no frequency turns the spin")

    # A photon of this frequency carries just the
    # energy between the two levels: E = h f.
    return abs(found[0] - found[1]) / _h


def turning_rate(g, unit, wave):
    """How fast a wave at the right frequency turns a spin, as an angle per time.

    `wave` is the largest magnetic field of the wave, which shakes along one line. That is the sum
    of two fields that go around in opposite ways, and only the one that keeps up with the spin
    counts. It has half the size.
    """
    if not (_has_units_of(wave, _tesla) and _has_units_of(unit, _magnetic.bohr_magneton)):
        raise ChemError("a magnetic field in T turns a magnet, whose size `magneton` gives in J/T")

    # The magnet turns at g times the magneton times
    # the field, over hbar; half of that field counts.
    return abs(g) * unit * wave / (2 * _hbar)


def pulse_time(share, rate):
    """How long a wave must be on to turn a qubit by this share of a whole turn."""
    if not _has_units_of(rate, 1 / quantity("1 s")):
        raise ChemError("the rate of a pulse is an angle per time, such as `turning_rate` gives")
    if not (share > 0 and rate > 0 * rate):
        raise ChemError("a pulse turns by a share above zero, at a rate above zero")

    # A whole turn is 2 pi radians, so a share of
    # it takes 2 pi times the share, over the rate.
    return 2 * pi * share / rate


def _weak_and_long(strength, share):
    """The wave turns the spin over 40 times more slowly than the spin itself, by 1/5 to 4/5."""
    return 0 < strength < 1 / 40 and 1 / 5 <= share <= 4 / 5


def _shake_the_spin(strength, share):
    """Follow the spin in a field that shakes along one line, 40 steps for each of its rounds.

    Both halves of the wave are there, and nothing turns along. Time is counted in radians of the
    spin. The answer is an estimate: twice as many steps change it by about 2e-5.
    """
    # How long to follow, in radians of the spin, for the pulse
    # to turn it by the share, and how many steps that takes.
    total = middle(2 * pi * share / strength).value
    steps = int(share / strength * 40) + 1
    step = total / steps

    # The spin starts up: amplitude 1 for up, and 0 for
    # down, each split into its real and imaginary parts.
    ar, ai, br, bi = exact(1), exact(0), exact(0), exact(0)

    # Half of the turn around the field goes before the shaking, and half after it.
    c, s = middle(cos(step / 4)).value, middle(sin(step / 4)).value
    for k in range(steps):
        # The push of the wave in this step, at the middle of it: its strength
        # times the cosine of the time, as the field shakes along one line.
        push = strength * middle(cos((k + _half) * step)).value * step

        # For a push this small, three terms of each series are right to 1e-12.
        co, si = 1 - push**2 / 2 + push**4 / 24, push - push**3 / 6 + push**5 / 120
        for turned_ in (True, False, True):
            if turned_:  # e^(-i step/4) for up, and its opposite for down.
                ar, ai, br, bi = c * ar + s * ai, c * ai - s * ar, c * br - s * bi, c * bi + s * br
            else:
                # The push turns the spin around x: up and down
                # each take a share of the other's amplitude.
                ar, ai, br, bi = (
                    co * ar + si * bi,
                    co * ai - si * br,
                    co * br + si * ai,
                    co * bi - si * ar,
                )

        # Keep the middle of each amplitude, to 24 digits,
        # and leave its bound behind: an estimate.
        ar, ai, br, bi = (middle(x) for x in (ar, ai, br, bi))

    # The chance to find the spin down: the squared size of its amplitude.
    return br**2 + bi**2


@reduction(
    of=_shake_the_spin,
    when=_weak_and_long,
    tried=[
        # A pulse that ends after whole rounds of the spin is nearly perfect, so these do not.
        (exact("1/41"), _half),
        (exact("1/41"), 4 / 5),
        (exact("1/43"), 1 / 5),
    ],
    within=exact("0.02"),
)
def chance_flipped(strength, share):
    """The chance that a pulse has flipped a spin, if it turns it by this share of a whole turn.

    `strength` is the rate of that turning next to the spin's own, which does not matter as long
    as it is small. This is what lets a pulse be read as a gate.

    It is furthest off, by 1.7%, at a strength near 1/40, for pulses near 1/5 or 4/5 of a turn that
    stop between two rounds of the spin. Pulses closer to nothing or to a whole turn hardly flip
    the spin, so that the same stray push is a larger share of the chance: 3.5% at 1/10.
    """
    return sin(pi * share) ** 2


def pulse(share, shift=0):
    """What a pulse does, as a matrix seen while turning along with the spin.

    `shift` says by which share of a whole turn the wave is delayed. It picks the axis: 0 for x
    and 1/4 for y.
    """
    # The delay of the wave turns its axis from x towards y.
    axis = _m.pauli_x * turn(shift).re + _m.pauli_y * turn(shift).im

    # The wave turns the spin as the energy axis / 2
    # would, for 2 pi times the share.
    return _evolution.change(axis * _half, 2 * pi * share)


def same_but_for_a_phase(one, other):
    """Whether two gates do the same to every state. A phase of the whole cannot be seen."""
    # One gate after the other undone. If they are the same, what is left is
    # a phase times the identity, and it is unitary, so the phase has size 1.
    left = one @ other.dagger
    size = left.shape[0]
    return _m.same(left, _m.identity(size) * left.rows[0][0]) and _m.unitary(left)


def linked(rounds):
    """Two spins whose link shifts each one's frequency by J / 2, up or down, for a time.

    The energy is h J / 4 for spins that are alike, and minus that for opposite ones. `rounds` is
    J times the time, a plain number, so the result is exact.
    """
    # The outcomes 00 and 11 are alike and get the
    # conjugate turn; 01 and 10 get the turn itself.
    ahead = turn(exact(rounds) / 4)
    return _m.diagonal(ahead.conjugate, ahead, ahead, ahead.conjugate)


# A superconducting circuit: an island that pairs of electrons enter by tunnelling (a transmon).


def _circuit_levels(junction, charging, offset=0, reach=16):
    """The two lowest steps of energy, counted from the charge on the island, pair by pair."""
    # The charges on the island, counted in pairs of electrons, from
    # -reach to reach. The energy has 4 E_C (n - offset)^2 on the
    # diagonal, for charging, and -E_J / 2 for one pair tunnelling.
    pairs = range(-reach, reach + 1)
    rows = [
        [
            4 * charging * (a - offset) ** 2 if a == b else -junction / 2 * int(abs(a - b) == 1)
            for b in pairs
        ]
        for a in pairs
    ]

    # Find the three lowest eigenvalues by halving,
    # between a bound below and one above them all.
    energy, top = _m.Matrix(rows), 3 * junction + 12 * charging
    found = [_m.eigenvalue(energy, k, -junction - charging, top, halvings=30) for k in range(3)]
    return found[1] - found[0], found[2] - found[1]


def _much_stronger_junction(junction, charging):
    """The energy of the junction is from 50 to 1000 times that of one charge on the island."""
    return charging > 0 and 50 * charging <= junction <= 1000 * charging


def _count_the_pairs(junction, charging):
    """Let pairs of electrons hop on and off the island, and find the lowest two levels."""
    return _circuit_levels(junction, charging)[0]


@reduction(
    of=_count_the_pairs,
    when=_much_stronger_junction,
    tried=[(exact(50), exact(1)), (exact(200), exact(1)), (exact(1000), exact(1))],
    within=exact("0.005"),
)
def circuit_gap(junction, charging):
    """The energy of a superconducting qubit: root(8 E_J E_C) - E_C (Koch and others, 2007).

    The junction acts as a spring that gets softer further out. So the second step is smaller than
    the first by about E_C, and a wave can be tuned to the first alone.

    It is 0.3% off at a ratio of 50 and gets better with a stronger junction. It was compared up to
    1000. Far above that the 33 charges that the raw physics counts are too few to say more.
    """
    return sqrt(8 * junction * charging) - charging


# A field of one tesla, and the two particles that are made into qubits.
_tesla = quantity("1 T")
_electron, _proton = _particles.electron, _particles.proton


@theorem
def a_particle_says_at_which_frequency_it_is_a_qubit():
    """In 1 T, electrons answer at 28.025 GHz, and protons at 42.577 MHz.

    CODATA gives both frequencies for each tesla. They are not independent of the g and the mass
    used here, which come from the same adjustment, so this checks the way from one to the other.
    """
    # Each frequency of the theorem is compared with the CODATA value for 1 T.
    electron = frequency(_electron, _magnetic.electron_g, _tesla)
    proton = frequency(_proton, _magnetic.proton_g, _tesla)
    return (
        agrees(electron, measured("28024.9513861(87) MHz", use("sources").codata_2022))
        and agrees(proton, _constants.proton_resonance_per_tesla_codata * _tesla)
        and agrees(
            electron, _magnetic.resonance(_magnetic.electron_g, _magnetic.bohr_magneton, _tesla)
        )
    )


@theorem
def opposite_charges_have_opposite_levels():
    """An electron has the least energy against the field, and a proton along it."""
    electron = levels(_electron, _magnetic.electron_g, _tesla)
    proton = levels(_proton, _magnetic.proton_g, _tesla)
    return electron[0] > electron[1] and proton[0] < proton[1]


@theorem
def a_stronger_wave_makes_a_faster_gate():
    """A wave of 1 mT flips an electron in 36 ns, and a proton in 23 us. One of 2 mT takes half."""

    def times(wave):
        """How long a pulse takes to flip the electron,
        then the proton, in a wave this strong.
        """
        return [
            pulse_time(_half, turning_rate(g, unit, quantity(wave)))
            for g, unit in (
                (_magnetic.electron_g, _magnetic.bohr_magneton),
                (_magnetic.proton_g, _magnetic.nuclear_magneton),
            )
        ]

    electron, proton = times("1 mT")
    return (
        abs(electron - quantity("35.7 ns")) < quantity("0.1 ns")
        and abs(proton - quantity("23.5 us")) < quantity("0.1 us")
        and all(
            agrees(slow, 2 * fast)
            for slow, fast in zip((electron, proton), times("2 mT"), strict=True)
        )
    )


@theorem
def a_strong_wave_is_not_a_clean_gate():
    """If it turns the spin half as fast as the spin itself, the other half of the wave matters.

    After a fifth of a turn the chance is then over 40% away from that of a weak wave.
    """
    # A wave that turns the spin at half its own
    # rate, for a fifth of a turn: out of range.
    case = (exact("1/2"), 1 / 5)
    return not chance_flipped.applies(*case) and chance_flipped.gap(*case) > exact("0.4")


@theorem
def pulses_are_gates():
    """The time that a wave is on gives the angle, and its delay the axis."""
    return all(
        _m.same(pulse(share, shift), _q.as_matrix(1, _q.turned(0, share, around)))
        for share in (1 / 4, 1 / 3, 1 / 2)
        for shift, around in ((0, "x"), (1 / 4, "y"))
    )


@theorem
def two_pulses_make_a_hadamard():
    """A quarter turn around y, then half a turn around x. Pulses around x and y make any gate."""
    # A quarter turn around y and half a turn around x give a
    # Hadamard. A turn around z, the eighth, is made of turns
    # around x and y, a quarter there and a quarter back.
    steps = (_q.turned(0, 1 / 4, "y"), _q.turned(0, 1 / 2, "x"))
    around_z = (_q.turned(0, 1 / 4, "x"), _q.turned(0, 1 / 8, "y"), _q.turned(0, -1 / 4, "x"))
    return same_but_for_a_phase(_q.as_matrix(1, *steps), _q.as_matrix(1, _q.hadamard(0))) and any(
        same_but_for_a_phase(_q.as_matrix(1, *around_z), _q.as_matrix(1, gate))
        for gate in (_q.eighth(0), *_q.undone(_q.eighth(0)))
    )


@theorem
def waiting_links_two_spins():
    """After a time of 1 / 2J the link has reversed one sign, but for turns of each spin alone.

    With a Hadamard on one side before and after, that is a controlled flip. A link of 200 Hz
    between two nuclei in a molecule does it in 2.5 ms.
    """
    # A link left on for 1 / 2J, with a quarter turn
    # of each spin undone, is a controlled sign flip.
    alone = (_q.phase_by(0, -1 / 4), _q.phase_by(1, -1 / 4))
    waited = _q.as_matrix(2, *alone) @ linked(1 / 2)
    sign = _q.controlled(_q.sign_flip(1), 0)
    both = (_q.hadamard(1), sign, _q.hadamard(1))
    return same_but_for_a_phase(waited, _q.as_matrix(2, sign)) and _q.circuits_do_the_same(
        2, both, (_q.controlled_not(0, 1),)
    )


@theorem
def electrons_that_touch_trade_places():
    """If two spins feel J S.S, they have swapped after half a round of J. Halfway is a gate, too.

    This is how electrons in neighbouring traps are entangled.
    """
    # The energy J S.S of two spins, written
    # as a matrix over their four outcomes.
    names = _q.outcomes(2)
    columns = [_chains.swapping({name: turn(0)}) for name in names]
    energy = _m.Matrix([column.get(name, 0) for column in columns] for name in names)

    # A whole round of J swaps the two; half
    # a round is the square root of the swap.
    whole, part = (_evolution.change(energy, pi * share) for share in (1, _half))
    swap = _q.as_matrix(2, _q.swap(0, 1))
    return same_but_for_a_phase(whole, swap) and same_but_for_a_phase(part @ part, swap)


@theorem
def a_slice_of_crystal_is_a_gate_for_light():
    """A slice that delays one way of shaking by half a wave flips a photon, or makes a Hadamard."""
    # A delay of pi is half a wave. The slice at 45 degrees
    # flips the photon, at 22.5 degrees it makes a Hadamard.
    delay = pi
    flip = _polarization.retarder(pi / 4, delay)
    half = _polarization.retarder(pi / 8, delay)
    return same_but_for_a_phase(flip, _q.as_matrix(1, _q.flip(0))) and same_but_for_a_phase(
        half, _q.as_matrix(1, _q.hadamard(0))
    )


@theorem
def a_spring_cannot_be_a_qubit():
    """Its steps are all alike, so a wave that takes it up one step takes it up the next.

    A circuit with a junction has a second step that is smaller, by 5% to 15% here.
    """
    # The energies of a junction 50 times stronger than
    # the charging: the second step against the first.
    first, second = _circuit_levels(exact(50), exact(1))
    return exact("0.05") < 1 - second / first < exact("0.15")


@theorem
def a_stronger_junction_ignores_stray_charges():
    """A charge nearby shifts the gap by over a third at E_J = E_C, and by under 1e-4 at 50."""

    def shift(junction):
        """How much a stray half pair of charge
        changes the first gap, as a share of it.
        """
        still, moved = (
            _circuit_levels(exact(junction), exact(1), offset)[0] for offset in (0, _half)
        )
        return abs(still - moved) / still

    return (
        shift(1) > 1 / 3
        and shift(50) < exact("1e-4")
        and not circuit_gap.applies(exact(1), exact(1))
    )


@theorem
def qubits_must_be_cold():
    """At 5 GHz and 20 mK, fewer than 1 in 100,000 are excited by heat. At 300 K it is half."""
    # The energy of a photon at 5 GHz, against the heat at each temperature.
    gap = _h * quantity("5 GHz")
    cold, warm = (_statistical.boltzmann_ratio(gap, quantity(heat)) for heat in ("20 mK", "300 K"))
    return cold < exact("1e-5") and warm > exact("0.999")


@theorem
def an_atom_is_a_qubit_that_everyone_agrees_on():
    """Two levels of caesium are 9192631770 Hz apart, as that is what a second means.

    So the number is true by definition, and what is checked is only that the state comes back
    after one round of it. Every caesium atom has the same levels, while each circuit has to be
    measured.
    """
    # One period of the caesium wave, and the energy
    # of half the gap times Z, run for that long.
    round_ = 1 / quantity("9192631770 Hz")
    level = _evolution.change(_m.pauli_z * (_h / round_ / 2), round_, _hbar)
    return same_but_for_a_phase(level, _m.identity(2)) and 9192631770 * round_ == quantity("1 s")
