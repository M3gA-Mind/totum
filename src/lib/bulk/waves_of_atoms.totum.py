"""Waves along atoms joined by springs, and the heat that they carry.

Atoms in a crystal are bound to their neighbours, so a push at one place runs on as a wave.
Waves of every length can exist, and each is a swing that takes up energy in quanta. This is
where the speed of sound, the gap between two kinds of atoms, the heat capacity of a solid
(Debye), and thermal expansion come from. Atoms are followed in time on a ring of masses and
springs; sums over their waves and a bond that is not symmetric are held against the formulas.
"""

from math import isqrt

from totum.numbers.units import middle

use("sources")

# The gas constant R, Boltzmann's constant k, the reduced Planck constant
# (Planck's over 2 pi), and Avogadro's number, 6.022e23 atoms in a mole.
_constants = use("constants")
_R, _k, _hbar = _constants.gas_constant, _constants.boltzmann, _constants.reduced_planck
_avogadro = _constants.avogadro

# Molar masses, bodies followed step by step in time, molecules that swing, and
# Einstein's solid.
_matter = use("matter")
_bodies = use("interacting_bodies")
_counting = use("counting")
_oscillations = use("oscillations")
_solids = use("solids")

_metre, _kelvin = quantity("1 m"), quantity("1 K")


# What may stand for a number: a whole number, an exact fraction, or a quantity.
_NUMBER = (int, type(exact(1)), Quantity)
_PLAIN = pi.dimension  # the dimension of a number with no unit


def _in(unit, **values):
    """Refuse a value that is not a number, or not in `unit` or one of its kind. `None` as the
    unit asks for a plain number."""
    for name, x in values.items():
        # True and False are whole numbers to Python, but not here.
        number = isinstance(x, int | type(exact(1))) and not isinstance(x, bool)
        if unit is None:
            fine = number or (isinstance(x, Quantity) and x.dimension == _PLAIN)
        else:
            fine = isinstance(x, Quantity) and x.dimension == quantity(f"1 {unit}").dimension
        if not fine:
            how = (
                "a plain number" if unit is None else f"a quantity in {unit} or a unit of its kind"
            )
            raise ChemError(f"the {name.rstrip('_')} must be {how}: it is {x!r}")


def _need(unit, **values):
    """Refuse a value of the wrong kind (see `_in`), or one that is not above zero."""
    _in(unit, **values)

    # `0 * x` is a zero in the unit of x, so that the two can be compared.
    for name, x in values.items():
        if not x > 0 * x:
            raise ChemError(f"the {name.rstrip('_')} must be above zero: it is {x}")


def _above_zero(*values):
    """Whether every value is above zero. It never raises, so that a range can use it."""
    return all(x > 0 * x for x in values)


# Waves on a chain of equal atoms.


def chain_frequency(mass_, stiffness, spacing, wavenumber):
    """The angular frequency of a wave of this wavenumber on a chain of equal masses (rad/s).

    Each atom feels a spring to each neighbour, so the pull on it follows the difference between
    its neighbours' displacements. The result is twice the swing of one atom on one spring,
    times the sine of half the phase shift between neighbours.
    """
    _need("kg", mass_=mass_)
    _need("N/m", stiffness=stiffness)
    _need("m", spacing=spacing)
    _in("m^-1", wavenumber=wavenumber)

    # The phase shift between neighbours is the wavenumber times the spacing.
    return 2 * sqrt(stiffness / mass_) * abs(sin(wavenumber * spacing / 2))


def _first_zone(frequency, mass_, stiffness, spacing, wavenumber):
    """The wave is longer than two spacings: the wavenumber is at most pi over the spacing."""
    if not _above_zero(mass_, stiffness, spacing):
        return False

    # The edge of the zone itself, a phase of exactly pi, is in it.
    phase = abs(wavenumber) * spacing
    return agrees(phase, pi) or phase < pi


@law(
    when=_first_zone,
    source="Wikipedia, Phonon, https://en.wikipedia.org/wiki/Phonon",
)
def dispersion(frequency, mass_, stiffness, spacing, wavenumber):
    """The frequency of a wave on a chain depends on its wavelength, and not as a straight line.

    Waves shorter than two spacings repeat one of the longer ones, so only the first zone is new.
    """
    return agrees(frequency, chain_frequency(mass_, stiffness, spacing, wavenumber))


def _long_wave(frequency, wavenumber, speed, spacing):
    """The wave is more than 60 spacings long: the wavenumber times the spacing is below 1/10."""
    # The wavenumber squared is above zero whichever way the wave runs, but not
    # if it is zero.
    return _above_zero(speed, spacing, wavenumber * wavenumber) and abs(
        wavenumber
    ) * spacing < exact("1/10")


@law(
    when=_long_wave,
    source="Wikipedia, Phonon, https://en.wikipedia.org/wiki/Phonon",
)
def sound_speed(frequency, wavenumber, speed, spacing):
    """Long waves all travel at one speed, the speed of sound: frequency over wavenumber.

    Approximate: the true speed is lower by (wavenumber times spacing) squared over 24, which
    is 0.04% at the edge of the range.
    """
    # A wave runs at frequency over wavenumber; it must be within 0.05% of the
    # speed of sound.
    return abs(frequency / (speed * wavenumber) - 1) < exact("5e-4")


def chain_speed_of_sound(mass_, stiffness, spacing):
    """The slow limit of the dispersion: the spacing times the square root of spring over mass."""
    _need("kg", mass_=mass_)
    _need("N/m", stiffness=stiffness)
    _need("m", spacing=spacing)
    return spacing * sqrt(stiffness / mass_)


# Two kinds of atoms.


def diatomic_frequency(light, heavy, stiffness, cell, wavenumber, optical: bool):
    """The angular frequency of a wave on a chain of alternating atoms joined by equal springs.

    `cell` is the length that holds one of each. The acoustic branch starts at zero and the
    optical one above it. The acoustic one is found from the product of the two roots, so
    that nothing is subtracted from nearly itself.
    """
    _need("kg", light=light, heavy=heavy)
    _need("N/m", stiffness=stiffness)
    _need("m", cell=cell)
    _in("m^-1", wavenumber=wavenumber)

    # The two frequencies squared are the roots of a quadratic: `together` plus
    # or minus the root of `together` squared less `shared`. The product of the
    # two roots is `shared`.
    together = stiffness * (1 / light + 1 / heavy)
    shared = 4 * stiffness**2 * sin(wavenumber * cell / 2) ** 2 / (light * heavy)
    top = sqrt(together + sqrt(together**2 - shared))
    if optical:
        return top
    return sqrt(shared) / top


def _unequal(top_of_acoustic, bottom_of_optical, light, heavy, stiffness):
    """The two masses differ."""
    return _above_zero(light, stiffness) and middle(light) < middle(heavy)


@law(
    when=_unequal,
    source="Wikipedia, Phonon, https://en.wikipedia.org/wiki/Phonon",
)
def gap_between_branches(top_of_acoustic, bottom_of_optical, light, heavy, stiffness):
    """With two kinds of atoms, waves have a gap: none has a frequency between two limits.

    The acoustic branch ends at the root of 2 springs over the heavy mass, where only the heavy
    atoms move. The optical branch starts above that, at 2 springs over the light mass.
    """
    return (
        agrees(top_of_acoustic, sqrt(2 * stiffness / heavy))
        and agrees(bottom_of_optical, sqrt(2 * stiffness / light))
        and top_of_acoustic < bottom_of_optical
    )


# The dynamical matrix: what every crystal's waves come from, and why sound starts at zero.
_BARONI = (
    "Baroni, de Gironcoli, Dal Corso and Giannozzi, Phonons and related crystal properties from"
    " density-functional perturbation theory, Rev. Mod. Phys. 73, 515 (2001),"
    " doi:10.1103/RevModPhys.73.515, arXiv:cond-mat/0012092, eqs. 82 to 84"
)
_ACOUSTIC_SUM = (
    "Zhou, Sadigh, Aberg, Xia and Ozolins, Compressive sensing lattice dynamics. II, Phys. Rev. B"
    " 100, 184309 (2019), doi:10.1103/PhysRevB.100.184309, arXiv:1805.08903, eqs. 4 and 7"
)


def onsite_constant(couplings):
    """The force constant of an atom on itself, from those that join it to every other atom.

    Moving the whole crystal at once costs nothing, so the pull of an atom's own shift must
    cancel the pulls of all the others: C(0, 0) = - the sum of C(0, R) over the rest (the
    acoustic sum rule). A spring of stiffness k joining two atoms gives each a coupling of -k.
    """
    couplings = list(couplings)
    if not couplings:
        raise ChemError("give the force constants that join the atom to at least one other")
    for coupling in couplings:
        _in("N/m", coupling=coupling)
    return -sum(couplings[1:], couplings[0])


def _joined(onsite, left, right):
    """The atom is joined to both of its neighbours, by springs that pull it back.

    Each neighbour's coupling is below zero, as a stretched spring's is."""
    return left < 0 * left and right < 0 * right


@law(when=_joined, source=_ACOUSTIC_SUM)
def acoustic_sum_rule(onsite, left, right):
    """An atom's force constant on itself is minus the sum of those that join it to the others.

    Here for an atom of a chain, with its two neighbours. It holds because moving every atom by
    the same amount does not change the energy, so no force can follow from it.
    """
    return onsite == onsite_constant((left, right))


def two_atom_dynamical_matrix(first, second, near, far, cell, wavenumber):
    """The dynamical matrix of a chain whose cell holds two atoms, joined in turn by two springs.

    The springs `near` and `far` join the first atom to the second in its own cell and in the
    cell before. Each atom's force constant on itself is near + far, by the acoustic sum rule.
    The matrix is C(q) / root(M M'), with C(q) the force constants summed with the phase of
    each cell (Baroni and others, eq. 82). It returns the two diagonal entries and the squared
    size of the one off the diagonal, k_n^2 + k_f^2 + 2 k_n k_f cos(q a), over M M'.
    """
    _need("kg", first=first, second=second)
    _need("N/m", near=near, far=far)
    _need("m", cell=cell)
    _in("m^-1", wavenumber=wavenumber)
    onsite = onsite_constant((-near, -far))
    coupling = near**2 + far**2 + 2 * near * far * cos(wavenumber * cell)
    return onsite / first, onsite / second, coupling / (first * second)


def two_atom_determinant(first, second, near, far, cell, wavenumber):
    """The determinant of the two-atom dynamical matrix, 4 k_n k_f sin^2(q a / 2) / (M M').

    With each atom's force constant on itself near + far, by the acoustic sum rule, the
    product of the diagonal less the squared coupling is (k_n + k_f)^2 - k_n^2 - k_f^2
    - 2 k_n k_f cos(q a) = 2 k_n k_f (1 - cos(q a)) over M M'. Written with the sine it is
    never below zero, and exactly zero at q = 0, without subtracting two large numbers.
    """
    _need("kg", first=first, second=second)
    _need("N/m", near=near, far=far)
    _need("m", cell=cell)
    _in("m^-1", wavenumber=wavenumber)
    return 4 * near * far * sin(wavenumber * cell / 2) ** 2 / (first * second)


def two_atom_frequency(first, second, near, far, cell, wavenumber, optical: bool):
    """A root of det(D - omega^2) = 0 for the two-atom chain: its acoustic or optical branch.

    The squares of the two roots add to the trace of D and multiply to its determinant
    (Baroni and others, eq. 84). The acoustic one is found from that product, as in
    `diatomic_frequency`, so that nothing is subtracted from nearly itself. The gap between
    the two squares, trace^2 - 4 det, is written as (D_11 - D_22)^2 plus four times the
    squared coupling, ((k_n - k_f)^2 + 4 k_n k_f cos^2(q a / 2)) / (M M'). Where the branches
    meet, for equal atoms and equal springs at the edge of the zone, that gap is zero, and its
    root cannot be told from that of a number below zero: the frequency is refused there.
    """
    own_first, own_second, _ = two_atom_dynamical_matrix(first, second, near, far, cell, wavenumber)
    trace = own_first + own_second
    product = two_atom_determinant(first, second, near, far, cell, wavenumber)
    coupling = ((near - far) ** 2 + 4 * near * far * cos(wavenumber * cell / 2) ** 2) / (
        first * second
    )
    top = sqrt((trace + sqrt((own_first - own_second) ** 2 + 4 * coupling)) / 2)
    if optical:
        return top
    return sqrt(product) / top


def _two_atom_zone(frequency, first, second, near, far, cell, wavenumber):
    """The masses, the springs and the cell are above zero, and the wave is in the first zone.

    The first zone holds the wavenumbers up to pi over the cell."""
    if not _above_zero(first, second, near, far, cell):
        return False
    phase = abs(wavenumber) * cell
    return agrees(phase, pi) or phase < pi


@law(when=_two_atom_zone, source=_BARONI)
def two_atom_branches(frequency, first, second, near, far, cell, wavenumber):
    """A wave on a two-atom chain has a frequency that makes det(D(q) - omega^2) zero.

    For a two by two matrix that says omega^2 (trace - omega^2) = det D. With the acoustic sum
    rule det D is 4 k_n k_f sin^2(q a / 2) / (M M'), so the acoustic branch starts at zero.
    """
    own_first, own_second, coupling = two_atom_dynamical_matrix(
        first, second, near, far, cell, wavenumber
    )
    square = frequency**2
    return agrees(square * (own_first + own_second - square), own_first * own_second - coupling)


# Raw physics: a ring of masses and springs, followed step by step.


def _ring_spring(stiffness, bond, ring):
    """The pull between two atoms of a ring of length `ring`, felt only by neighbours."""

    def pull(one, other):
        """The force of the spring between two neighbours.

        It is nothing if the two are not neighbours.
        """
        # On a ring, the last atom is the first one's neighbour: look across the
        # seam both ways.
        for wrap in (0 * ring, ring, -ring):
            away = other.place[0] - one.place[0] + wrap
            if abs(away) < bond * 3 / 2:
                # The spring pulls in proportion to how far it is stretched
                # beyond its rest length.
                return [stiffness * (away - bond if away > 0 * away else away + bond)]
        return [0 * stiffness * bond]

    return pull


def _swing_of_a_ring(masses, stiffness, bond, shifts):
    """Shift atoms of a ring from their places, let go, and time a quarter swing of the first one.

    The pattern of `shifts` must be a pure standing wave, so that every atom swings alike. The
    answer is the angular frequency.

    A step is 1/120 of the shortest swing of one atom on one spring. The bounds of the answer do
    not cover that size: with half the step it moves by 1.1e-5 at most, a third of the least
    `within` below and a tenth of it above.
    """
    # Each atom starts at its place on the ring, shifted by its share of the
    # wave, and at rest.
    ring = bond * len(masses)
    atoms = [
        _bodies.body(m, (i * bond + u,), (quantity("0 m/s"),))
        for i, (m, u) in enumerate(zip(masses, shifts, strict=True))
    ]

    # Watch the first atom shifted forward. It reaches its place a quarter swing
    # after it is let go.
    watched = next(i for i, u in enumerate(shifts) if u > 0 * u)
    step = sqrt(min(masses) / stiffness) / 120
    path = _bodies.follow(atoms, _ring_spring(stiffness, bond, ring), step)
    for passed, state in enumerate(path, start=1):
        off = state[watched].place[0] - watched * bond
        if off < 0 * off:
            # It has just passed its place: take back the time since, at its
            # present speed.
            over = off / state[watched].velocity[0]
            return pi / 2 / (passed * step - over)

    # A swinging atom always comes back through its place, so the loop always
    # returns.
    raise ChemError("unreachable")


def _follow_a_standing_wave(mass_, stiffness, spacing, atoms, mode):
    """Put `atoms` equal masses on a ring, shift them as a standing wave, and follow them.

    Atom `j` is shifted by a tenth of the spacing times cos(2 pi mode j / atoms).
    """
    shifts = [spacing / 10 * cos(2 * pi * mode * j / atoms) for j in range(atoms)]
    return _swing_of_a_ring([mass_] * atoms, stiffness, spacing, shifts)


def _whole_waves(mass_, stiffness, spacing, atoms, mode):
    """The ring has 3 to 16 atoms, and the wave number is from 1 to half the number of atoms."""
    return (
        _above_zero(mass_, stiffness, spacing)
        and isinstance(atoms, int)
        and (isinstance(mode, int) and not isinstance(mode, bool))
        and 3 <= atoms <= 16
        and mode >= 1
        and 2 * mode <= atoms
    )


@reduction(
    of=_follow_a_standing_wave,
    when=_whole_waves,
    tried=[
        (quantity("1 g"), quantity("10 N/m"), quantity("1 m"), 8, 1),
        (quantity("4 g"), quantity("3 N/m"), quantity("2 m"), 8, 2),
        (quantity("1 g"), quantity("10 N/m"), quantity("1 m"), 8, 4),
    ],
    within=exact("2e-4"),
)
def standing_wave_frequency(mass_, stiffness, spacing, atoms, mode):
    """The frequency of one standing wave on a ring of atoms, from the dispersion of a chain.

    Following every atom is the raw way. The dispersion gives the same number in one line.

    The raw way takes 0.2 s for a ring of 8 atoms, 1.7 s for 16, and 17 s for 32 (the work grows
    as the cube of the atoms), so the range stops at 16.
    """
    return chain_frequency(mass_, stiffness, spacing, 2 * pi * mode / (atoms * spacing))


def _follow_a_band_edge(light, heavy, stiffness, edge):
    """Make a ring of eight alternating atoms swing as one pure wave, and follow it.

    `edge` is 0 where only heavy atoms swing, 1 where only light ones do, and 2 where all do
    with the centre of mass at rest.
    """
    bond, a = quantity("1 m"), quantity("0.01 m")
    masses = [light, heavy] * 4

    # Light atoms sit at even places and heavy ones at odd places. At edges 0
    # and 1, each moving atom swings against the next one of its kind; at edge 2
    # the light ones swing against the heavy ones, each kind as a whole, shifted
    # so that the centre of mass stays still.
    if edge == 0:
        shifts = [0 * a if i % 2 == 0 else a * (-1) ** (i // 2) for i in range(8)]
    elif edge == 1:
        shifts = [a * (-1) ** (i // 2) if i % 2 == 0 else 0 * a for i in range(8)]
    else:
        shifts = [a * heavy / light if i % 2 == 0 else -a for i in range(8)]
    return _swing_of_a_ring(masses, stiffness, bond, shifts)


def _two_kinds(light, heavy, stiffness, edge):
    """The atoms differ, and the heavy one is at most 30 times the light one."""
    if not _above_zero(light, heavy, stiffness):
        return False
    return edge in (0, 1, 2) and middle(light) < middle(heavy) <= 30 * middle(light)


@reduction(
    of=_follow_a_band_edge,
    when=_two_kinds,
    tried=[
        (quantity("1 g"), quantity("30 g"), quantity("10 N/m"), 2),
        (quantity("1 g"), quantity("1.01 g"), quantity("10 N/m"), 0),
        (quantity("1 g"), quantity("4 g"), quantity("10 N/m"), 0),
        (quantity("1 g"), quantity("4 g"), quantity("10 N/m"), 1),
        (quantity("1 g"), quantity("4 g"), quantity("10 N/m"), 2),
        (quantity("3 g"), quantity("5 g"), quantity("2 N/m"), 1),
    ],
    within=exact("1e-4"),
)
def band_edge(light, heavy, stiffness, edge):
    """The three special frequencies of two kinds of atoms, from the formula for two branches.

    Edge 0 is the top of the acoustic branch, edge 1 the bottom of the optical branch, and
    edge 2 the top of the optical branch, where a swing is as in a molecule of two atoms.

    With equal atoms the two edges meet and the formula has no gap to give. With a heavy atom
    over 30 times the light one, the light atoms of the swing at edge 2 start 0.3 of a bond
    away or more, and the stepped ring no longer treats them as bonded to the same neighbours.
    """
    _counting.no_truth_values(edge=edge)
    # A cell holds one light and one heavy atom, 1 m apart as on the ring.
    cell = quantity("2 m")

    # Edge 2 is the optical branch at wavenumber zero; edges 0 and 1 are both
    # branches at the zone edge, pi over the cell.
    if edge == 2:
        return diatomic_frequency(light, heavy, stiffness, cell, 0 * pi / cell, True)
    return diatomic_frequency(light, heavy, stiffness, cell, pi / cell, edge == 1)


# Heat held by waves.


def _debye_integral(x):
    """The integral of t^4 e^t / (e^t - 1)^2 from 0 to x, by Simpson's rule, 16 steps per unit.

    The sum is done with 16 steps a unit and again with 8. Simpson's error falls with the fourth
    power of the step, so the two differ by about 15 times the error of the finer one. The bound
    is twice that difference over 15: an estimate, not a proof. At x = 1 it is 5e-8 (the finer sum
    is off by 2.6e-8, found with 16 times the steps) and at x = 0.23 it is 3e-9 (off by 1.7e-9).
    The sum is cut at 60, where the rest of the integral is under 2e-19, and that is not in the
    bound.
    """
    top = x if x < 60 else exact(60)

    # An even count of steps, as Simpson's rule needs: about 8 a unit for the
    # rough sum, and twice that for the fine one.
    coarse = 2 * (int(4 * (top.value if isinstance(top, Quantity) else top)) + 2)
    count = 2 * coarse
    width = top / count

    # The function at each step. At t = 0 it is zero, so that point is left out.
    values = []
    for i in range(1, count + 1):
        t = i * width
        values.append(t**4 * exp(t) / (exp(t) - 1) ** 2)

    # Simpson's rule weighs the points 1, 4, 2, 4, ..., 2, 4, 1.
    fine = exact(0)
    for i, f in enumerate(values, start=1):
        fine += f * (1 if i == count else (4 if i % 2 else 2))

    # The rough sum uses every other point, so its steps are twice as wide.
    rough = exact(0)
    for i in range(2, count + 1, 2):
        rough += values[i - 1] * (1 if i == count else (4 if i // 2 % 2 else 2))
    fine, rough = fine * width / 3, rough * 2 * width / 3

    # Widen the fine sum by its estimated error, times a plain number that is 0
    # give or take 1.
    return fine + 2 * abs(fine - rough) / 15 * Quantity.bounded(exact(0), (0,) * 7, exact(1))


def debye_heat_capacity(temperature, debye_temperature):
    """The heat capacity of a mole of atoms in a solid, with all its waves up to a cutoff (Debye).

    Sound waves of every length add quanta, up to the shortest that the atoms allow, which sets
    the Debye temperature. Its coefficient is 9R, from three directions of swing.
    """
    _need("K", temperature=temperature, debye_temperature=debye_temperature)

    # The integral runs up to the Debye temperature over the temperature.
    ratio = debye_temperature / temperature
    return 9 * _R / ratio**3 * _debye_integral(ratio)


def mean_speed_of_sound(along, across):
    """The speed that stands for one push along and two across, as Debye averaged them.

    It is the cube root of 3 over (1 / along^3 + 2 / across^3).
    """
    _need("m/s", along=along, across=across)

    # A cube root, as the exponential of a third of the logarithm, taken of a
    # plain number.
    unit = quantity("1 m/s")
    return exp(log(3 / (unit**3 / along**3 + 2 * unit**3 / across**3)) / 3) * unit


def debye_temperature(speed, atoms_per_volume):
    """The temperature at which the shortest wave that atoms allow takes up a quantum."""
    _need("m/s", speed=speed)
    _need("m^-3", atoms_per_volume=atoms_per_volume)

    # The shortest wave has the wavenumber of a sphere that holds one wave for
    # each atom: the cube root of 6 pi^2 times the atoms in a volume.
    wave = exp(log(6 * pi**2 * atoms_per_volume * quantity("1 m^3")) / 3) / quantity("1 m")
    return _hbar * speed * wave / _k


def _lattice_temperature(mass_, stiffness, spacing):
    """The Debye temperature of a cubic crystal of atoms on springs."""
    # A cubic crystal holds one atom in each cube of the spacing.
    return debye_temperature(chain_speed_of_sound(mass_, stiffness, spacing), 1 / (spacing**3))


def _add_up_the_waves(mass_, stiffness, spacing, temperature):
    """Add up the quanta of every standing wave of a cubic crystal of 8 atoms a side.

    Each wave has the frequency of a chain, with the squares added over three directions, and
    swings in three ways. It gives the heat capacity of a mole of atoms.

    A crystal of 8 atoms a side has 512 waves, which is few: the sum is the raw physics and its
    bounds do not cover that size. It sits 0.060 from Debye's curve at half the Debye
    temperature, 0.015 at the Debye temperature and 0.002 from twice it up to 1000 times.
    """
    size = 8
    total = exact(0)

    # Each direction has 8 waves, numbered 0, +-1, +-2, +-3, and 4.
    for i in range(size // 2 + 1):
        for j in range(size // 2 + 1):
            for m in range(size // 2 + 1):
                # With no wave at all, the crystal only moves as a whole, and
                # holds no heat.
                if i == j == m == 0:
                    continue

                # Count the wave once for each sign of each number: 0 and 4 have
                # only one.
                count = 1
                for q in (i, j, m):
                    count *= 1 if q in (0, size // 2) else 2
                omega = sqrt(
                    sum(
                        chain_frequency(mass_, stiffness, spacing, 2 * pi * q / (size * spacing))
                        ** 2
                        for q in (i, j, m)
                    )
                )

                # A quantum of the wave, against the warmth kT; each swing then
                # holds heat as Einstein's single swing does.
                x = _hbar * omega / (_k * temperature)
                total += count * x**2 * exp(x) / (exp(x) - 1) ** 2

    # Three ways to swing for each wave, shared among the 512 atoms, for a mole
    # of atoms.
    return 3 * _R * total / size**3


def _warm(mass_, stiffness, spacing, temperature):
    """The temperature is at least half the Debye temperature of the crystal."""
    if not _above_zero(mass_, stiffness, spacing, temperature):
        return False
    return middle(temperature * 2) >= middle(_lattice_temperature(mass_, stiffness, spacing))


@reduction(
    of=_add_up_the_waves,
    when=_warm,
    # A crystal like copper, whose Debye temperature is about 340 K: at half,
    # once, and twice it.
    tried=[
        (
            quantity("63.5 g/mol") / _avogadro,
            quantity("14 N/m"),
            quantity("255 pm"),
            quantity("172 K"),
        ),
        (
            quantity("63.5 g/mol") / _avogadro,
            quantity("14 N/m"),
            quantity("255 pm"),
            quantity("350 K"),
        ),
        (
            quantity("63.5 g/mol") / _avogadro,
            quantity("14 N/m"),
            quantity("255 pm"),
            quantity("700 K"),
        ),
    ],
    within=exact("0.065"),
)
def crystal_heat_capacity(mass_, stiffness, spacing, temperature):
    """The heat capacity of a cubic crystal of atoms on springs, from Debye's formula.

    The Debye temperature follows from the speed of sound and the density. Debye cuts off the
    waves at a sphere in place of the cube of the real ones. That is off by 6% at half the
    Debye temperature and by less than 2% above it.
    """
    return debye_heat_capacity(temperature, _lattice_temperature(mass_, stiffness, spacing))


def cold_heat_capacity(temperature, debye_temperature_):
    """The heat capacity of a mole of atoms in a solid far below its Debye temperature.

    It grows as the cube of the temperature: 12 pi^4 R / 5 times (T / Debye temperature)^3.
    """
    _need("K", temperature=temperature, debye_temperature_=debye_temperature_)

    # Debye's curve when the cutoff is so far away that the integral runs to
    # infinity.
    return 12 * pi**4 * _R / 5 * (temperature / debye_temperature_) ** 3


def _very_cold(capacity, temperature, debye_temperature_):
    """The temperature is below a fortieth of the Debye temperature."""
    return _above_zero(temperature, debye_temperature_) and middle(temperature) * 40 < middle(
        debye_temperature_
    )


@law(
    when=_very_cold,
    source="Debye, Ann. Phys. 344, 789 (1912), doi:10.1002/andp.19123441404",
)
def cold_solid(capacity, temperature, debye_temperature_):
    """Far below its Debye temperature, an insulating solid holds heat as the cube of T.

    Only long sound waves take up energy then. Approximate: measured diamond lies 2% to 7%
    above it between 20 K and 50 K. The window of 10% was chosen after seeing those data (their
    largest gap is 7%), so it is not an error of the law that was known beforehand. Metals add the
    heat of their electrons, which is not here.
    """
    return abs(capacity / cold_heat_capacity(temperature, debye_temperature_) - 1) < exact("0.1")


def _not_too_cold(capacity, temperature, debye_temperature_):
    """The temperature is at least a quarter of the Debye temperature."""
    return _above_zero(temperature, debye_temperature_) and middle(temperature) * 4 >= middle(
        debye_temperature_
    )


@law(
    when=_not_too_cold,
    source="Debye, Ann. Phys. 344, 789 (1912), doi:10.1002/andp.19123441404",
)
def debye(capacity, temperature, debye_temperature_):
    """Debye's curve gives the heat capacity of a simple solid, from one number.

    Approximate: to 10% for copper and aluminium from 100 K up. In the cases here the curve is
    4% to 9% below the measured heat. Below a quarter of the Debye temperature real solids hold
    more heat than the curve, by 11% to 28% in the cases here. It is for the heat at constant
    volume; at constant pressure solids hold up to 5% more. The window of 10% was chosen after
    seeing those cases (the largest gap is 9%), so it is not an error of the curve that was known
    beforehand.
    """
    return abs(debye_heat_capacity(temperature, debye_temperature_) / capacity - 1) < exact("0.1")


def gruneisen_parameter(expansion, bulk_modulus, volume, heat):
    """How strongly the frequencies of a solid fall as it expands, from how it expands.

    `expansion` is the linear coefficient, `volume` and `heat` are per mole, at constant volume.
    A chain of symmetric springs has 0, because its waves do not care how far apart atoms are.
    """
    _in("K^-1", expansion=expansion)
    _need("Pa", bulk_modulus=bulk_modulus)
    _need("m^3 mol^-1", volume=volume)
    _need("J mol^-1 K^-1", heat=heat)

    # Three times the linear coefficient is the coefficient of the volume.
    return 3 * expansion * bulk_modulus * volume / heat


def _follow_a_lopsided_bond(mass_, stiffness, cubic, release):
    """Two atoms joined by a bond that pushes back harder than it pulls, followed for a half swing.

    The energy of the bond is half the stiffness times the stretch squared, less a third of
    `cubic` times the stretch cubed. The atoms start still, `release` beyond their rest length,
    and the answer is the stretch averaged over time between the two turning points. A swing
    is the same on the way back, so a half swing is enough.

    A step is 1/150 of the time that a spring of twice the stiffness takes to swing. The bounds
    of the answer do not cover the steps: their error is about the size of the release squared
    over 150 squared, so it is small only next to a shift of at least a ten-thousandth of the
    release, which is why the range stops there (at ten-millionth it was 7%).
    """
    # One atom at rest at the origin, the other a bond and a release away, at
    # rest too.
    bond = quantity("1 m")
    pair = [
        _bodies.body(mass_, (0 * bond,), (quantity("0 m/s"),)),
        _bodies.body(mass_, (bond + release,), (quantity("0 m/s"),)),
    ]

    def pull(one, other):
        """The force of the bond, from its energy.

        It is a spring, less the lopsided part.
        """
        stretch = other.place[0] - one.place[0] - bond
        return [stiffness * stretch - cubic * stretch**2]

    step = sqrt(mass_ / (2 * stiffness)) / 150
    path = _bodies.follow(pair, pull, step)

    # `total` adds up stretch times time, by trapezoids, until the bond stops at
    # its other end.
    before, speed_before, total = release, quantity("0 m/s"), quantity("0 m s")
    for passed, (one, other) in enumerate(path, start=1):
        stretch = other.place[0] - one.place[0] - bond
        speed = other.velocity[0] - one.velocity[0]
        if speed >= 0 * speed:
            # The bond stopped shrinking within this step: find when, with the
            # speed as a straight line, and add the last piece, over which the
            # speed falls to zero.
            turn = -speed_before / (speed - speed_before) * step
            total += (before + before + speed_before * turn / 2) / 2 * turn
            return total / ((passed - 1) * step + turn)
        total += (before + stretch) / 2 * step
        before, speed_before = stretch, speed


def _gentle(mass_, stiffness, cubic, release):
    """The lopsided part of the pull at the release point is between a ten-thousandth and a tenth
    of the spring's."""
    return (
        _above_zero(mass_, stiffness, release, cubic)
        and cubic * release * 10000 >= stiffness
        and cubic * release * 10 <= stiffness
    )


@reduction(
    of=_follow_a_lopsided_bond,
    when=_gentle,
    tried=[
        (quantity("1 g"), quantity("10 N/m"), quantity("1 N/m^2"), quantity("0.2 m")),
        (quantity("1 g"), quantity("10 N/m"), quantity("5 N/m^2"), quantity("0.15 m")),
        (quantity("2 g"), quantity("3 N/m"), quantity("2 N/m^2"), quantity("0.14 m")),
    ],
    within=exact("0.015"),
)
def lopsided_stretch(mass_, stiffness, cubic, release):
    """A bond that is not symmetric lengthens on average, in proportion to its energy.

    The average stretch is `cubic` times the energy over the stiffness squared. A symmetric bond
    swings equally to both sides and does not lengthen. This is where thermal expansion starts:
    the warmer a solid, the more energy each bond holds. Approximate: 1% low at the edge of the
    range, and 8% low when the lopsided pull is a third of the spring's.
    """
    # The atoms start still, so all the energy is in the bond, stretched by the
    # release.
    energy = stiffness * release**2 / 2 - cubic * release**3 / 3
    return cubic * energy / stiffness**2


# Numbers from tables, and what they say.

# Room temperature, taken as 300 K.
_room = quantity("300 K")

# Debye temperatures: Wikipedia, "Debye model", table of Debye temperatures (from Kittel)
# A Debye temperature is a fitted parameter and has no error of its own, so these are exact.
_diamond, _cu_debye, _al_debye = (quantity(f"{t} K") for t in (2230, 343, 428))

# NBS Monograph 21, table 4 gives specific heats without errors. Allow a unit in the last digit.


def _table(text, unit, element):
    """A specific heat in J/(g K) from a table, made molar."""
    return measured(f"{text}(1) {unit}", "corruccini-gniewek-1960") * _matter.molar_mass(element)


# The unit of a specific heat: joules for each gram and each kelvin.
_J = "J g^-1 K^-1"


@theorem
def a_swing_of_a_ring_follows_the_dispersion_curve():
    """Waves of 1, 2, and 4 out of 8 atoms, followed in time, sit on the curve (first zone)."""
    spacing, mass_, stiffness, atoms = quantity("1 m"), quantity("1 g"), quantity("10 N/m"), 8
    return all(
        dispersion(
            standing_wave_frequency(mass_, stiffness, spacing, atoms, n),
            mass_,
            stiffness,
            spacing,
            2 * pi * n / (atoms * spacing),
        )
        for n in (1, 2, 4)
    )


@theorem
def the_curve_is_not_a_straight_line_and_has_a_top():
    """At the zone edge a straight line would give pi over 2 times too much."""
    mass_, stiffness, spacing = quantity("1 g"), quantity("10 N/m"), quantity("1 m")

    # The edge of the first zone, where neighbours swing against each other.
    edge = pi / spacing
    top = chain_frequency(mass_, stiffness, spacing, edge)

    # What a straight line through the long waves would give at the edge.
    line = chain_speed_of_sound(mass_, stiffness, spacing) * edge

    # The line misses the curve by pi / 2, and twice the edge is outside the
    # first zone.
    return (
        not dispersion(line, mass_, stiffness, spacing, edge)
        and abs(line / top - pi / 2) < exact("1e-9")
        and not dispersion.applies(top, mass_, stiffness, spacing, 2 * edge)
    )


@theorem
def long_waves_travel_at_the_speed_of_sound():
    """A wave 126 spacings long runs at the speed of sound of the chain.

    A speed 1% faster is refused, and a wave five times shorter is outside
    the range of the law.
    """
    mass_, stiffness, spacing = quantity("1 g"), quantity("10 N/m"), quantity("1 m")
    speed = chain_speed_of_sound(mass_, stiffness, spacing)

    # A wavenumber of 0.05 per spacing: a wave 2 pi / 0.05, or about 126,
    # spacings long.
    k = exact("0.05") / spacing
    frequency = chain_frequency(mass_, stiffness, spacing, k)
    return (
        sound_speed(frequency, k, speed, spacing)
        and not sound_speed(frequency, k, speed * exact("1.01"), spacing)
        and not sound_speed.applies(frequency, 5 * k, speed, spacing)
    )


@theorem
def two_kinds_of_atoms_leave_a_gap():
    """The edges come from following 8 atoms in time: 1 g and 4 g on springs of 10 N/m."""
    light, heavy, stiffness = quantity("1 g"), quantity("4 g"), quantity("10 N/m")

    # The top of the acoustic branch and the bottom of the optical one.
    below = band_edge(light, heavy, stiffness, 0)
    above = band_edge(light, heavy, stiffness, 1)
    return (
        gap_between_branches(below, above, light, heavy, stiffness)
        and not gap_between_branches(above, below, light, heavy, stiffness)
        and not gap_between_branches.applies(below, below, light, light, stiffness)
        and band_edge(light, heavy, stiffness, 2) > above
        and not band_edge.applies(light, light, stiffness, 1)
        # Outside its range, at 70 times the mass, the formula misses the ring
        # by more than 1e-4.
        and not band_edge.applies(light, 70 * light, stiffness, 2)
        and band_edge.gap(light, 70 * light, stiffness, 2) > exact("1e-4")
    )


@theorem
def the_edges_are_molecules_swinging_on_springs_of_twice_the_strength():
    """Light against heavy at the top of the optical branch, and equal atoms at the zone edge."""
    light, heavy, stiffness = quantity("1 g"), quantity("4 g"), quantity("10 N/m")

    # Each atom has a spring on each side, so it feels twice the stiffness.
    optical = _oscillations.vibration_period(light, heavy, 2 * stiffness)
    equal = _oscillations.vibration_period(light, light, 2 * stiffness)
    edge = chain_frequency(light, stiffness, quantity("1 m"), pi / quantity("1 m"))
    return agrees(2 * pi / optical, band_edge(light, heavy, stiffness, 2)) and agrees(
        2 * pi / equal, edge
    )


def _debye_from_sound(along, across, density, element):
    """The Debye temperature from the two speeds, as polycrystal data in a table."""
    # Atoms in a volume: the density over the mass of one atom.
    atoms = density * _avogadro / _matter.molar_mass(element)
    return debye_temperature(mean_speed_of_sound(along, across), atoms)


@theorem
def sound_speeds_give_the_debye_temperature_of_copper():
    """Polycrystal copper: 8924 kg/m3, 4664(32) m/s along and 2356(6) m/s across.

    Wikipedia, "Speed of sound", table of longitudinal and shear speeds; the table does not say
    what its spreads mean, and they are taken as standard uncertainties. The Debye temperature
    343 K is from heat capacity, so the two share no data. Sound gives 345 K.
    """
    along = measured("4664(32) m/s", "wikipedia-speed-of-sound")
    across = measured("2356(6) m/s", "wikipedia-speed-of-sound")
    found = _debye_from_sound(along, across, quantity("8924 kg m^-3"), Cu)

    # Sound and heat must agree within the errors, and sound must give 343 K
    # within 2%.
    return agrees(found, _cu_debye) and abs(found.value / 343 - 1) < exact("0.02")


@theorem
def sound_speeds_give_aluminium_a_debye_temperature_5_percent_low():
    """Aluminium 1100: 2693 kg/m3, 6313(32) m/s along and 3115(3) m/s across.

    Wikipedia, "Speed of sound". It is a 99% alloy, which may be why sound gives 408 K and
    heat capacity 428 K. The gap is 4.7%, and a bound of 3% would fail.
    """
    along = measured("6313(32) m/s", "wikipedia-speed-of-sound")
    across = measured("3115(3) m/s", "wikipedia-speed-of-sound")
    found = _debye_from_sound(along, across, quantity("2693 kg m^-3"), Al)

    # How far sound is from the 428 K that heat capacity gives, as a share of
    # it.
    gap = abs(found.value / 428 - 1)
    return exact("0.03") < gap < exact("0.06")


@theorem
def debye_holds_for_copper_and_aluminium_from_100_K_up():
    """Measured specific heats in J/(g K), NBS Monograph 21, table 4 (a 1960 compilation).

    Copper: 0.254 at 100 K, 0.356 at 200 K, 0.386 at 300 K. Aluminium: 0.797 at 200 K, 0.902 at
    300 K. They are at constant pressure, which is 3% above constant volume for copper.
    """
    # (specific heat, temperature) for each, from the table.
    copper = [("0.254", "100 K"), ("0.356", "200 K"), ("0.386", "300 K")]
    aluminium = [("0.797", "200 K"), ("0.902", "300 K")]
    capacity = _table
    return all(debye(capacity(c, _J, Cu), quantity(t), _cu_debye) for c, t in copper) and all(
        debye(capacity(c, _J, Al), quantity(t), _al_debye) for c, t in aluminium
    )


@theorem
def debye_is_refused_below_a_quarter_where_solids_hold_more_heat():
    """Aluminium at 100 K (0.481 J/(g K), NBS) and copper at 50 K (0.099)."""
    hundred, fifty = quantity("100 K"), quantity("50 K")
    cold_al, cold_cu = _table("0.481", _J, Al), _table("0.099", _J, Cu)

    # Refused by the range, and rightly: the solids hold over 10% and 20% more
    # heat than the curve. Nor does the curve agree with copper when given twice
    # its Debye temperature.
    return (
        not debye.applies(cold_al, hundred, _al_debye)
        and not debye.applies(cold_cu, fifty, _cu_debye)
        and cold_al / debye_heat_capacity(hundred, _al_debye) > exact("1.1")
        and cold_cu / debye_heat_capacity(fifty, _cu_debye) > exact("1.2")
        and not debye(_table("0.356", _J, Cu), quantity("200 K"), 2 * _cu_debye)
    )


@theorem
def cold_diamond_holds_heat_as_the_cube_of_temperature():
    """Measured specific heat of diamond in J/(g K), NBS Monograph 21, table 4.

    20 K: 0.000 122. 30 K: 0.000 404. 40 K: 0.000 979. 50 K: 0.001 95. At 100 K, 0.0204,
    which is out of range and 30% above the cube law. Their source fitted 2200 K; the table
    value 2230 K is used here.
    """
    data = [("20 K", "0.000122"), ("30 K", "0.000404"), ("40 K", "0.000979"), ("50 K", "0.00195")]
    warm = _table("0.0204", _J, C)

    # Half the heat at 50 K is refused, and at 100 K the law does not apply.
    return (
        all(cold_solid(_table(c, _J, C), quantity(t), _diamond) for t, c in data)
        and not cold_solid(_table("0.00195", _J, C) / 2, quantity("50 K"), _diamond)
        and not cold_solid.applies(warm, quantity("100 K"), _diamond)
        and warm / cold_heat_capacity(quantity("100 K"), _diamond) > exact("1.3")
    )


@theorem
def a_room_is_cold_for_diamond_and_einstein_does_better():
    """Measured 0.518 J/(g K) at 300 K (NBS). Debye gives 4.1 J/(mol K), a third too little.

    Einstein with 1310 K (from `solids`) gives 6.2. Diamond has stiff bonds, and its
    high-frequency swings are better told by one frequency.
    """
    capacity = _table("0.518", _J, C)

    # Einstein's solid, in which every atom swings alone at one frequency.
    einstein = _solids.heat_capacity(_room, quantity("1310 K"))
    return (
        not debye.applies(capacity, _room, _diamond)
        and debye_heat_capacity(_room, _diamond) / capacity < exact("0.7")
        and abs(einstein / capacity - 1) < exact("0.03")
    )


@theorem
def the_debye_curve_reaches_both_limits():
    """The cube law at a fiftieth of the Debye temperature, and 3R at 20 times it."""
    theta = quantity("300 K")
    cold = debye_heat_capacity(theta / 50, theta) / cold_heat_capacity(theta / 50, theta)
    warm = debye_heat_capacity(20 * theta, theta) / (3 * _R)

    # The integral to infinity is 4 pi^4 / 15; cut at 60, it is that to within
    # far less than 1e-6.
    whole = _debye_integral(exact(60)) / (4 * pi**4 / 15)
    return (
        abs(cold - 1) < exact("1e-5")
        and abs(warm - 1) < exact("5e-4")
        and abs(whole - 1) < exact("1e-6")
        and cold_solid.applies(cold_heat_capacity(theta / 50, theta), theta / 50, theta)
        and not cold_solid.applies(_R, theta / 10, theta)
    )


@theorem
def a_symmetric_bond_does_not_expand_and_a_lopsided_one_does():
    """Gruneisen's parameter for copper and aluminium is about 2, from measurements.

    Expansion 17 and 23.1 per million per K (Wikipedia, "Thermal expansion"), bulk modulus
    140 and 76 GPa (Wikipedia, "Elastic properties of the elements"), the heat taken as the
    Debye value at 300 K, and the volume from the density. It is derived from the expansion,
    so it shows only the size of the effect: a symmetric chain gives 0.
    """
    # Copper and aluminium, with the heat that Debye's curve gives at room
    # temperature.
    cu = gruneisen_parameter(
        measured("17(1)e-6 K^-1", "wikipedia-thermal-expansion"),
        measured("140(1) GPa", "wikipedia-element-elasticity"),
        _matter.molar_mass(Cu) / quantity("8924 kg m^-3"),
        debye_heat_capacity(_room, _cu_debye),
    )
    al = gruneisen_parameter(
        measured("23.1(1)e-6 K^-1", "wikipedia-thermal-expansion"),
        measured("76(1) GPa", "wikipedia-element-elasticity"),
        _matter.molar_mass(Al) / quantity("2693 kg m^-3"),
        debye_heat_capacity(_room, _al_debye),
    )

    # A bond with no lopsided part, followed in time, stays as long on average
    # as at rest; one with a lopsided part lengthens by more than 0.1 mm.
    mass_, stiffness = quantity("1 g"), quantity("10 N/m")
    flat = lopsided_stretch.raw(mass_, stiffness, quantity("0 N/m^2"), quantity("0.1 m"))
    bent = lopsided_stretch(mass_, stiffness, quantity("2 N/m^2"), quantity("0.1 m"))
    return (
        exact("1.6") < cu < exact("2.8")
        and exact("1.6") < al < exact("2.8")
        and abs(flat) < bent / 1000
        and bent > quantity("1e-4 m")
        # Too lopsided, not lopsided at all, and too little to step through are
        # outside the range.
        and not lopsided_stretch.applies(mass_, stiffness, quantity("50 N/m^2"), quantity("0.1 m"))
        and not lopsided_stretch.applies(mass_, stiffness, quantity("0 N/m^2"), quantity("0.1 m"))
        and not lopsided_stretch.applies(
            mass_, stiffness, quantity("1e-3 N/m^2"), quantity("1e-3 m")
        )
        and lopsided_stretch.applies(mass_, stiffness, quantity("1e-2 N/m^2"), quantity("1 m"))
    )


@theorem
def a_crystal_of_springs_holds_3r_when_warm_and_the_ranges_are_kept():
    """A crystal of 63.5 g/mol atoms on 14 N/m springs, 255 pm apart (about 340 K), at 1000 K."""
    # Atoms with the molar mass of copper, 255 pm apart.
    mass_, stiffness = quantity("63.5 g/mol") / _avogadro, quantity("14 N/m")
    spacing = quantity("255 pm")
    warm = crystal_heat_capacity(mass_, stiffness, spacing, quantity("1000 K"))
    return (
        abs(warm / (3 * _R) - 1) < exact("0.01")
        # Too cold for the range, where the formula is more than 6.5% from the
        # sum over waves.
        and not crystal_heat_capacity.applies(mass_, stiffness, spacing, quantity("100 K"))
        and crystal_heat_capacity.gap(mass_, stiffness, spacing, quantity("100 K")) > exact("0.065")
        # No wave, a wave past half the atoms, a ring too small, and a ring too
        # slow to follow.
        and not standing_wave_frequency.applies(quantity("1 g"), stiffness, spacing, 8, 0)
        and not standing_wave_frequency.applies(quantity("1 g"), stiffness, spacing, 8, 5)
        and not standing_wave_frequency.applies(quantity("1 g"), stiffness, spacing, 2, 1)
        and not standing_wave_frequency.applies(quantity("1 g"), stiffness, spacing, 32, 1)
        and standing_wave_frequency.applies(quantity("1 g"), stiffness, spacing, 16, 1)
    )


@theorem
def sizes_that_are_not_above_zero_are_outside_every_range():
    """A mass, spring or spacing of zero or below, a wave that is not a whole number of turns,
    an edge that is not 0, 1 or 2, and a temperature below zero are all refused by the ranges,
    which do not raise."""
    one_g, spring, spacing = quantity("1 g"), quantity("10 N/m"), quantity("1 m")
    zero_k = quantity("0 K")
    return (
        not dispersion.applies(zero_k * 0, -one_g, spring, spacing, 1 / spacing)
        and not dispersion.applies(quantity("1 s^-1"), one_g, 0 * spring, spacing, 1 / spacing)
        and not sound_speed.applies(
            quantity("1 s^-1"), 0 / spacing, spacing / quantity("1 s"), spacing
        )
        and not sound_speed.applies(
            quantity("1 s^-1"), 1 / spacing / 100, -spacing / quantity("1 s"), spacing
        )
        and not gap_between_branches.applies(zero_k * 0, zero_k * 0, one_g, 2 * one_g, -spring)
        and not standing_wave_frequency.applies(-one_g, spring, spacing, 8, 1)
        and not standing_wave_frequency.applies(one_g, spring, spacing, 8, exact("1/2"))
        and not band_edge.applies(one_g, 2 * one_g, spring, 3)
        and not band_edge.applies(one_g, 2 * one_g, 0 * spring, 1)
        and band_edge.applies(one_g, 2 * one_g, spring, 1)
        and not crystal_heat_capacity.applies(
            one_g / _avogadro, spring, spacing, -quantity("500 K")
        )
        and not cold_solid.applies(_R, zero_k, _diamond)
        and not cold_solid.applies(_R, quantity("1 K"), -_diamond)
        and not debye.applies(_R, -quantity("300 K"), _cu_debye)
    )


_spring, _cell = quantity("10 N/m"), quantity("4e-10 m")
_light_atom, _heavy_atom = quantity("1e-26 kg"), quantity("3e-26 kg")


def _matrix_determinant(first, second, near, far, cell, wavenumber):
    """The product of the diagonal of the dynamical matrix less its squared coupling."""
    own_first, own_second, coupling = two_atom_dynamical_matrix(
        first, second, near, far, cell, wavenumber
    )
    return own_first * own_second - coupling


@theorem
def moving_the_whole_chain_costs_nothing_by_the_acoustic_sum_rule():
    """At q = 0 the dynamical matrix of a two-atom chain has a determinant of exactly zero.

    So one wave, the whole chain moving together, has no frequency: the acoustic branch starts
    at zero, for springs of 20 and 10 N/m and masses of 1 and 3 e-26 kg. Pin each atom to a
    fixed frame by one more spring of 10 N/m, and moving the chain is no longer free: each
    force constant on itself is then 40 N/m, not the 30 that the sum rule gives, and the
    lowest wave starts at 2.2e13 rad/s. The matrix itself agrees with the closed form of
    `two_atom_determinant` at q = 0, a third of the way and at the edge of the zone."""
    near, far, pin = 2 * _spring, _spring, _spring
    own_first, own_second, coupling = two_atom_dynamical_matrix(
        _light_atom, _heavy_atom, near, far, _cell, 0 / _cell
    )
    pinned = near + far + pin
    trace = pinned / _light_atom + pinned / _heavy_atom
    product = (pinned / _light_atom) * (pinned / _heavy_atom) - coupling
    lowest = sqrt(product) / sqrt((trace + sqrt(trace**2 - 4 * product)) / 2)
    still = two_atom_determinant(_light_atom, _heavy_atom, near, far, _cell, 0 / _cell)
    return (
        still == 0 * still
        and agrees(own_first * own_second - coupling, still)
        and all(
            agrees(
                _matrix_determinant(_light_atom, _heavy_atom, near, far, _cell, q),
                two_atom_determinant(_light_atom, _heavy_atom, near, far, _cell, q),
            )
            for q in (pi / (3 * _cell), pi / _cell)
        )
        and two_atom_frequency(_light_atom, _heavy_atom, near, far, _cell, 0 / _cell, False)
        == 0 / quantity("1 s")
        and acoustic_sum_rule(near + far, -near, -far)
        and not acoustic_sum_rule(pinned, -near, -far)
        and not acoustic_sum_rule.applies(near + far, near, -far)
        and quantity("2.1e13 s^-1") < lowest < quantity("2.3e13 s^-1")
    )


@theorem
def equal_springs_give_back_the_chain_of_two_kinds():
    """With one spring for both bonds, both branches are those of `diatomic_frequency`.

    Checked at a third, two thirds and all of the way to the edge of the zone."""
    return all(
        agrees(
            two_atom_frequency(_light_atom, _heavy_atom, _spring, _spring, _cell, q, optical),
            diatomic_frequency(_light_atom, _heavy_atom, _spring, _cell, q, optical),
        )
        for q in (pi / (3 * _cell), 2 * pi / (3 * _cell), pi / _cell)
        for optical in (False, True)
    )


@theorem
def equal_atoms_and_springs_give_back_the_chain_of_one_kind():
    """With equal atoms and springs the acoustic branch is `chain_frequency` at half the cell.

    The cell then holds two copies of one atom, spaced by half of it. At the edge of the zone
    the two branches meet, and the frequency is refused, so the checks stop at three quarters
    of the way there."""
    return all(
        agrees(
            two_atom_frequency(_light_atom, _light_atom, _spring, _spring, _cell, q, False),
            chain_frequency(_light_atom, _spring, _cell / 2, q),
        )
        for q in (pi / (4 * _cell), pi / (2 * _cell), 3 * pi / (4 * _cell))
    )


@theorem
def the_two_branches_solve_the_dynamical_matrix_and_leave_a_gap():
    """With unequal springs both branches make det(D - omega^2) zero, and the law accepts them.

    At the edge of the zone the acoustic branch tops out below where the optical one begins.
    A wave beyond the first zone is refused, and so is a chain with no far spring."""
    near, far = 2 * _spring, _spring
    edge = pi / _cell
    acoustic, optical = (
        two_atom_frequency(_light_atom, _heavy_atom, near, far, _cell, q, branch)
        for q, branch in ((edge, False), (edge, True))
    )
    args = (_light_atom, _heavy_atom, near, far, _cell)
    return (
        two_atom_branches(acoustic, *args, edge)
        and two_atom_branches(optical, *args, edge)
        and not two_atom_branches(acoustic / 2, *args, edge)
        and acoustic < optical
        and not two_atom_branches.applies(acoustic, *args, 2 * edge)
        and not two_atom_branches.applies(
            acoustic, _light_atom, _heavy_atom, near, 0 * far, _cell, edge
        )
    )


# Breathers: one atom swinging hard on a chain of atoms that each sit in a well.

_BREATHERS = (
    "MacKay and Aubry, Nonlinearity 7 (1994) 1623, doi:10.1088/0951-7715/7/6/006, as stated in "
    "Flach and Willis, Discrete breathers, Phys. Rep. 295 (1998) 181, "
    "doi:10.1016/S0370-1573(97)00068-9, arXiv:patt-sol/9704004, equations (2.3), (3.1) and "
    "section V.A"
)
_rate_squared, _second = quantity("1 s^-2"), quantity("1 s")


def _a_positive(value, unit):
    """Whether a value is a quantity of the kind of `unit`, above zero. It never raises."""
    try:
        return (
            isinstance(value, Quantity) and value.dimension == unit.dimension and value > 0 * unit
        )
    except ChemError:
        return False  # The bounds cannot tell whether it is above zero.


def phonon_band(on_site, coupling):
    """The lowest and highest squared frequency of a plane wave on the chain, v2 and v2 + 4 phi2.

    Each atom of unit mass sits in a well of curvature v2 and is tied to each neighbour by a
    spring phi2, H = sum of u'^2 / 2 + V(u_l) + Phi(u_l - u_(l-1)). A plane wave of wavenumber q
    then has the squared frequency w_q^2 = v2 + 2 phi2 (1 - cos q).
    """
    _need("s^-2", on_site=on_site, coupling=coupling)
    return on_site, on_site + 4 * coupling


def _first_harmonic(frequency, bound, strict=False):
    """The least whole k from 1 with (k w)^2 at or above `bound`, or above it if `strict`.

    It starts from the estimate sqrt(bound) / w and steps only to settle the last one or two.
    """

    def reaches(k):
        square = (k * frequency) ** 2
        return square > bound if strict else square >= bound

    estimate = middle(bound / frequency**2)
    estimate = estimate.value if isinstance(estimate, Quantity) else estimate
    k = max(1, isqrt(max(0, int(estimate))))
    while not reaches(k):
        k += 1
    while k > 1 and reaches(k - 1):
        k -= 1
    return k


def resonant_harmonics(on_site, coupling, frequency):
    """The whole numbers k whose harmonic k w lands in the phonon band; none, for a breather."""
    low, high = phonon_band(on_site, coupling)
    _need("s^-1", frequency=frequency)
    return list(range(_first_harmonic(frequency, low), _first_harmonic(frequency, high, True)))


def _resonates(on_site, coupling, frequency):
    """Whether some harmonic k w lands in the band, found without listing them all."""
    low, high = phonon_band(on_site, coupling)
    return (_first_harmonic(frequency, low) * frequency) ** 2 <= high


def _a_breather(on_site, coupling, frequency, cosine):
    """v2, phi2 and the frequency are above zero, the cosine is from -1 to 1, and no harmonic
    k w lies in the phonon band."""
    try:
        return (
            _a_positive(on_site, _rate_squared)
            and _a_positive(coupling, _rate_squared)
            and _a_positive(frequency, 1 / _second)
            and isinstance(cosine, int | type(exact(1)))
            and not isinstance(cosine, bool)
            and -1 <= cosine <= 1
            and not _resonates(on_site, coupling, frequency)
        )
    except ChemError:
        return False  # The bounds cannot settle where a harmonic falls.


@law(when=_a_breather, source=_BREATHERS)
def breather_harmonics_miss_every_phonon(on_site, coupling, frequency, cosine):
    """No harmonic k w of a breather equals the frequency of any plane wave on the chain.

    v2, phi2 and the frequency are above zero, the cosine is from -1 to 1, and no harmonic k w
    lies in the phonon band. With the atoms uncoupled (phi2 = 0) any one of them can swing alone
    at w; MacKay and Aubry continue that swing to a coupling above zero, as a breather that
    stays in place and dies away exponentially with distance, as long as no harmonic resonates
    with the band, k w != sqrt(v2), and the well is not purely harmonic. The check takes the
    plane wave with cos q = the cosine, works out w_q^2 = v2 + 2 phi2 (1 - cos q), and finds it
    in the band and different from every (k w)^2. Refused: a frequency with a harmonic inside
    the band, such as w = sqrt(v2) itself, whose swing leaks away as plane waves.
    """
    low, high = phonon_band(on_site, coupling)
    wave = on_site + 2 * coupling * (1 - cosine)
    # Only the first harmonic at or above the bottom of the band could meet the wave: those
    # below it are below the band, and any later one is higher still.
    k = _first_harmonic(frequency, low)
    return low <= wave <= high and (k * frequency) ** 2 != wave


@theorem
def a_breather_below_the_band_or_between_its_harmonics_does_not_leak():
    """v2 = 4 s^-2 and phi2 = 1 s^-2 give the band of squared frequencies from 4 to 8 s^-2.

    A breather at 3/2 s^-1 has its first harmonic below the band and its second, 3 s^-1, above
    it, so it does not leak. One at 2 s^-1 sits on the bottom of the band, and one at 1 s^-1
    puts its second harmonic there: both are refused.
    """
    v2, phi2, s = 4 * _rate_squared, _rate_squared, 1 / _second
    return (
        phonon_band(v2, phi2) == (v2, 8 * _rate_squared)
        and resonant_harmonics(v2, phi2, exact("3/2") * s) == []
        and breather_harmonics_miss_every_phonon(v2, phi2, exact("3/2") * s, exact("-1/3"))
        and breather_harmonics_miss_every_phonon(v2, phi2, exact("3/2") * s, 1)
        and resonant_harmonics(v2, phi2, 2 * s) == [1]
        and resonant_harmonics(v2, phi2, s) == [2]
        and not breather_harmonics_miss_every_phonon.applies(v2, phi2, s, 0)
    )
