"""Light counted photon by photon: mirrors, pairs, an atom alone with light, and many atoms that
give out their light together.

A state is a dictionary from the number of photons in each beam, such as (1, 1), to an amplitude, as
in `many_particles`. Photons are bosons, and that alone makes two of them leave a half-silvered
mirror together.
"""

from totum.numbers.units import as_quantity

_angular = use("angular_momentum")
_counting = use("counting")
_evolution = use("time_evolution")
_identical = use("identical_particles")
_ladder = use("ladder_states")
_m = use("matrices")
_many = use("many_particles")
_photon = use("particles").photon
_statistical = use("statistical_mechanics")
_superposition = use("superposition")

# The exact amplitudes 1, 0, and i, and the unit of a plain number.
_one, _none = turn(0), turn(0) * 0
_i = turn(1 / 4)
_one_unit = quantity("1")


def photons(*numbers):
    """The state with exactly so many photons in each beam."""
    if not numbers:
        raise ChemError("light has at least one beam")
    if not all(
        (isinstance(number, int) and not isinstance(number, bool)) and number >= 0
        for number in numbers
    ):
        raise ChemError(f"there are no beams with {numbers} photons")
    return {numbers: _one}


def _beams(state):
    """How many beams a state has."""
    if not state:
        raise ChemError("nothing is in this state, not even the dark")
    if len({len(numbers) for numbers in state}) != 1:
        raise ChemError("the parts of this state are not all about the same beams")
    return _many.how_many_places(state)


def _is_share(x):
    """Whether this is a plain number from 0 to 1."""
    number = as_quantity(x)
    return number is not None and number.dimension == _one_unit.dimension and 0 <= number <= 1


def _made(state, waves):
    """Build the state again, with each photon added in the wave that now stands for its beam."""
    parts = []
    for numbers, x in state.items():
        built = {(0,) * len(numbers): x}
        for beam, number in enumerate(numbers):
            for k in range(number):
                # Adding the k-th photon to a wave brings a factor of root k, which is taken out.
                wave = _many.in_wave(waves[beam], _many.add_boson)
                built = _ladder.scaled(wave(built), 1 / _m.best_root(k + 1))
        parts.append(built)
    return _ladder.added(*parts)


def _unchanged(beams):
    """The waves of beams that nothing touches: each beam stays itself, as in
    a unit matrix."""
    return [[_one if j == k else _none for j in range(beams)] for k in range(beams)]


def mirror(state, passed, first=0, second=1):
    """Two beams meet at a mirror that lets this share of the light pass.

    What is reflected changes beams, a quarter turn behind.
    """
    if not _is_share(passed):
        raise ChemError(f"a mirror lets a share from 0 to 1 pass, not {passed}")
    beams = _beams(state)
    if (
        isinstance(first, bool)
        or isinstance(second, bool)
        or first == second
        or not {first, second} <= set(range(beams))
    ):
        raise ChemError(f"a mirror joins two different beams of {beams}, not {first} and {second}")

    # Amplitudes are roots of the shares. What is reflected is a quarter turn,
    # i, behind.
    through, back = _m.best_root(passed), _m.best_root(1 - passed) * _i

    # Each of the two beams becomes some of itself and some of the other.
    waves = _unchanged(beams)
    waves[first][first] = waves[second][second] = through * _one
    waves[first][second] = waves[second][first] = back
    return _made(state, waves)


def delayed(state, share, beam=0):
    """One beam takes a longer way: each photon in it turns by this share of a whole turn."""
    if isinstance(beam, bool) or beam not in range(_beams(state)):
        raise ChemError(f"there is no beam {beam} among {_beams(state)}")
    return {numbers: x * turn(share * numbers[beam]) for numbers, x in state.items()}


def chances(state):
    """How likely each set of numbers is, if every beam is counted."""
    return _superposition.chances(state)


def companions(number_chances):
    """How often two photons come together, next to chance alone: g2 = <n (n - 1)> / <n>^2."""
    given = number_chances.values()

    # `warm` and `steady` leave out numbers that all together have a chance below 1e-30.
    if not abs(sum(given) - 1) < exact("1e-25") or any(chance < 0 for chance in given):
        raise ChemError("these are not chances: none is below zero, and they add up to 1")
    mean = sum(n * chance for n, chance in number_chances.items())
    if agrees(mean, 0):
        raise ChemError("there is no light here, so nothing comes together")
    return sum(n * (n - 1) * chance for n, chance in number_chances.items()) / mean**2


def _chances_of_some_light(number_chances):
    """The chances are not below zero, they add up to 1, and some light is there."""
    given = number_chances.values()
    mean = sum(n * chance for n, chance in number_chances.items())
    return (
        abs(sum(given) - 1) < exact("1e-25")
        and all(chance >= 0 for chance in given)
        and not agrees(mean, 0)
    )


@law(
    when=_chances_of_some_light,
    source=(
        "D. A. Steck, Quantum and Atom Optics (rev. 0.16.11), "
        "https://steck.us/teaching, section 2.6, eqs (2.70)-(2.72): classically g2(0) = "
        "<I^2>/<I>^2 >= 1"
    ),
)
def could_be_a_wave(number_chances):
    """Light whose strength only varies, like any classical wave, never has g2 below 1.

    The square of a strength is on average at least the square of its average.
    """
    together = companions(number_chances)
    return agrees(together, 1) or together > 1


def warm(mean):
    """The chances of each number of photons in one beam of warm light. They fall off evenly.

    The numbers go on forever, and are cut off where all the rest together has a chance below 1e-30.
    """
    if not 0 <= mean <= 20:
        raise ChemError(f"the mean is at most 20 here, as more needs too many numbers, not {mean}")
    found, rest = {}, exact(1)  # The chance of at least so many photons.

    # Each further photon is less likely than the one before by mean / (1 +
    # mean).
    while not rest < exact("1e-30"):
        found[len(found)] = rest / (1 + mean)
        rest = rest * mean / (1 + mean)
    return found


def alike(overlap, passed=1 / 2):
    """The chance that two photons, one from each side, leave a mirror on different sides.

    `overlap` is the amplitude for the second photon to be like the first in color, time, and
    direction of shaking. The rest of it is another kind, which no detector tells apart here.
    """
    if not (overlap * _one).probability <= 1:
        raise ChemError("the share of one photon that is like another is from 0 to 1")
    other = _m.best_root(1 - (overlap * _one).probability)

    # Beams 0 and 1 are for the first kind, and 2 and 3 for the other.
    start = {(1, 1, 0, 0): overlap * _one, (1, 0, 0, 1): other * _one}
    end = mirror(mirror(start, passed, 0, 1), passed, 2, 3)
    return sum(chance for (a, b, c, d), chance in chances(end).items() if a + c == 1 and b + d == 1)


# An atom with two levels, alone with one kind of light between two mirrors. A state is named by
# whether the atom is excited, 1 or 0, and by the number of photons.


def atom_in_a_box(link, offset, most):
    """The energy of the two (Jaynes and Cummings), as a matrix, for up to `most` quanta in all.

    It is seen while turning along with the light. The atom takes a photon in, or gives one out.
    """
    if isinstance(most, bool) or most < 1 or most % 1:
        raise ChemError(f"the box holds at least one quantum, and not {most}")

    # The dark box with the atom low, then for each number of quanta n, the atom
    # low with n photons and the atom excited with n - 1.
    names = [(0, 0)] + [(e, n - e) for n in range(1, most + 1) for e in (0, 1)]

    def entry(a, b):
        """How the state b feeds into the state a.

        Excitation costs the offset, the gap between the atom and the light.
        Trading a photon for an excitation keeps the number of quanta, with
        amplitude g root(n).
        """
        if a == b:
            return offset * a[0]
        if sum(a) == sum(b):
            return link * _m.best_root(sum(a))
        return 0

    return names, _m.Matrix([entry(a, b) for b in names] for a in names)


@theorem
def two_photons_leave_together():
    """One from each side of a half-silvered mirror: never one on each side (Hong, Ou, Mandel).

    Both passing and both reflected lead to the same, and their amplitudes cancel.
    """
    after = chances(mirror(photons(1, 1), 1 / 2))
    return after == {(2, 0): 1 / 2, (0, 2): 1 / 2}


@theorem
def only_photons_that_are_alike_do():
    """Two that could be told apart part ways half of the time, as coins would."""
    return (
        alike(1) == 0
        and alike(0) == 1 / 2
        and alike(_m.root(1 / 2)) == 1 / 4
        and alike(0, 1 / 3) == 5 / 9
    )


@theorem
def it_is_because_photons_are_bosons():
    """`identical_particles` finds the same, and says that fermions would always part ways."""
    through, back = _m.root(1 / 2), _m.root(1 / 2) * _i
    apart = [
        2 * _identical.both_found(through, back, back, through, fermions)
        for fermions in (False, True)
    ]
    return not _identical.is_fermion(_photon) and apart == [0, 1]


@theorem
def one_photon_is_never_seen_twice():
    """Behind a mirror only one of two detectors clicks. So light does come in lumps."""
    after = chances(mirror(photons(1, 0), 1 / 2))
    return after == {(1, 0): 1 / 2, (0, 1): 1 / 2}


@theorem
def a_photon_takes_both_ways():
    """Between two mirrors one way is delayed. Where it goes then depends on the delay."""

    def sent(share, count_=1):
        """Where photons go after two mirrors, with one way between them
        delayed by this share."""
        inside = delayed(mirror(photons(count_, 0), 1 / 2), share)
        return chances(mirror(inside, 1 / 2))

    return sent(0) == {(0, 1): 1} and sent(1 / 2) == {(1, 0): 1}


@theorem
def a_pair_turns_twice_as_fast():
    """Two that left together go through the same: a quarter turn does what half a turn did."""

    def sent(share):
        """The chance that the pair leaves one on each side, with one way
        delayed by this share."""
        inside = delayed(mirror(photons(1, 1), 1 / 2), share)
        return chances(mirror(inside, 1 / 2)).get((1, 1), 0)

    return [sent(x) for x in (0, 1 / 8, 1 / 4, 1 / 2)] == [1, 1 / 2, 0, 1]


@theorem
def mirrors_lose_no_photons():
    """Three in one beam and two in the other: every way to leave has five of them."""
    after = mirror(photons(3, 2), 1 / 5)
    return sum(chances(after).values()) == 1 and all(sum(numbers) == 5 for numbers in after)


@theorem
def light_comes_in_three_kinds():
    """Photons come in crowds from a lamp, at random from a laser, and one by one from an atom."""
    # A laser gives a steady state, a lamp gives warm light, and an atom gives
    # one photon at a time. g2 is 1 for the laser, 2 for the lamp, and 0 for the
    # atom.
    steady = {n: x.probability for n, x in _ladder.steady(exact(2)).items()}
    lamp, laser = companions(warm(exact(2))), companions(steady)
    return (
        abs(lamp - 2) < exact("1e-9")
        and abs(laser - 1) < exact("1e-9")
        and companions({1: 1}) == 0
        and companions({2: 1}) == 1 / 2
        and could_be_a_wave({0: 1 / 2, 4: 1 / 2})
        and not could_be_a_wave({1: 1})
    )


@theorem
def warm_light_is_planck_light():
    """Its mean number of photons is the one that `identical_particles` gives for bosons."""
    # A photon of visible light, in light about as warm as the surface of the
    # Sun.
    energy, heat = quantity("2 eV"), quantity("6000 K")
    mean = _identical.mean_occupation(energy, 0 * energy, heat, fermions=False)
    found = warm(mean)
    return agrees(found[1] / found[0], _statistical.boltzmann_ratio(energy, heat))


@theorem
def a_laser_beam_splits_into_two_that_share_nothing():
    """Each way gets a steady state of its own: the amplitude of both is a plain product."""
    size = exact(1)
    beam = {n: x for n, x in _ladder.steady(size).items() if n <= 5}
    after = mirror({(n, 0): x for n, x in beam.items()}, 1 / 2)
    one, other = (
        _ladder.steady(size * _m.root(1 / 2)),
        _ladder.steady(size * _m.root(1 / 2) * _i),
    )

    # Up to 5 photons were sent, so the product is compared only for these.
    gaps = [after[(a, b)] - one[a] * other[b] for a, b in after]
    return all(abs(x.re) < exact("1e-12") and abs(x.im) < exact("1e-12") for x in gaps)


@theorem
def an_excited_atom_gives_its_photon_to_the_box_and_takes_it_back():
    """In an empty box the energy goes back and forth, where in the open it would be lost."""
    link = exact(2)

    # The atom and light are tuned alike. It starts excited, with no photon.
    names, energy = atom_in_a_box(link, exact(0), 1)
    start = _m.column(*(int(name == (1, 0)) for name in names))
    for time in (exact("1/3"), exact(1)):
        found = _evolution.chances(_evolution.evolved(start, energy, time))
        if not agrees(found[names.index((0, 1))], sin(link * time) ** 2):
            return False
    return True


@theorem
def more_light_turns_the_atom_faster_by_the_root():
    """With n quanta the two levels lie 2 g root(n) apart, and this shows that light is counted."""
    names, energy = atom_in_a_box(exact(1), exact(0), 3)

    # Three photons and the atom low, plus two photons and the atom excited, in
    # equal parts.
    state = {(0, 3): _m.root(1 / 2), (1, 2): _m.root(1 / 2)}
    column = _m.column(*(state.get(name, _none) for name in names))
    return _m.is_eigenstate(energy, column, _m.root(3))


@theorem
def only_chances_of_some_light_have_a_g2():
    """Chances that add to 2, a chance below zero, and darkness are refused, not found false."""
    return (
        could_be_a_wave.applies({0: exact("1/2"), 4: exact("1/2")})
        and not could_be_a_wave.applies({1: exact(2)})
        and not could_be_a_wave.applies({1: exact(2), 2: exact(-1)})
        and not could_be_a_wave.applies({0: exact(1)})
    )


# Many atoms of two levels, closer together than a wavelength, give out light together (Dicke).
# A state of n of them is named like an angular momentum: the cooperation number r, from 0 or 1/2
# up to n / 2, and m, half the excited atoms less half those in the ground state.

_DICKE = (
    "Dicke, Coherence in Spontaneous Radiation Processes, Phys. Rev. 93, 99 (1954), eq. 24,"
    " doi:10.1103/PhysRev.93.99"
)


def _dicke_state(r, m):
    """Refuse an r that is not 0, 1/2, 1, ..., or an m that is not one of its steps."""
    _counting.no_truth_values(r=r, m=m)
    if m not in _angular.directions(r):
        raise ChemError(f"m runs from -r to r in whole steps; with r = {r} it cannot be {m}")


def dicke_rate(r, m):
    """How many times faster than one excited atom the gas gives out light: (r + m)(r - m + 1).

    It is the square of the step down from m to m - 1 in the matrices of `angular_momentum`.
    """
    _dicke_state(r, m)
    return (r + m) * (r - m + 1)


def brightest(atoms):
    """The largest rate n atoms can reach, in units of one atom's: r = n / 2 and m at 0 or 1/2."""
    _counting.no_truth_values(atoms=atoms)
    if not (isinstance(atoms, int) and atoms >= 1):
        raise ChemError(f"there must be a whole number of atoms, at least one: not {atoms}")
    top = exact(atoms) / 2
    return max(dicke_rate(top, m) for m in _angular.directions(top))


def _a_dicke_state(rate, r, m):
    """r is 0, 1/2, 1, ... and m runs from -r to r in whole steps."""
    if isinstance(r, bool) or isinstance(m, bool) or r < 0 or (2 * r) % 1:
        return False
    return m in _angular.directions(r)


@law(when=_a_dicke_state, source=_DICKE)
def dicke_ladder(rate, r, m):
    """A gas smaller than a wavelength radiates at (r + m)(r - m + 1) times one atom's rate.

    Each state of the gas leads by light to only one below it, from m to m - 1 with r kept. All n
    atoms excited (r = m = n / 2) radiate n times as fast as one; at m = 0 an even number reach
    (n / 2)(n / 2 + 1), which grows as n^2. r = m = 0 does not radiate at all. The gas must be
    smaller than a wavelength, which the law does not check, and the atoms must not push each
    other's levels apart.
    """
    return agrees(rate, dicke_rate(r, m))


@theorem
def the_dicke_ladder_is_the_ladder_of_angular_momentum():
    """For n = 6 atoms (r = 3), each rate is the square of the lowering step from m to m - 1."""
    r = exact(3)
    steps = _angular.directions(r)
    up = _angular.raising(r)
    return (
        all(agrees(dicke_rate(r, m), up.rows[k][k + 1] ** 2) for k, m in enumerate(steps[:-1]))
        and dicke_rate(r, -r) == 0
    )


@theorem
def all_excited_atoms_radiate_n_times_one_and_half_excited_reach_n_squared_over_four():
    """Dicke, eqs. 26 and 27: n I0 with all excited, and (n / 2)(n / 2 + 1) I0 at m = 0."""
    checks = []
    for atoms in (1, 2, 10, 100):
        top = exact(atoms) / 2
        checks.append(dicke_ladder(atoms, top, top))
        if atoms % 2 == 0:
            checks.append(dicke_ladder(top * (top + 1), top, exact(0)))
            checks.append(brightest(atoms) == top * (top + 1))
    return (
        all(checks)
        and brightest(100) == 50 * 51
        and brightest(3) == 4
        and dicke_rate(exact(0), exact(0)) == 0
        and dicke_ladder(1, exact("1/2"), exact("1/2"))
        and not dicke_ladder(2, exact("1/2"), exact("1/2"))
        and dicke_ladder.applies(1, exact("1/2"), exact("-1/2"))
        and not dicke_ladder.applies(1, exact("1/2"), exact(0))
        and not dicke_ladder.applies(1, exact(1), exact(2))
        and not dicke_ladder.applies(1, exact("-1/2"), exact("-1/2"))
    )


# A cavity and its emitters: the Purcell factor of weak coupling, and the split that N emitters
# share in strong coupling.

_PURCELL = (
    "Sauvan, Hugonin, Maksymov and Lalanne, Theory of the spontaneous emission in photonic and"
    " plasmonic nanoresonators, Phys. Rev. Lett. 110, 237401 (2013), arXiv:1304.8110,"
    " introduction; Purcell, Phys. Rev. 69, 681 (1946)"
)
_TAVIS = (
    "Torma and Barnes, Strong coupling between surface plasmon polaritons and emitters: a review,"
    " Rep. Prog. Phys. 78, 013901 (2015), arXiv:1405.1661, eqs. 40 and 80-82"
)


def purcell_factor(wavelength, index, quality, volume):
    """F = (3 / (4 pi^2)) (lambda / n)^3 (Q / V): how much faster a cavity can make an emitter
    give out its light, at best, when it is tuned, placed and turned to match the mode."""
    for name, value in (("wavelength", wavelength), ("quality", quality), ("volume", volume)):
        if not value > 0 * value:
            raise ChemError(f"the {name} must be above zero: it is {value}")
    if not index > 0:
        raise ChemError(f"the index must be above zero: it is {index}")
    return 3 / (4 * pi**2) * (wavelength / index) ** 3 * quality / volume


def _a_cavity_with_a_mode(rate, free_rate, wavelength, index, quality, volume):
    """The rates, the wavelength, the index, the quality and the mode volume are above zero."""
    return all(x > 0 * x for x in (rate, free_rate, wavelength, quality, volume)) and index > 0


@law(when=_a_cavity_with_a_mode, source=_PURCELL)
def purcell_enhancement(rate, free_rate, wavelength, index, quality, volume):
    """An emitter in a cavity gives its light to the mode at most F_P times faster than it gives
    it out in the open material: Gamma <= F_P Gamma_0, F_P = (3 / (4 pi^2)) (lambda / n)^3 (Q / V).

    This is weak coupling: the emitter loses its light to the mode before the mode can give it
    back. F_P is the best case, reached only with the emitter on resonance, at the field's peak and
    turned along it; any mismatch in frequency, place or direction gives less, so the law claims
    the ceiling and not the rate. A mode with no volume is refused: there is no mode to couple to.
    """
    ceiling = purcell_factor(wavelength, index, quality, volume) * free_rate
    return agrees(rate, ceiling) or rate < ceiling


def emitters_in_a_box(link, number):
    """The energy, as a matrix, of a cavity mode and `number` emitters tuned alike, with one
    quantum shared among them (Tavis and Cummings): the photon in the mode, or one emitter
    excited. Each emitter trades the quantum with the mode at the same link g."""
    if not isinstance(number, int) or isinstance(number, bool) or number < 1:
        raise ChemError(f"the box holds a whole number of emitters from 1 up, and not {number}")
    names = ["photon"] + [f"emitter {k}" for k in range(1, number + 1)]

    def entry(a, b):
        """The mode and an emitter are linked by g; nothing else is."""
        return link if (a == 0) != (b == 0) else 0

    size = number + 1
    return names, _m.Matrix([entry(a, b) for b in range(size)] for a in range(size))


def _emitters_that_split(splitting, link, number):
    """A whole number of emitters from 1 up, and a link above zero."""
    return isinstance(number, int) and not isinstance(number, bool) and number >= 1 and link > 0


@law(when=_emitters_that_split, source=_TAVIS)
def collective_splitting(splitting, link, number):
    """N emitters tuned to a cavity mode, each linked to it by g, split it in two, 2 g sqrt(N)
    apart: (splitting)^2 = 4 g^2 N.

    Only the even mixture of the emitters, the bright state, couples to the mode, and it does so
    with g sqrt(N); the other N - 1 mixtures stay dark. It holds while few of the emitters are
    excited. With no emitters there is nothing to split the mode, and the law refuses it. The
    split is seen only when it is larger than the lines are wide, about (kappa + gamma) / 2;
    `strongly_coupled` asks that.
    """
    return agrees(splitting**2, 4 * link**2 * number)


def strongly_coupled(splitting, cavity_width, emitter_width):
    """Whether the split is larger than the mean width of the two lines, (kappa + gamma) / 2: the
    rule of thumb for when the two new lines can be told apart (Torma and Barnes, eq. 40)."""
    return splitting > (cavity_width + emitter_width) / 2


@theorem
def a_wavelength_cubed_cavity_of_quality_ten_thousand_speeds_light_up_760_fold():
    """A cavity of Q = 10^4 whose mode fills (lambda / n)^3 has F_P = 3 10^4 / (4 pi^2), about
    760. A matched emitter reaches that rate and a mismatched one stays below it, but none goes
    past it; a mode of no volume is refused."""
    wavelength, index, quality = quantity("1 um"), exact(1), exact(10000)
    volume = (wavelength / index) ** 3
    factor = purcell_factor(wavelength, index, quality, volume)
    free = quantity("1e8 s^-1")
    return (
        exact(759) < factor < exact(760)
        and purcell_enhancement(factor * free, free, wavelength, index, quality, volume)
        and purcell_enhancement(free, free, wavelength, index, quality, volume)
        and not purcell_enhancement(2 * factor * free, free, wavelength, index, quality, volume)
        and purcell_enhancement.applies(factor * free, free, wavelength, index, quality, volume)
        and not purcell_enhancement.applies(free, free, wavelength, index, quality, 0 * volume)
    )


@theorem
def many_emitters_share_one_photon_and_split_by_the_root_of_their_number():
    """With N = 1 to 5 emitters, the even mixture of mode and emitters is a state of energy
    g sqrt(N), and its opposite of -g sqrt(N): the split is 2 g sqrt(N). A difference of two
    emitters is dark, of energy 0. One emitter is Jaynes and Cummings' split of 2 g."""
    link = exact(1)
    found = True
    for number in range(1, 6):
        _names, energy = emitters_in_a_box(link, number)
        half = _m.root(1 / 2)
        share = half * _m.root(1 / number)
        for sign in (1, -1):
            bright = _m.column(half, *(sign * share for _ in range(number)))
            found = found and _m.is_eigenstate(energy, bright, sign * link * _m.root(number))
        if number >= 2:
            dark = _m.column(0, 1, -1, *(0 for _ in range(number - 2)))
            found = found and _m.is_eigenstate(energy, dark, 0)
    split = 2 * link * _m.root(4)
    return (
        found
        and collective_splitting(split, link, 4)
        and not collective_splitting(2 * link, link, 4)
        and strongly_coupled(split, exact(1), exact(1))
        and collective_splitting.applies(split, link, 4)
        # No emitters: the mode is alone, and nothing splits it.
        and not collective_splitting.applies(split, link, 0)
    )
