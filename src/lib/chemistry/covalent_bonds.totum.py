"""Why two hydrogen atoms stick together, proved from the equation of Schrodinger.

Between two nuclei an electron is pulled by both, and it has more room, so it moves more slowly.
That binds even two protons with a single electron. Two electrons do the same at once if their
spins are opposite, and that is a covalent bond.

Here both electrons may share any of 22 functions in any mixture of pairs, so they can also
dodge each other, which `molecular_orbitals` leaves out. By the rule of Ritz the result is above
the true energy. The energy of two separate atoms is known exactly, so finding less than that
proves that the molecule holds together.

Approximate in two ways: the nuclei stand still (Born and Oppenheimer), and electrons are slow.
Both change the energy of hydrogen by less than a part in a thousand. Lengths are in Bohr radii
and energies in hartrees.
"""

_constants = use("constants")
_counting = use("counting")
_gaussians = use("gaussian_orbitals")
_identical = use("identical_particles")
_molecules = use("molecules")
_orbitals = use("molecular_orbitals")
_oscillations = use("oscillations")
_particles = use("particles")
_schrodinger = use("schrodinger")
_variation = use("variation")

# Tables of integrals hold whole numbers of steps of 2^-128, so that no rounding
# goes unbounded.
_BITS, _ONE = _variation.BITS, _variation.ONE

# The unit of energy here: twice the energy that holds the electron of a
# hydrogen atom.
hartree = _orbitals.hartree

# How fast the functions fall off. Any choice gives an upper bound, and this one gives a low one.
_NARROW = [exact(x) for x in ("34", "5.1")]
_MIDDLE = [exact(x) for x in ("1.2", "0.4")]
_WIDE = [exact("0.13")]

# The energy of a hydrogen atom, which `schrodinger` proves.
atom = exact("-1/2")

# Tables of integrals already worked out, by the distance between the protons.
_tables = {}


def integrals(distance):
    """Every integral for two protons at this distance."""
    if distance not in _tables:
        # Both protons lie on the z axis.
        places = [(0, 0, 0), (0, 0, distance)]
        shells = []

        # On each proton: three round s functions, and two shells of an s and
        # three p each, which let the cloud lean towards the other proton. That
        # is 11 each, and 22 in all.
        for place in places:
            shells += [_gaussians.Shell(place, [k], [1]) for k in _NARROW + _WIDE]
            shells += [_gaussians.Shell(place, [k], [1], [1]) for k in _MIDDLE]
        _tables[distance] = _gaussians.Integrals(shells, [(1, place) for place in places])
    return _tables[distance]


def _worth(h, s, off, state, distance):
    """The energy of a state with bounds, and the protons pushing each other apart."""
    # The energy is <state|h|state> over <state|state>, each with a bound on its
    # rounding. The protons repel each other by 1/distance, which the electrons
    # do not change.
    both = _variation.products(*[[(x, 0) for x in state]] * 2)
    above, below = (
        _variation.between([[x for row in table for x in row]], [(_ONE, 0)], both, off)
        for table in (h, s)
    )
    return above / below + 1 / distance


def one_electron(distance, odd=False):
    """The energy of two protons with one electron between them (H2+).

    If `odd`, the electron changes sign halfway, so that it is never in the middle.
    """
    # Every state of one electron, lowest first. The lowest is even across the
    # middle; the next is odd, and changes sign there.
    table = integrals(distance)
    found = _variation.states(table.energies, table.overlaps)
    return _worth(table.energies, table.overlaps, table.off, found[int(odd)][1], distance)


def _pairs(kinds, equal_spins):
    """Every way to place two electrons that can join in the lowest state.

    Each is a sum of terms (a, b, sign), for the first electron in function a and the second in
    b. The electrons can be swapped, and so can the protons. Around the axis, all directions
    are alike, so a function along x always comes with the same along y.
    """
    count, found, seen = len(kinds), [], set()

    def across(i):
        """The same function on the other proton, and -1 if a mirror flips it.

        The functions of the second proton follow those of the first in the
        same order. A function with a factor of z points the other way in the
        mirror between them.
        """
        return (i + count // 2) % count, -1 if kinds[i][2] else 1

    # Functions that are round about the axis (s, and p along it) mix only with
    # each other, and so do those along x. Those along y follow the x ones, one
    # place later.
    for group in ("along", "x"):
        if group == "along":
            members = [i for i, (x, y, _) in enumerate(kinds) if not x and not y]
        else:
            members = [i for i, (x, _, _) in enumerate(kinds) if x]
        for a in members:
            for b in members:
                # Each placement comes with its mirror image. Two electrons of
                # equal spin cannot share one function, and a placement already
                # seen as a mirror is skipped.
                (c, sign), (d, other) = across(a), across(b)
                if b > a or (equal_spins and a == b) or (a, b) in seen:
                    continue
                seen |= {(a, b), (max(c, d), min(c, d))}

                # With equal spins, the mirror image enters with the opposite
                # sign.
                turned = -sign * other if equal_spins else sign * other
                terms = [(a, b, 1), (c, d, turned)]
                if group == "x":
                    terms += [(i + 1, j + 1, w) for i, j, w in terms]
                found.append(terms)
    return found


def two_electrons(distance, equal_spins=False):
    """The energy of two protons with two electrons (H2).

    Electrons are fermions: swapping them changes the sign. Opposite spins do that by
    themselves, so the rest of the state must not, and for equal spins it is the reverse.
    """
    # Each distance takes long, so each answer is kept.
    key = distance, equal_spins
    if key not in _found:
        _found[key] = _two_electrons(distance, equal_spins)
    return _found[key]


# The energies of H2 already found, by distance and spins.
_found = {}


def _two_electrons(distance, equal_spins):
    """The energy of H2 at this distance, worked out afresh.

    It is an upper bound, with its error.
    """
    # Every way to place the two electrons, built from all 22 functions.
    table = integrals(distance)
    pairs = _pairs([kind for shell in table.shells for kind in shell.kinds], equal_spins)

    # Swapping the electrons keeps the sign for opposite spins, and turns it for
    # equal ones.
    swapped = -1 if equal_spins else 1
    h, s, push, pair = table.energies, table.overlaps, table.pushes, table.pair

    def between(one, two):
        """The energy and the overlap between two placements, in steps.

        The second is taken both as it is and with its electrons swapped.
        """
        # Each electron has its own energy while the other only overlaps, and
        # then they push each other. A product of two tables has twice the
        # steps, so the push is raised to match.
        energy = overlap = 0
        for a, b, w in one:
            for c, d, u in two:
                for e, f, v in ((c, d, w * u), (d, c, w * u * swapped)):
                    overlap += v * s[a][e] * s[b][f]
                    energy += v * (h[a][e] * s[b][f] + s[a][e] * h[b][f])
                    energy += v * push[pair[a][e]][pair[b][f]] << _BITS
        return energy >> _BITS, overlap >> _BITS

    # The tables are symmetric, so only half of the cells are worked out.
    size = range(len(pairs))
    cells = [[between(pairs[i], pairs[j]) for j in range(i + 1)] for i in size]
    energies, overlaps = (
        [[cells[max(i, j)][min(i, j)][k] for j in size] for i in size] for k in range(2)
    )

    # Each cell adds up to 32 terms, of two products and one push. A product is off by the
    # size of each factor (and one more) times what the other is off.
    largest = max(max(map(abs, row)) for t in (h, s) for row in t) // _ONE + 1
    off = 32 * 5 * table.off * (largest + 1) + 1

    # Look for the state nearest a rough guess of its energy, without the push
    # of the protons. The guess only steers the search; the energy found is
    # bounded whatever it is.
    near = _variation.whole((exact("-1.01") if equal_spins else exact("-1.18")) - 1 / distance)
    state = _variation.lowest_state(energies, overlaps, near)
    return _worth(energies, overlaps, off, state, distance)


def _a_count_of_atoms(energy, atoms):
    """The number of atoms is a whole number, not below zero."""
    return isinstance(atoms, int) and atoms >= 0


@law(
    when=_a_count_of_atoms,
    source=(
        "Wikipedia, Variational method (quantum mechanics), "
        "https://en.wikipedia.org/wiki/Variational_method_(quantum_mechanics), read on "
        "2026-12-20"
    ),
    source=(
        "Wikipedia, Variational method (quantum mechanics), "
        "https://en.wikipedia.org/wiki/Variational_method_(quantum_mechanics), read on "
        "2026-12-20"
    ),
)
def surely_bound(energy, atoms):
    """A state with less energy than the separate atoms cannot come apart by itself.

    `energy` is an upper bound, and each atom's share of -1/2 is exact, so this is a proof.
    Protons and electrons without an atom of their own add nothing.
    """
    _counting.no_truth_values(atoms=atoms)
    return energy < atoms * atom


# The best energies known: Scott, Aubert-Frecon, and Grotendorst (2006), doi
# 10.1016/j.chemphys.2005.10.031, for one electron at 2 Bohr radii, and Sims and Hagstrom, J. Chem.
# Phys. 124, 094101 (2006) for two at 1.4. Measured: Huber and Herzberg (1979) in NIST CCCBDB.
_ONE_ELECTRON, _TWO_ELECTRONS = exact("-0.6026342144949"), exact("-1.1744757142")

# Measured: the length of the bond of H2, and how fast it swings, in waves per
# centimetre.
_LENGTH, _WAVES = quantity("0.7414e-10 m"), exact("4401.21")

# The energy of H2 at three distances around its lowest point, 0.1 Bohr radii
# apart.
_at = [exact(x) for x in ("1.3", "1.4", "1.5")]
_curve = [(d, two_electrons(d)) for d in _at]

# The bond rests where a parabola through the three points is lowest.
bond_length = _orbitals.lowest_point(_curve) * _orbitals.bohr

# How fast the energy rises to both sides, which makes the bond a spring.
stiffness = (_curve[0][1] - 2 * _curve[1][1] + _curve[2][1]) * 100
_spring = stiffness * hartree / _orbitals.bohr**2

# How far the molecule lies below two separate atoms, near the bottom of the
# curve.
bond_depth = (2 * atom - _curve[1][1]) * hartree


def vibration():
    """The angular frequency of two protons on that spring."""
    # Two equal masses on one spring swing as one mass of half the size, the
    # reduced mass.
    return 2 * pi / _oscillations.spring_period(_particles.proton.mass / 2, _spring)


@theorem
def one_electron_binds_two_protons():
    """It finds -0.6020 hartrees, where the best is -0.6026 and an atom apart has -0.5."""
    # The protons 2 Bohr radii apart. Being an upper bound, it lies above the
    # best, and close.
    energy = one_electron(exact(2))
    return surely_bound(energy, 1) and 0 < energy - _ONE_ELECTRON < exact("0.001")


@theorem
def it_must_be_found_in_the_middle():
    """If the electron avoids the middle, it drives the protons apart at every distance tried."""
    return not any(surely_bound(one_electron(exact(d), odd=True), 1) for d in (1, 2, 3, 4))


@theorem
def two_hydrogen_atoms_form_a_bond():
    """The proof. It finds over 98% of the binding, and never more than there is."""
    # The energy at 1.4 Bohr radii, and the share of the best binding energy
    # that it finds.
    energy = _curve[1][1]
    share = (2 * atom - energy) / (2 * atom - _TWO_ELECTRONS)
    return surely_bound(energy, 2) and exact("0.98") < share < 1


@theorem
def equal_spins_do_not_bond():
    """Electrons with equal spins cannot both be in the middle (Pauli), so the atoms repel."""
    # Two electrons with spin up in one place break the exclusion rule (the
    # occupation of "the middle, spin up" is 2); and at 1, 2, and 3 Bohr radii,
    # the best state of equal spins lies above two atoms.
    return not _identical.exclusion([2]) and not any(
        surely_bound(two_electrons(exact(d), equal_spins=True), 2) for d in (1, 2, 3)
    )


@theorem
def the_bond_has_the_measured_length():
    """0.741 angstroms, to 1%."""
    return abs(bond_length / _LENGTH - 1) < exact("0.01")


@theorem
def the_bond_swings_as_fast_as_measured():
    """4401 waves per centimetre, to 2%. No measured property of a molecule went in."""
    # Spectroscopists count a frequency as waves per length: the frequency over
    # the speed of light. The measured value is per centimetre, so it is turned
    # into per metre.
    waves = vibration() / (2 * pi * _constants.speed_of_light)
    return abs(waves / (_WAVES * quantity("100 m^-1")) - 1) < exact("0.02")


@theorem
def breaking_it_takes_what_chemists_measure():
    """Even the lowest state swings a little, so half a quantum is already there.

    The rest is 4.4 eV for each molecule, within 4% of the 436 kJ per mole in `molecules`.
    """
    # Half a quantum of the swing, h-bar times the angular frequency over 2, is
    # never given back. A mole is 6.022e23 molecules, so Avogadro's number turns
    # one molecule into a mole.
    energy = bond_depth - _constants.reduced_planck * vibration() / 2
    return abs(energy * _constants.avogadro / _molecules.bond_energy(H, H) - 1) < exact("0.04")


@theorem
def far_apart_they_are_two_atoms():
    """Free mixing puts one electron on each atom.

    With both in one orbital, as in `molecular_orbitals`, half of the time both are on the same
    atom, and the molecule wrongly costs far more than two atoms.
    """
    # 8 Bohr radii apart the atoms barely touch. With free mixing the pair is
    # within a thousandth of two atoms; with one shared orbital it is over 0.2
    # hartrees too high.
    far = exact(8)
    single = _orbitals.in_pairs(H, H, far).energy - 2 * _orbitals.alone(H, 1)
    return 0 < two_electrons(far) - 2 * atom < exact("0.001") and single > exact("0.2")


@theorem
def the_energy_of_an_atom_is_exact():
    """e^(-r) solves the equation with -1/2 at every place tried."""
    # The lowest wave of hydrogen, checked at two places, in the pull of one
    # proton.
    wave = _schrodinger.hydrogen_wave(1, 0, lambda x, y, z: 1)
    at = [(exact(1), exact(2), exact(2)), (exact(2), exact(3), exact(6))]
    return _schrodinger.stationary(wave, _schrodinger.pull_of(1), atom, at)


@theorem
def a_number_of_atoms_is_whole_and_not_below_zero():
    """Minus one atom, and half of one, are refused and not found to be bound."""
    return surely_bound.applies(-1, 1) and not any(
        surely_bound.applies(-1, atoms) for atoms in (-1, exact("1/2"))
    )
