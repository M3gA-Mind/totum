"""A salt as a crystal of point charges: its energy by adding up the ions.

Madelung's sum gives the Coulomb energy of rock salt. Born and Lande add a short-range push, and
the Born-Haber cycle gives the same energy from heats that were measured. The two routes do not
agree exactly: the formula is 4.3% under the cycle for sodium chloride, 4.4% for potassium
chloride and 3.1% for sodium fluoride, and 14.5% under for silver chloride, whose bonds are
partly shared. The radius-ratio rule, which guesses a structure from ion sizes, is wrong for
6 of the 14 salts tried here.
"""

use("sources")

_constants = use("constants")
_counting = use("counting")
_electrostatics = use("electrostatics")
_solids = use("solids")
_thermodynamics = use("thermodynamics")

# Avogadro's number, the charge of a proton, and Coulomb's constant, 1 / (4 pi
# epsilon_0).
_N, _e, _k = _constants.avogadro, _constants.elementary_charge, _constants.coulomb

# The Madelung constant of rock salt, for distances measured between nearest ions, from
# https://en.wikipedia.org/wiki/Madelung_constant (table of structures, sodium chloride).
rock_salt_madelung = exact("1.747565")


def _above_zero(**values):
    """Refuse a distance, a constant, or a count that is zero or less, and say which."""
    for name, value in values.items():
        if not value > 0 * value:
            raise ChemError(f"the {name} must be above zero: it is {value}")


def _length(distance):
    """Refuse a distance that is not a length above zero: a bare number or a time is no distance."""
    if not (isinstance(distance, Quantity) and distance.dimension == quantity("1 m").dimension):
        raise ChemError(f"the distance must be a length, such as 282 pm: it is {distance}")
    _above_zero(distance=distance)


def _charges(**charges):
    """Refuse a charge that is not above zero: charges here are sizes, in units of e."""
    for name, z in charges.items():
        if isinstance(z, Quantity) or not z > 0:
            raise ChemError(
                f"the {name} charge must be above zero, as a size in units of e: it is {z}"
            )


def _energy_of_a_cube(z, distance, cubes=5):
    """Build a crystal of rock salt as a cube of ions, and add up the push on its centre ion.

    Ions on a face of the cube count half, on an edge a quarter, and at a corner an eighth
    (Evjen), so that the cube is neutral overall. Each ion is a point charge `z` times the
    electron's, and `distance` apart from its nearest neighbours. This gives the energy of one
    ion pair, which is the energy of the centre ion in the field of all the others.
    """
    _length(distance)
    _charges(ion=z)
    nothing, charges = 0 * distance, []

    # Every site of the cube but the centre, `cubes` steps out along each axis.
    for i in range(-cubes, cubes + 1):
        for j in range(-cubes, cubes + 1):
            for k in range(-cubes, cubes + 1):
                if i == j == k == 0:
                    continue

                # Halve the share once for each face of the cube that the site
                # lies on.
                share = exact(1)
                for step in (i, j, k):
                    if abs(step) == cubes:
                        share = share / 2

                # Ions alternate in sign, so the nearest neighbours carry the
                # opposite sign to the centre, and their sign is taken as plus.
                sign = 1 if (i + j + k) % 2 else -1
                charges.append((sign * share * z * _e, (i * distance, j * distance, k * distance)))

    # The pull on the centre ion is its charge times the potential there, per
    # mole of pairs.
    centre = _electrostatics.potential(charges, (nothing, nothing, nothing))
    return z * _e * centre * _N


# The cube is tried for sodium chloride (charge 1, 282.01 pm) and magnesium
# oxide (charge 2, 210.6 pm), the distances listed for both below.
@reduction(
    of=_energy_of_a_cube,
    tried=[(1, quantity("282.01 pm")), (2, quantity("210.6 pm"))],
    within=exact("0.0003"),
)
def coulomb_energy(z, distance):
    """The Coulomb energy per mole of ion pairs in rock salt, as released on forming it.

    It is the Madelung constant times the energy of one pair, and it is the sum over all ions
    that the cube adds up, done once.

    The cube of 5 layers is 3.7e-5 from the formula, and cubes of 10 and 15 layers are 2e-6 and
    7e-7 from it, so the layers are enough; the bounds do not cover them. The ratio does not depend
    on the charge or the distance, so the range is always.
    """
    _counting.no_truth_values(z=z)
    _length(distance)
    _charges(ion=z)
    return rock_salt_madelung * z**2 * _N * _k * _e**2 / distance


def naive_sum(radius_squared):
    """Add the signs over distances of every ion inside a sphere (not the way to do it).

    This is the Madelung sum with full weights, cut off by a sphere. It never settles, because
    each new shell of ions carries a net charge that grows with its size.
    """
    _counting.no_truth_values(radius_squared=radius_squared)
    if radius_squared < 1:
        raise ChemError(
            f"the radius squared must be at least 1 (the nearest ion): it is {radius_squared}"
        )
    total, reach = exact(0), 1

    # The smallest whole number of steps that reaches past the sphere along each
    # axis.
    while reach * reach <= radius_squared:
        reach += 1
    for i in range(-reach, reach + 1):
        for j in range(-reach, reach + 1):
            for k in range(-reach, reach + 1):
                # `d` is the square of the distance, in units of the nearest
                # distance.
                d = i * i + j * j + k * k
                if 0 < d <= radius_squared:
                    total += (1 if (i + j + k) % 2 else -1) / sqrt(exact(d))
    return total


def born_lande_energy(madelung, z_plus, z_minus, distance, exponent):
    """The energy per mole released on forming a crystal from gaseous ions (Born and Lande).

    The ions are point charges, with a push at short range that grows as the distance to the
    power of minus `exponent`. The exponent is set by how stiff the crystal is, and the term
    `1 - 1/n` is what that push gives back.
    """
    _counting.no_truth_values(z_plus=z_plus, z_minus=z_minus)
    _above_zero(madelung=madelung)
    _length(distance)
    _charges(positive=z_plus, negative=z_minus)
    if not exponent > 1:
        raise ChemError(f"the Born exponent must be above 1: it is {exponent}")

    # The pull between one pair of ions at the distance where the crystal rests.
    pair = _k * z_plus * z_minus * _e**2 / distance
    return _N * madelung * pair * (1 - 1 / exponent)


def born_mayer_energy(madelung, z_plus, z_minus, distance, softness):
    """The same, if the push falls off as an exponential with a length `softness` (Born, Mayer)."""
    _counting.no_truth_values(z_plus=z_plus, z_minus=z_minus)
    _above_zero(madelung=madelung, softness=softness)
    _length(distance)
    _charges(positive=z_plus, negative=z_minus)
    if not softness < distance:
        raise ChemError(
            f"the softness must be under the distance: it is {softness}, not under {distance}"
        )
    pair = _k * z_plus * z_minus * _e**2 / distance
    return _N * madelung * pair * (1 - softness / distance)


# Pauling electronegativities, from
# https://en.wikipedia.org/wiki/Electronegativities_of_the_elements_(data_page).
_PAULING = {
    Li: "0.98", Na: "0.93", K: "0.82", Rb: "0.82", Cs: "0.79", Mg: "1.31", Ag: "1.93",
    F: "3.98", Cl: "3.16", Br: "2.96", I: "2.66", O: "3.44",
}  # fmt: skip


# Born exponents run from 5 for ions like helium to 12 for ions like xenon (table in
# https://en.wikipedia.org/wiki/Born%E2%80%93Land%C3%A9_equation: He 5, Ne 7, Ar 9, Kr 10, Xe 12).
_BORN_LEAST, _BORN_MOST = 5, 12


def _mostly_ionic(lattice, cation, anion, z_plus, z_minus, madelung, distance, exponent):
    """Both elements are listed and differ in electronegativity by more than 1.7, and the Born
    exponent is from 5 to 12.

    Pauling put 50% ionic character at a difference of 1.7
    (https://en.wikipedia.org/wiki/Ionic_bonding). The Born exponents listed for ions like helium
    to ions like xenon run from 5 to 12: with an exponent near 1 the allowed gap is
    larger than the energy and anything would pass.
    """
    if isinstance(exponent, Quantity) or not _BORN_LEAST <= exponent <= _BORN_MOST:
        return False

    # An element without a listed electronegativity cannot be shown to bond as
    # ions.
    if cation not in _PAULING or anion not in _PAULING:
        return False
    return exact(_PAULING[anion]) - exact(_PAULING[cation]) > exact("1.7")


# Born-Lande against Born-Haber ("Calculated" and "Experimental" columns), kJ/mol, from
# https://en.wikipedia.org/wiki/Born%E2%80%93Land%C3%A9_equation (after Johnson). The calculated
# numbers come from the formula and the experimental ones from cycles, and not from this program.
_PUBLISHED = {"NaCl": (756, 787), "LiF": (1007, 1046), "CaCl2": (2170, 2255)}

# The formula is short of the cycle by this share of the cycle in each: 3.9%, 3.7% and 3.8%.
_SHORTFALL = max(exact(b - a) / b for a, b in _PUBLISHED.values())


def allowed_gap(exponent):
    """How far Born-Lande may lie from the cycle, as a share of the cycle, for a Born exponent.

    It is the shortfall that the published values show (what the push-only model leaves out, such
    as the pull between the electron clouds), plus what a Born exponent that is one too large
    would add: the formula `1 - 1/n` falls by `1/(n - 1)^2` of itself when n is one less. The
    shortfall is read off NaCl, LiF and CaCl2 in `_PUBLISHED`, so NaCl is both what sets it and a
    case tried below; KCl, NaF, and MgO were not used to set it.
    """
    if not _BORN_LEAST <= exponent <= _BORN_MOST:
        raise ChemError(
            f"the Born exponent must be from {_BORN_LEAST} (helium-like ions) to {_BORN_MOST} "
            f"(xenon-like): it is {exponent}"
        )
    return _SHORTFALL + 1 / (exponent - 1) ** 2


@law(
    when=_mostly_ionic,
    source=(
        "Wikipedia, Born–Landé equation, "
        "https://en.wikipedia.org/wiki/Born%E2%80%93Land%C3%A9_equation, read on "
        "2026-12-20"
    ),
    source=(
        "Wikipedia, Born-Landé equation, "
        "https://en.wikipedia.org/wiki/Born%E2%80%93Land%C3%A9_equation, read on "
        "2026-12-20"
    ),
)
def born_lande(lattice, cation, anion, z_plus, z_minus, madelung, distance, exponent):
    """The energy of a salt is that of point ions, less what the push at short range gives back.

    Approximate: the formula and the cycle are apart by `allowed_gap`, about 6% of the cycle. It
    is not exact: for the alkali halides it is 3% to 4.4% under the cycle, because the model has
    no pull between electron clouds. It is for bonds that are mostly ionic. Where the atoms are
    nearly alike in electronegativity, as in silver chloride, it is 14.5% under.
    """
    energy = born_lande_energy(madelung, z_plus, z_minus, distance, exponent)

    # `lattice` is the energy from the cycle; the formula must fall within the
    # allowed share of it.
    return abs(lattice - energy) < lattice * allowed_gap(exponent)


@law(
    always=(
        "Enthalpy is a state function, so the heat from the elements to the crystal is the same by "
        "either path, for every salt."
    ),
    source=(
        "OpenStax Chemistry 2e, §7.5, Strengths of Ionic and Covalent Bonds (Born-Haber "
        "cycle); Wikipedia, Hess's law, https://en.wikipedia.org/wiki/Hess%27s_law, read "
        "on 2026-12-20"
    ),
    source=(
        "OpenStax Chemistry 2e, §7.5, Strengths of Ionic and Covalent Bonds (Born-Haber "
        "cycle); Wikipedia, Hess's law, https://en.wikipedia.org/wiki/Hess%27s_law, read "
        "on 2026-12-20"
    ),
)
def hess_cycle(formation, atoms_of_metal, ionization, atoms_of_halogen, affinity, lattice):
    """A salt forms from its elements by the same total heat as by way of gaseous ions (Hess).

    The steps are: turn the metal and halogen into gaseous atoms, take an electron from each
    metal atom and give it to a halogen atom, and let the ions fall together into a crystal.
    All values are per mole of salt, in the heat taken up by each step, and `lattice` is the
    energy released in the last one.
    """
    # Making the ions takes heat in, and the affinity and the lattice give heat
    # out.
    steps = atoms_of_metal + ionization + atoms_of_halogen - affinity - lattice
    return agrees(steps, formation)


def lattice_energy(
    cation, anion, formation, atoms_of_metal, ionization, atoms_of_halogen, affinity
):
    """The energy that gaseous ions release on forming a crystal, from heats that were measured.

    It uses Hess's law from `thermodynamics`: the reaction of the two ions into the salt has
    the heat of formation of the salt, less that of each ion. A gaseous ion forms from an atom
    by its ionization energy, or the opposite of its electron affinity. This is for a salt with
    one cation and one anion, and it is not exact: the energies of the ions are taken at zero
    and not at room temperature, which differs by a few kJ/mol.
    """
    positive, negative = ion(cation, 1), ion(anion, -1)
    salt = molecule(cation + anion)
    made = reaction(positive + negative >> salt)

    # Heats of formation: each gaseous ion is made from the elements, step by
    # step.
    heats = {
        positive: atoms_of_metal + ionization,
        negative: atoms_of_halogen - affinity,
        salt: formation,
    }

    # The reaction gives heat out, and the lattice energy is that heat counted
    # as released.
    return -_thermodynamics.reaction_enthalpy(made, heats)


def _per_mole(energy):
    """An energy of one particle, as a heat per mole."""
    return energy * _N


# Heats per mole at 298 K, and energies per atom, from the NIST Chemistry WebBook (the pages
# for each salt, element, and atom; the electron affinity of Cl is from Trainham et al. 1987
# and of F from Blondel et al. 2001). Where NIST gives no uncertainty, one in the last digit
# is assumed, or 0.2 kJ/mol for a heat of formation, and this is an assumption.
_atom_Cl, _affinity_Cl = (
    measured("121.301(8) kJ/mol", "nist-webbook"),
    measured("3.612709(87) eV", "nist-webbook"),
)
_atom_F, _affinity_F = (
    measured("79.38(30) kJ/mol", "nist-webbook"),
    measured("3.401191(26) eV", "nist-webbook"),
)
_atom_Na, _ionization_Na = (
    measured("107.5(7) kJ/mol", "nist-webbook"),
    measured("5.13908(1) eV", "nist-webbook"),
)
_atom_K, _ionization_K = (
    measured("89.0(8) kJ/mol", "nist-webbook"),
    measured("4.34066(1) eV", "nist-webbook"),
)
_atom_Ag, _ionization_Ag = (
    measured("284.9(8) kJ/mol", "nist-webbook"),
    measured("7.57624(1) eV", "nist-webbook"),
)

# cation, anion, heat of formation of the solid, heat of making each gaseous atom and its
# ionization energy or electron affinity, and the distance between nearest ions: half the edge
# of the cube, from the pages of each salt on https://en.wikipedia.org (X-ray results).
salts = {
    "NaCl": (Na, Cl, measured("-411.12(20) kJ/mol", "nist-webbook"), _atom_Na, _ionization_Na,
             _atom_Cl, _affinity_Cl, measured("282.01(1) pm", "wikipedia-sodium-chloride"), 8),
    "KCl": (K, Cl, measured("-436.68(20) kJ/mol", "nist-webbook"), _atom_K, _ionization_K,
            _atom_Cl, _affinity_Cl, measured("314.60(5) pm", "wikipedia-potassium-chloride"), 9),
    "NaF": (Na, F, measured("-575.38(20) kJ/mol", "nist-webbook"), _atom_Na, _ionization_Na,
            _atom_F, _affinity_F, measured("231.0(5) pm", "wikipedia-sodium-fluoride"), 7),
    "AgCl": (Ag, Cl, measured("-127.01(5) kJ/mol", "nist-webbook"), _atom_Ag, _ionization_Ag,
             _atom_Cl, _affinity_Cl, measured("277.5(5) pm", "wikipedia-silver-chloride"),
             exact("9.5")),
}  # fmt: skip
# The Born exponent is 7 for ions like neon, 9 like argon, and 10 like krypton, and the average
# of the two for a salt of two kinds (https://wiredchemist.com/chemistry/data/born-exponent,
# after Huheey): NaCl is 8, NaF 7, KCl 9, and AgCl 9.5.


def _known(name):
    """Refuse a salt that has no heats listed here, and name the ones that have."""
    if name not in salts:
        raise ChemError(f"{name} has no heats listed: use one of {', '.join(salts)}")


def measured_lattice_energy(name):
    """The energy that ions release on forming a salt, from its measured heats (Born-Haber)."""
    _known(name)
    cation, anion, formation, atoms_m, ionization, atoms_x, affinity, _, _ = salts[name]

    # Ionization energy and affinity are listed per atom, in eV, and turned into
    # heats per mole.
    return lattice_energy(
        cation, anion, formation, atoms_m, _per_mole(ionization),
        atoms_x, _per_mole(affinity),
    )  # fmt: skip


def model_lattice_energy(name):
    """The Born-Lande energy of a rock-salt crystal of one of the salts, with charge one."""
    _known(name)
    *_, distance, exponent = salts[name]
    return born_lande_energy(rock_salt_madelung, 1, 1, distance, exponent)


# Radii of ions with six neighbours (Shannon's effective radii), in picometres, from
# https://en.wikipedia.org/wiki/Ionic_radius, and the structure each salt really has, with the
# number of neighbours of each ion: from the pages of each salt on https://en.wikipedia.org.
_RADII = {
    Li: 76, Na: 102, K: 138, Rb: 152, Cs: 167, Mg: 72, Ag: 115,
    F: 133, Cl: 181, Br: 196, I: 220, O: 140,
}  # fmt: skip

# Each salt: its cation, its anion, and how many nearest neighbours each ion
# really has.
structures = {
    "NaCl": (Na, Cl, 6), "KCl": (K, Cl, 6), "NaF": (Na, F, 6), "NaBr": (Na, Br, 6),
    "LiF": (Li, F, 6), "CsCl": (Cs, Cl, 8), "CsBr": (Cs, Br, 8), "CsI": (Cs, I, 8),
    "RbCl": (Rb, Cl, 6), "KF": (K, F, 6), "CsF": (Cs, F, 6), "LiI": (Li, I, 6),
    "MgO": (Mg, O, 6), "AgCl": (Ag, Cl, 6),
}  # fmt: skip


def critical_ratio(neighbours):
    """The smallest cation-to-anion radius ratio at which hard spheres can touch all neighbours.

    It follows from geometry: sqrt(12 / (12 - n)) - 1 for n of 3, 4, 6, or 8.
    """
    _counting.no_truth_values(neighbours=neighbours)
    if not 0 < neighbours < 12:
        raise ChemError(f"the number of neighbours must be from 1 to 11: it is {neighbours}")
    return sqrt(exact(12) / (12 - neighbours)) - 1


def radius_ratio_neighbours(cation, anion):
    """How many neighbours the radius-ratio rule gives each ion: the most that the ratio allows."""
    for atom in (cation, anion):
        if atom not in _RADII:
            raise ChemError(
                f"no ion radius is listed for {atom}: use one of {', '.join(map(str, _RADII))}"
            )
    ratio = exact(_RADII[cation]) / _RADII[anion]

    # A count is allowed if the cation is big enough to touch all those anions
    # at once.
    allowed = [n for n in (3, 4, 6, 8) if critical_ratio(n) < ratio]
    return max(allowed) if allowed else 2


def _a_salt_that_was_tried(name):
    """The salt is one of those listed in `structures`."""
    return name in structures


@law(
    when=_a_salt_that_was_tried,
    source=(
        "Wikipedia, Pauling's rules (first rule, the radius ratio rule), "
        "https://en.wikipedia.org/wiki/Pauling%27s_rules, read on 2026-12-20"
    ),
    source=(
        "Wikipedia, Pauling's rules (first rule, the radius ratio rule), "
        "https://en.wikipedia.org/wiki/Pauling%27s_rules, read on 2026-12-20"
    ),
)
def radius_ratio_rule(name):
    """A salt packs as many neighbours around each ion as the sizes of the ions allow.

    Approximate, and often wrong: of the 14 salts tried here, it is right for 8. It treats ions as
    hard spheres, and does not know that a large cation can still sit among six anions.
    """
    if name not in structures:
        raise ChemError(f"{name} is not one of the salts tried: {', '.join(structures)}")
    cation, anion, real = structures[name]
    return radius_ratio_neighbours(cation, anion) == real


# Edge of the cube of magnesium oxide, 4.212 angstrom, from the infobox of
# https://en.wikipedia.org/wiki/Magnesium_oxide; no error is given, so one unit in the last digit
# of the edge is taken (0.001 angstrom), and it is halved here.
_MgO_distance = measured("210.60(5) pm", "wikipedia-magnesium-oxide")
_NaCl_edge = measured("564.02(1) pm", "wikipedia-sodium-chloride")


@theorem
def adding_every_ion_in_a_neutral_cube_gives_the_madelung_constant():
    """The cube sum gives 1.7476, the published constant, to 2 parts in 10,000."""
    # The nearest distance in sodium chloride, as in `salts` below.
    distance = quantity("282.01 pm")

    # Divide the cube's energy by that of one pair, per mole, to leave the bare
    # constant.
    pair = _k * _e**2 / distance * _N
    found = coulomb_energy.raw(1, distance) / pair
    return abs(found - rock_salt_madelung) < exact("0.0004")


@theorem
def a_crystal_binds_1_75_times_more_than_one_pair():
    """The pair of ions alone has the energy that `electrostatics` gives, 492 kJ/mol."""
    distance = quantity("282.01 pm")

    # A lone pair of opposite charges has negative energy; the minus sign counts
    # it as released.
    pair = _electrostatics.potential_energy(-_e, _e, distance) * -_N
    return (
        abs(pair - quantity("492 kJ/mol")) < quantity("1 kJ/mol")
        and coulomb_energy(1, distance) > pair * exact("1.74")
        and coulomb_energy(1, distance) < pair * exact("1.75")
    )


@theorem
def what_cannot_be_a_distance_an_exponent_or_a_salt_is_refused():
    """A Born exponent of 1 divided by zero, and an unknown salt or ion was a bare lookup error."""
    refused = 0

    # Thirteen bad requests: exponents out of range, unknown salts and ions, a
    # time used as a distance, a negative charge or distance, a softness past
    # the distance, and impossible sizes.
    for ask in (
        lambda: allowed_gap(1),
        lambda: allowed_gap(exact("1.1")),
        lambda: measured_lattice_energy("KBr"),
        lambda: model_lattice_energy("KBr"),
        lambda: coulomb_energy(1, quantity("282 s")),
        lambda: born_lande_energy(rock_salt_madelung, 1, -1, quantity("282 pm"), 8),
        lambda: born_lande_energy(rock_salt_madelung, 1, 1, quantity("282 pm"), 0),
        lambda: born_mayer_energy(rock_salt_madelung, 1, 1, quantity("282 pm"), quantity("300 pm")),
        lambda: coulomb_energy(1, quantity("-282 pm")),
        lambda: naive_sum(0),
        lambda: critical_ratio(12),
        lambda: radius_ratio_rule("NaI3"),
        lambda: radius_ratio_neighbours(Au, Cl),
    ):
        try:
            ask()
        except ChemError:
            refused += 1

    # The law also stays out of gold chloride, which has no listed
    # electronegativity, and out of a Born exponent of 1.1, below the 5 of the
    # lightest ions.
    return (
        refused == 13
        and not born_lande.applies(
            quantity("700 kJ/mol"), Au, Cl, 1, 1, rock_salt_madelung, quantity("280 pm"), 8
        )
        and not born_lande.applies(
            quantity("787 kJ/mol"),
            Na,
            Cl,
            1,
            1,
            rock_salt_madelung,
            quantity("282 pm"),
            exact("1.1"),
        )
    )


@theorem
def a_sum_over_spheres_never_settles():
    """Cut off by spheres of radius 3 to 9, the sum wanders by more than 5 and changes sign."""
    sums = [naive_sum(r * r) for r in range(3, 10)]
    return max(sums) - min(sums) > 5 and min(sums) < 0 < max(sums)


@theorem
def the_cycle_gives_787_for_salt_against_786_published():
    """Born-Haber for NaCl is 787 kJ/mol. Wikipedia lists 786, from the same kind of data.

    The two use the same method, so this checks arithmetic and units more than nature. They are
    1.2 kJ/mol apart, and the margin of 7.9 kJ/mol (1%) is for what the cycle leaves open: heats
    at 298 K against 0 K differ by a few kJ/mol, and published values have three digits. A table
    by Huheey gives 769 for NaCl, so published values differ by 2%.
    """
    energy = measured_lattice_energy("NaCl")
    return abs(energy - quantity("786 kJ/mol")) < quantity("7.9 kJ/mol")


@theorem
def the_cycle_gives_916_for_silver_chloride_as_huheey_lists():
    """Born-Haber for AgCl is 916 kJ/mol; Huheey's table has 916 (https://wiredchemist.com/chemistry/data/lattice-energies).

    They are 0.4 kJ/mol apart. The margin of 9.2 kJ/mol (1%) is as for NaCl above.
    """
    energy = measured_lattice_energy("AgCl")
    return abs(energy - quantity("916 kJ/mol")) < quantity("9.2 kJ/mol")


@theorem
def the_cycle_closes_for_each_salt():
    """`thermodynamics` and the steps written out by hand give one lattice energy for each salt.

    This checks the bookkeeping of signs, not nature: both use the same heats.
    """
    results = []

    # Each salt must close its cycle with the lattice energy found for it.
    for name, (_, _, formation, atoms_m, ion_m, atoms_x, affinity, _, _) in salts.items():
        lattice = measured_lattice_energy(name)
        results.append(
            hess_cycle(formation, atoms_m, _per_mole(ion_m), atoms_x, _per_mole(affinity), lattice)
        )

    # With the sign of the affinity of chlorine flipped, the cycle for NaCl must
    # not close.
    wrong = hess_cycle(
        salts["NaCl"][2], salts["NaCl"][3], _per_mole(salts["NaCl"][4]),
        salts["NaCl"][5], -_per_mole(salts["NaCl"][6]), measured_lattice_energy("NaCl"),
    )  # fmt: skip
    return all(results) and not wrong


@theorem
def ions_as_points_are_a_few_percent_under_the_cycle_for_alkali_halides():
    """Born-Lande is 4.3% under the cycle for NaCl, 4.4% for KCl, and 3.1% for NaF.

    The law accepts all three, with its gap of about 6%. The gaps are stated here by their own
    size, with their errors (for NaF, the heats and the distance leave 1.1 points). They have the
    sign and size of the published shortfall of NaCl, LiF and CaCl2.
    """
    # The gap of each salt is how far the formula falls short, as a share of the
    # cycle.
    gaps = {}
    for name in ("NaCl", "KCl", "NaF"):
        cycle = measured_lattice_energy(name)
        gaps[name] = (cycle - model_lattice_energy(name)) / cycle
    law_holds = all(
        born_lande(
            measured_lattice_energy(name), salts[name][0], salts[name][1], 1, 1,
            rock_salt_madelung, salts[name][7], salts[name][8],
        )
        for name in gaps
    )  # fmt: skip
    return (
        law_holds
        and exact("0.035") < gaps["NaCl"] < exact("0.05")
        and exact("0.035") < gaps["KCl"] < exact("0.05")
        and exact("0.01") < gaps["NaF"] < exact("0.05")
        and exact("0.036") < _SHORTFALL < exact("0.04")
    )


@theorem
def magnesium_oxide_is_4_percent_above_the_published_energy_and_inside_the_gap():
    """For Mg2+ and O2-, Born-Lande gives 3953 kJ/mol against 3795 published (Wikipedia, "Lattice
    energy"). The formula is 4.2% over it, and the law accepts that.

    Its cycle needs the second electron affinity of oxygen, which is not measurable for a free
    ion. So the published value rests on a calculation and is not `measured`, and this is weaker
    than the others. The sign is the other way from the alkali halides, which this does not
    explain.
    """
    published = quantity("3795 kJ/mol")

    # Both ions are like neon, so the Born exponent is 7.
    model = born_lande_energy(rock_salt_madelung, 2, 2, _MgO_distance, 7)
    return born_lande(published, Mg, O, 2, 2, rock_salt_madelung, _MgO_distance, 7) and exact(
        "0.03"
    ) < (model - published) / published < exact("0.05")


@theorem
def born_mayer_with_30_pm_is_closer_but_still_under_the_cycle():
    """With the softness of 30 pm that Wikipedia gives for the alkali halides, NaCl is 2.3% under.

    That is nearer than Born-Lande (4.3%), so part of the gap is the form of the push. Both
    are under the cycle, which is what a model without the pull between electron clouds does.
    The softness is a published fit to compressibility, not a measurement made here.
    """
    cycle, distance = measured_lattice_energy("NaCl"), salts["NaCl"][7]

    # The order must be Born-Lande, then Born-Mayer, then the cycle, from least
    # to most.
    mayer = born_mayer_energy(rock_salt_madelung, 1, 1, distance, quantity("30 pm"))
    landé = model_lattice_energy("NaCl")
    return landé < mayer < cycle and exact("0.015") < (cycle - mayer) / cycle < exact("0.03")


@theorem
def a_missing_push_or_a_wrong_constant_is_caught():
    """Without the `1 - 1/n` term (9.6% over the cycle), or with half the Madelung constant, NaCl
    is refused."""
    cycle, distance = measured_lattice_energy("NaCl"), salts["NaCl"][7]

    # A Born exponent of a million makes `1 - 1/n` all but 1: the push is gone.
    no_push = abs(
        cycle - born_lande_energy(rock_salt_madelung, 1, 1, distance, 10**6)
    ) < cycle * allowed_gap(8)
    half = born_lande(cycle, Na, Cl, 1, 1, rock_salt_madelung / 2, distance, 8)
    return not no_push and not half


@theorem
def pure_ions_fail_for_silver_chloride():
    """Silver chloride is outside the range, and the formula is 14.5% below the cycle.

    Silver and chlorine differ in electronegativity by 1.23. Their bond is partly shared, and
    the shared part adds energy that point charges do not have.
    """
    cycle = measured_lattice_energy("AgCl")
    case = (Ag, Cl, 1, 1, rock_salt_madelung, salts["AgCl"][7], salts["AgCl"][8])
    model = model_lattice_energy("AgCl")

    # NaCl, with the same charges and the same kind of crystal, stays inside the
    # range.
    return (
        not born_lande.applies(cycle, *case)
        and born_lande.applies(measured_lattice_energy("NaCl"), Na, Cl, 1, 1,
                               rock_salt_madelung, salts["NaCl"][7], 8)
        and model < cycle * exact("0.87")
        and model > cycle * exact("0.83")
    )  # fmt: skip


@theorem
def the_radius_ratio_rule_is_right_for_eight_salts_and_wrong_for_six():
    """Guessing a structure from the sizes of ions is right for 8 of 14 salts.

    It is wrong for the other 6. This names each one, so that a rule that is
    often taught is shown with how often it fails.
    """
    right = [n for n in structures if radius_ratio_rule(n)]
    wrong = [n for n in structures if not radius_ratio_rule(n)]
    return right == ["NaCl", "NaBr", "LiF", "CsCl", "CsBr", "CsI", "MgO", "AgCl"] and wrong == [
        "KCl", "NaF", "RbCl", "KF", "CsF", "LiI",
    ]  # fmt: skip


@theorem
def the_critical_ratios_come_from_geometry():
    """Octahedral holes close at 0.4142 and cubic ones at 0.7321."""
    # Six neighbours need sqrt(2) - 1, eight need sqrt(3) - 1, and more
    # neighbours need more room.
    return (
        abs(critical_ratio(6) - (sqrt(exact(2)) - 1)) < exact("1e-9")
        and abs(critical_ratio(8) - (sqrt(exact(3)) - 1)) < exact("1e-9")
        and critical_ratio(4) < critical_ratio(6) < critical_ratio(8)
    )


@theorem
def the_cell_of_salt_holds_four_pairs_and_weighs_2_17_grams_per_cm3():
    """Four pairs in an edge of 564.02 pm give a density that CRC lists as 2.17 g/cm3.

    That is the density in `solids`, and it checks the distance used for the energies.
    """
    density = _solids.crystal_density(molecule(Na + Cl), _solids.rock_salt, _NaCl_edge)

    # 2.17 g/cm3 is the measured density of salt, with one in the last digit as
    # its error.
    # CRC, via Wikipedia: Sodium chloride
    return agrees(density, measured("2.17(1) g/cm^3", "wikipedia-sodium-chloride"))


@theorem
def the_radius_ratio_rule_is_asked_only_of_the_salts_tried():
    """A salt that is not listed is refused, and not found wrong."""
    return radius_ratio_rule.applies("NaCl") and not radius_ratio_rule.applies("kryptonite")
