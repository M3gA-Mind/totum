"""The nucleus as protons and neutrons in shells, as electrons are in atoms.

Each proton or neutron moves in the average pull of the others, close to a harmonic well. A
strong link between its spin and its orbit splits the levels, and only then do the gaps fall at
the observed magic numbers (Goeppert Mayer and Jensen). Protons and neutrons fill their levels
separately.

A level is written (n, l, j): the count of levels with that l, the orbital angular momentum,
and the total angular momentum with spin.
"""

# Neighbours in a list, two at a time: (a, b), (b, c), and so on.
from itertools import pairwise as _pairwise

# The letters for l = 0, 1, 2, ...: s, p, d, f, and on through the alphabet.
_angular = "spdfghij"

# Other programs of the library that this one builds on, and the spin of
# a nucleon, 1/2.
_binding = use("binding")
_counting = use("counting")
_half = exact("1/2")
_identical = use("identical_particles")
_isotopes = use("isotopes")
_wells = use("wells")
_constants = use("constants")

# Where the measured level energies below come from.
use("sources")

# The strength of the spin-orbit link, and of a term that lowers levels with high l, as shares
# of the spacing of the well. Both are chosen to fit, not derived. Typical values are 0.05 to
# 0.07 for the first and 0 to 0.7 for the second (Nilsson).
_LINK = exact("0.06")
_FLATTEN = exact("0.4")

MAGIC = (2, 8, 20, 28, 50, 82, 126)
"""The numbers of protons or of neutrons that make a nucleus unusually stable."""


def spin_orbit(angular, total):
    """The value of l . s, from j^2 = l^2 + s^2 + 2 l . s, in units of hbar^2."""
    _counting.no_truth_values(angular=angular)
    return (total * (total + 1) - angular * (angular + 1) - _half * (_half + 1)) / 2


def level_energy(level, link=_LINK, flatten=_FLATTEN):
    """The energy of a level, as a multiple of the spacing of the harmonic well."""
    n, angular, total = level

    # The shell of the harmonic well, from 0; its energy is the shell plus 3/2.
    shell = 2 * (n - 1) + angular

    # The second term is measured from its average over the shell, so it only spreads levels.
    bend = angular * (angular + 1) - exact(shell * (shell + 3)) / 2 if shell > 2 else 0
    return shell + exact("3/2") - link * (2 * spin_orbit(angular, total) + flatten * bend)


def levels(link=_LINK, flatten=_FLATTEN):
    """Every level of the first eight shells, from the lowest."""
    # In each shell, l goes down from the shell in steps of 2, and j is l + 1/2
    # or l - 1/2.
    found = [
        ((shell - angular) // 2 + 1, angular, angular + side)
        for shell in range(8)
        for angular in range(shell % 2, shell + 1, 2)
        for side in (_half, -_half)
        if angular + side > 0
    ]
    return sorted(found, key=lambda level: level_energy(level, link, flatten))


def capacity(level):
    """How many protons, or neutrons, a level holds: one for each direction of j."""
    return int(2 * level[2] + 1)


def closed_shells(least_gap, most, link=_LINK, flatten=_FLATTEN):
    """The numbers of particles, up to `most`, that are followed by a gap of at least this size."""
    _counting.no_truth_values(most=most)
    order = levels(link, flatten)

    # Fill the levels in order, and note the count wherever a large gap follows.
    filled, found = 0, []
    for below, above in _pairwise(order):
        filled += capacity(below)
        gap = level_energy(above, link, flatten) - level_energy(below, link, flatten)
        if gap > least_gap and filled <= most:
            found.append(filled)
    return tuple(found)


# The order in which levels are seen to fill. Within a shell it depends a little on the nucleus,
# so it comes from experiment (Krane, Introductory Nuclear Physics, figure 5.6).
_FILLING = (
    "1s1 1p3 1p1 1d5 2s1 1d3 1f7 2p3 1f5 2p1 1g9 1g7 2d5 2d3 3s1 1h11 1h9 2f7 1i13 3p3 2f5 3p1"
)

# Protons and neutrons fill some levels in a different order. A hole goes where it costs least.
_PLACED = {
    ("proton", 81): "3s1",
    ("neutron", 81): "2d3",
    ("neutron", 83): "2f7",
    ("neutron", 127): "2g9",
}


def level(name):
    """Read a level such as "1d5", which is 1d(5/2)."""
    return int(name[0]), _angular.index(name[1]), exact(name[2:]) / 2


def spin_and_parity(level_):
    """What one particle in this level, or one missing from it, gives the whole nucleus."""
    _, angular, total = level_
    return total, (-1) ** angular


def _next_to_magic(isotope_):
    """One of the two numbers is magic, and the other is one more or one less than magic."""
    z, n = isotope_.protons, isotope_.neutrons
    return (z in MAGIC and (n - 1 in MAGIC or n + 1 in MAGIC)) or (
        n in MAGIC and (z - 1 in MAGIC or z + 1 in MAGIC)
    )


def odd_one_out(isotope_):
    """The level of the single extra, or missing, proton or neutron."""
    z, n = isotope_.protons, isotope_.neutrons

    # Of the two numbers, the odd one has a particle with no partner.
    kind, odd = ("proton", z) if z % 2 else ("neutron", n)
    if (kind, odd) in _PLACED:
        return level(_PLACED[kind, odd])

    # Fill the levels in the order seen, until the odd particle has a place.
    filled = 0
    for name in _FILLING.split():
        filled += capacity(level(name))
        if odd <= filled:
            return level(name)
    raise ChemError(f"no level is listed for {odd} protons or neutrons")


@law(
    when=_next_to_magic,
    source=(
        "Mayer (1949), doi:10.1103/PhysRev.75.1969, and Haxel, Jensen and Suess (1949), "
        "doi:10.1103/PhysRev.75.1766.2"
    ),
)
def one_particle_sets_the_spin(isotope_):
    """Filled shells have no spin, so one extra or missing particle gives the nucleus its own."""
    return (isotope_.spin, isotope_.parity) == spin_and_parity(odd_one_out(isotope_))


def two_neutron_energy(isotope_):
    """The energy needed to pull off the last two neutrons."""
    # The same element with two neutrons fewer.
    lighter = _isotopes.nucleus(isotope_.protons, isotope_.mass_number - 2)
    return _binding.binding_energy(isotope_) - _binding.binding_energy(lighter)


# One megaelectronvolt.
_MEV = quantity("1 MeV")


@theorem
def the_gaps_fall_at_the_magic_numbers():
    """With the spin-orbit link, the large gaps fall at the magic numbers.

    This is what the shell model was made to explain.
    """
    # A gap of over 0.35 of the spacing of the well counts as large.
    return closed_shells(exact("0.35"), 126) == MAGIC


@theorem
def without_the_spin_orbit_link_the_gaps_are_wrong():
    """A plain harmonic well gives 2, 8, and 20, and then goes astray."""
    return closed_shells(exact("0.35"), 126, link=exact(0)) == (2, 8, 20, 40, 70, 112)


@theorem
def a_plain_well_has_equal_steps():
    """Without the link this is the harmonic well of `wells`, in three directions at once."""
    # Any frequency would do.
    frequency = quantity("1e21 Hz")
    planck = _wells.harmonic_energy(1, frequency) - _wells.harmonic_energy(0, frequency)
    three = 3 * _wells.harmonic_energy(0, frequency)
    return all(
        three + (2 * (x[0] - 1) + x[1]) * planck == level_energy(x, link=exact(0)) * planck
        for x in levels()
    )


@theorem
def the_link_moves_levels_without_changing_their_average():
    """The two levels split from one l, counted by how many particles each holds."""
    # Each level weighed by the 2j + 1 particles it holds: the shifts cancel.
    return all(
        capacity((1, k, k + _half)) * spin_orbit(k, k + _half)
        + capacity((1, k, k - _half)) * spin_orbit(k, k - _half)
        == 0
        for k in range(1, 8)
    )


@theorem
def a_level_holds_as_many_as_exclusion_allows():
    """A level of spin j holds 2j + 1 nucleons of one kind, and not one more.

    No two can share a state (Pauli), and j has 2j + 1 directions.
    """
    return all(
        _identical.arrangements(capacity(x), capacity(x), fermions=True) == 1
        and _identical.arrangements(capacity(x) + 1, capacity(x), fermions=True) == 0
        for x in levels()
    )


@theorem
def spins_next_to_magic_numbers_are_predicted():
    """The rule fits 27 of the 28 nuclei it covers whose spin is firmly known.

    In potassium-47 the two highest proton levels trade places, so a different one is missing.
    """
    # Every nuclide next to a magic number whose spin was measured.
    every = [i for x in _isotopes.elements.values() for i in _isotopes.isotopes_of(x)]
    near = [i for i in every if "spin" in i.properties and one_particle_sets_the_spin.applies(i)]
    misfits = [i.name for i in near if not one_particle_sets_the_spin(i)]
    return len(near) == 28 and misfits == ["K-47"]


@theorem
def a_nucleus_between_shells_is_not_covered():
    """Uranium-235 is far from any magic number, so the rule is silent."""
    return not one_particle_sets_the_spin.applies(_isotopes.isotope(U, 235))


@theorem
def the_neutron_after_a_magic_number_is_loosely_held():
    """Past 126 neutrons in lead, the energy to remove two drops by 5 MeV instead of under 1."""
    # Lead has 82 protons. Lead-208 has 126 neutrons, a magic number; lead-210
    # has two more.
    removal = {a: two_neutron_energy(_isotopes.isotope(Pb, a)) for a in (204, 206, 208, 210)}
    before = removal[206] - removal[208]
    after = removal[208] - removal[210]
    return abs(before) < 1 * _MEV and 4 * _MEV < after < 6 * _MEV


@theorem
def magic_nuclei_are_bound_more_tightly_than_their_neighbours():
    """Next to the mass formula, tin-132 and lead-208 gain over 10 MeV on samarium-150."""

    def extra(isotope_):
        """The binding that the liquid drop of `binding` misses."""
        drop = _binding.estimated_binding(isotope_.protons, isotope_.mass_number)
        return _binding.binding_energy(isotope_) - drop

    # Samarium-150 lies between magic numbers.
    between = extra(_isotopes.isotope(Sm, 150))
    return all(extra(_isotopes.isotope(*x)) - between > 10 * _MEV for x in ((Sn, 132), (Pb, 208)))


@theorem
def tin_has_the_most_stable_isotopes():
    """Its 50 protons are magic, so ten numbers of neutrons suit it."""
    # Count the stable isotopes of tin, and of indium and antimony beside it.
    stable = {x: sum(i.stable for i in _isotopes.isotopes_of(x)) for x in (In, Sn, Sb)}
    return stable[Sn] >= 7 and stable[In] <= 2 and stable[Sb] <= 2


# A nucleus between closed shells is not round. Its many nucleons then turn together, as one body
# with a moment of inertia, and each spin J of its lowest band costs hbar^2 J (J + 1) / 2I (Bohr
# and Mottelson). The band has only even spins, 0, 2, 4, and so on.

# Spinning faster stretches the nucleus, which raises its moment of inertia and lowers each level
# of the band below the rigid one. Among 31 even-even nuclei from gadolinium to plutonium whose
# 4+ level is at least 3.25 times their 2+ (ENSDF), the 4+, 6+, and 8+ levels lie within 10% below
# J (J + 1) / 6 times the 2+. None lies above it by more than its errors: plutonium-244 seems to,
# by 1.7%, but its 2+ level is known only to 0.4 keV in 44.2.
_DEFORMED = exact("3.25")
_STRETCH = exact("0.10")


def moment_of_inertia(first):
    """The moment of inertia of a nucleus whose band starts with a 2+ level at `first`.

    The 2+ level costs hbar^2 2 (2 + 1) / 2I, which is 3 hbar^2 / I.
    """
    return 3 * _constants.reduced_planck**2 / first


def rotor_level(spin, first):
    """The energy of the level of `spin` in a band that rotates rigidly from a 2+ at `first`."""
    return first * spin * (spin + 1) / 6


def _a_deformed_band(spin, energy, first, second):
    """The spin is 4, 6, or 8, the energies are above zero, and the 4+ level `second` is at
    least 3.25 times the 2+ level `first`, as in a nucleus that is well deformed."""
    zero = 0 * first
    return spin in (4, 6, 8) and energy > zero and first > zero and second >= _DEFORMED * first


@law(
    when=_a_deformed_band,
    source=(
        "Bohr and Mottelson, Nuclear Structure, Vol. II (1975), ch. 4; the K = 0 rotor of Caprio, "
        "Structure of collective modes in transitional and deformed nuclei (2003), App. A.4, "
        "arXiv:nucl-ex/0502004"
    ),
)
def the_band_turns_as_a_stretching_rotor(spin, energy, first, second):
    """A level of the lowest band of a well-deformed even-even nucleus lies at or below the
    rigid rotor's, `rotor_level`, by at most 10%.

    Approximate: the 10% is the most that the measured bands fall below it up to spin 8. At
    higher spin the band can bend back, as pairs of nucleons break and align their spins.
    """
    rigid = rotor_level(spin, first)
    return rigid * (1 - _STRETCH) < energy <= rigid


# Level energies of the lowest band, from ENSDF via the IAEA Live Chart of Nuclides.
_URANIUM_238 = {
    2: measured("44.916(13) keV", "ensdf"),
    4: measured("148.38(3) keV", "ensdf"),
    6: measured("307.18(8) keV", "ensdf"),
    8: measured("518.1(3) keV", "ensdf"),
}
_YTTERBIUM_170 = {
    2: measured("84.25468(8) keV", "ensdf"),
    4: measured("277.43(4) keV", "ensdf"),
    6: measured("573.30(8) keV", "ensdf"),
    8: measured("963.32(10) keV", "ensdf"),
}
_SAMARIUM_152 = {
    2: measured("121.7818(3) keV", "ensdf"),
    4: measured("366.4793(9) keV", "ensdf"),
    8: measured("1125.39(3) keV", "ensdf"),
}
_PALLADIUM_106 = {2: measured("511.850(23) keV", "ensdf"), 4: measured("1229.30(4) keV", "ensdf")}


def _band_turns(band):
    """Whether the 4+, 6+, and 8+ levels of `band` lie as the law says."""
    return all(
        the_band_turns_as_a_stretching_rotor(spin, band[spin], band[2], band[4])
        for spin in (4, 6, 8)
    )


@theorem
def uranium_238_and_ytterbium_170_turn_as_rotors():
    """Their 4+ levels are 3.30 and 3.29 times their 2+, close to the rigid 10/3, and their 8+
    levels lie 3.9% and 4.7% below the rigid rotor's."""
    return _band_turns(_URANIUM_238) and _band_turns(_YTTERBIUM_170)


@theorem
def a_rotor_has_ten_thirds_and_a_vibrator_two():
    """A rigid rotor puts the 4+ level at 10/3 of the 2+. Palladium-106, which vibrates about a
    round shape instead, has 2.40, nearer the vibrator's 2."""
    ratio = _PALLADIUM_106[4] / _PALLADIUM_106[2]
    return rotor_level(4, 1) / rotor_level(2, 1) == exact("10/3") and 2 < ratio < exact("2.5")


@theorem
def a_band_that_is_not_well_deformed_is_refused():
    """Samarium-152, at 3.01, and palladium-106 are outside the range; its 8+ level lies 23%
    below the rigid rotor's. A level above the rigid rotor's would break the law."""
    samarium = the_band_turns_as_a_stretching_rotor.applies(
        8, _SAMARIUM_152[8], _SAMARIUM_152[2], _SAMARIUM_152[4]
    )
    palladium = the_band_turns_as_a_stretching_rotor.applies(
        4, _PALLADIUM_106[4], _PALLADIUM_106[2], _PALLADIUM_106[4]
    )
    uranium = _URANIUM_238[2], _URANIUM_238[4]
    above = rotor_level(8, uranium[0]) * exact("1.01")
    inside = the_band_turns_as_a_stretching_rotor.applies(8, above, *uranium)
    return (
        not (samarium or palladium)
        and inside
        and not (the_band_turns_as_a_stretching_rotor(8, above, *uranium))
    )


@theorem
def a_heavier_deformed_nucleus_turns_more_slowly():
    """Uranium-238 has nearly twice the moment of inertia of ytterbium-170, as its 2+ level is
    nearly half as high."""
    share = moment_of_inertia(_URANIUM_238[2]) / moment_of_inertia(_YTTERBIUM_170[2])
    return exact("1.8") < share < exact("1.9")
