"""Nuclei that meet: fusion in stars, fission in reactors, and neutrons slowing down."""

# Other programs of the library that this one builds on.
_binding = use("binding")
_calculus = use("calculus")
_constants = use("constants")
_counting = use("counting")

# Boltzmann's constant, which turns a temperature into an energy; the speed of
# light; and Planck's constant over 2 pi.
_boltzmann, _c = _constants.boltzmann, _constants.speed_of_light
_hbar = _constants.reduced_planck

# The table of isotopes, the particles, and the wall that nuclei must tunnel
# through.
_isotopes = use("isotopes")
_particles = use("particles")
_tunnelling = use("alpha_tunnelling")


def energy_freed(before, after):
    """The energy a reaction gives off, or takes in if it is negative.

    Each side is a list of isotopes, neutrons, and other particles, with the same electrons.
    """
    return _binding.energy_released(before, after)


def _nuclei_only(before, after):
    """Every particle on each side is a nucleus, with a mass number and protons."""
    return all(
        "mass_number" in x.properties and "protons" in x.properties for x in (*before, *after)
    )


@law(
    when=_nuclei_only,
    source=(
        "PDG 2025, Tests of Conservation Laws, "
        "https://pdg.lbl.gov/2025/reviews/rpp2025-rev-conservation-laws.pdf §§4 and 6, "
        "charge and baryon number"
    ),
)
def nucleons_are_kept(before, after):
    """Protons and neutrons together are never lost, and nor is charge. Use isotopes only."""
    # Count the mass numbers on each side, and then the protons.
    return all(
        sum(getattr(i, number) for i in before) == sum(getattr(i, number) for i in after)
        for number in ("mass_number", "protons")
    )


def threshold(beam, target, after):
    """The least energy of motion that starts a reaction which takes in energy.

    It is more than the energy taken in, because the products cannot all stand still.
    """
    # The energy the reaction takes in. 0 * missing is zero, with its unit.
    missing = -energy_freed([beam, target], after)
    if not missing > 0 * missing:
        raise ChemError("this reaction gives off energy, so it has no threshold")

    # The beam's momentum must still be carried after, so by relativity the
    # least energy is the energy taken in times the sum of all the masses over
    # twice the target's.
    total = beam.mass + target.mass + sum(x.mass for x in after)
    return missing * total / (2 * target.mass)


def reduced_mass(a, b):
    """The mass that matters when two bodies move about each other."""
    return a.mass * b.mass / (a.mass + b.mass)


def gamow_energy(a, b):
    """The energy scale of the repulsion between two nuclei.

    Nuclei that start far apart tunnel together with a chance near e^-sqrt(this / energy).
    """
    # pi alpha Z1 Z2, where alpha is the fine-structure constant: how strongly
    # the two charges repel.
    strength = pi * _constants.fine_structure * a.protons * b.protons
    return 2 * reduced_mass(a, b) * _c**2 * strength**2


def burning_energy(a, b, temperature):
    """The energy at which most fusion happens in a hot gas (the Gamow peak).

    Few nuclei are much faster than average, and slow ones cannot tunnel. The product of the
    two chances peaks in between.
    """
    # kT, the typical energy of a nucleus in a gas at this temperature. The peak
    # is at (E_G / 4)^(1/3) (kT)^(2/3), where E_G is the Gamow energy.
    heat = _boltzmann * temperature
    return _cube_root(gamow_energy(a, b) / (4 * heat)) * heat


def _cube_root(x):
    """The cube root of x."""
    return exp(log(x) / 3)


def slowing_per_hit(mass_number):
    """How much the logarithm of a neutron's energy falls, on average, with each collision."""
    _counting.no_truth_values(mass_number=mass_number)
    # Hydrogen is the limit of the formula: a proton weighs the same as the
    # neutron, and can take all of its energy in one head-on hit.
    if mass_number == 1:
        return exact(1)
    a = mass_number
    return 1 + exact((a - 1) ** 2) / (2 * a) * log(exact(a - 1) / (a + 1))


def hits_to_slow(mass_number, fast, slow):
    """How many collisions with nuclei of one kind bring a neutron down to a lower energy."""
    _counting.no_truth_values(mass_number=mass_number)
    return log(fast / slow) / slowing_per_hit(mass_number)


def neutrons_after(generations, factor):
    """How many neutrons one neutron becomes, if each gives rise to `factor` others."""
    _counting.no_truth_values(generations=generations)
    return factor**generations


# One megaelectronvolt, and the light nuclei that burn in stars, as
# neutral atoms.
_MEV = quantity("1 MeV")
_proton_atom, _deuterium = _isotopes.isotope(H, 1), _isotopes.isotope(H, 2)
_tritium, _helium_3 = _isotopes.isotope(H, 3), _isotopes.isotope(He, 3)
_helium = _isotopes.isotope(He, 4)

# The temperature at the centre of the Sun: 15.7 million kelvin.
_sun_core = quantity("15.7 MK")


@theorem
def the_sun_frees_26_7_megaelectronvolts_for_each_helium():
    """The steps of the proton-proton chain add up to four hydrogen atoms making one helium.

    The first step is counted with neutral atoms, so it includes the positron finding an
    electron. It and the second each happen twice.
    """
    # Two protons make deuterium; deuterium and a proton make helium-3; two
    # helium-3 make helium-4 and give back two protons.
    first = energy_freed([_proton_atom] * 2, [_deuterium])
    second = energy_freed([_deuterium, _proton_atom], [_helium_3])
    third = energy_freed([_helium_3] * 2, [_helium, _proton_atom, _proton_atom])
    whole = energy_freed([_proton_atom] * 4, [_helium])

    # 26.731 MeV in all, to within 1 keV.
    return agrees(2 * first + 2 * second + third, whole) and abs(
        whole - 26 * _MEV - quantity("731 keV")
    ) < quantity("1 keV")


@theorem
def carbon_helps_hydrogen_burn_and_comes_back():
    """The carbon-nitrogen-oxygen cycle frees the same energy, because it ends where it began."""
    carbon, n13, c13 = (_isotopes.isotope(*x) for x in ((C, 12), (N, 13), (C, 13)))
    n14, o15, n15 = (_isotopes.isotope(*x) for x in ((N, 14), (O, 15), (N, 15)))
    p = _proton_atom

    # Each step catches a proton, or turns a proton into a neutron by beta-plus
    # decay. The last gives back the carbon-12 that the first took in, with a
    # helium-4 besides.
    steps = [
        ([carbon, p], [n13]),
        ([n13], [c13]),
        ([c13, p], [n14]),
        ([n14, p], [o15]),
        ([o15], [n15]),
        ([n15, p], [carbon, _helium]),
    ]
    freed = [energy_freed(*step) for step in steps]
    return all(x > 0 * _MEV for x in freed) and agrees(sum(freed), energy_freed([p] * 4, [_helium]))


@theorem
def three_heliums_just_make_carbon():
    """Beryllium-8 falls apart, so three must meet almost at once. This frees 7.27 MeV."""
    beryllium, carbon = _isotopes.isotope(Be, 8), _isotopes.isotope(C, 12)

    # Beryllium-8 frees energy by splitting into two heliums, so it falls apart.
    falls_apart = energy_freed([beryllium], [_helium] * 2)
    made = energy_freed([_helium] * 3, [carbon])
    return falls_apart > 0 * _MEV and abs(made - quantity("7.275 MeV")) < quantity("0.001 MeV")


@theorem
def the_sun_is_too_cold_to_fuse_without_tunnelling():
    """Protons would need 1 MeV or so to touch, and have about 1 keV. Most fusion is near 6 keV."""
    # The typical energy in the Sun's core, against the electric wall between
    # two protons at 1.7 fm, about where they touch.
    typical = _boltzmann * _sun_core
    touching = _tunnelling.coulomb_barrier(1, 1, quantity("1.7 fm"))
    peak = burning_energy(_proton_atom, _proton_atom, _sun_core)
    return touching > 500 * typical and quantity("5.8 keV") < peak < quantity("6.2 keV")


@theorem
def the_peak_is_where_the_two_chances_balance():
    """At the peak, the slope of the exponent E / kT + sqrt(G / E) is zero."""
    calculus = use("calculus")
    heat = _boltzmann * _sun_core
    scale = gamow_energy(_proton_atom, _proton_atom)
    peak = burning_energy(_proton_atom, _proton_atom, _sun_core)

    def exponent(energy):
        """The product of the two chances is e to minus this."""
        return energy * (1 / heat) + calculus.root(scale / energy)

    # The slope times kT has no unit, so it can be compared with zero.
    return agrees(calculus.slope(exponent, peak) * heat, 0)


@theorem
def a_neutron_has_no_mass_number_so_the_law_leaves_it_out():
    """The law counts nuclei, so a free neutron on a side is refused and not miscounted."""
    nitrogen, oxygen = _isotopes.isotope(N, 14), _isotopes.isotope(O, 17)
    return nucleons_are_kept.applies([_helium, nitrogen], [oxygen, _proton_atom]) and (
        not nucleons_are_kept.applies([_helium, nitrogen], [oxygen, _particles.neutron])
    )


@theorem
def breaking_deuterium_takes_2_2_megaelectronvolts():
    """A photon of this energy can split it into a proton and a neutron."""
    taken = -energy_freed([_deuterium], [_proton_atom, _particles.neutron])
    return abs(taken - quantity("2.2246 MeV")) < quantity("0.0002 MeV")


@theorem
def rutherford_needed_fast_alphas_to_change_nitrogen():
    """The first nucleus changed on purpose, in 1919: alpha + N-14 -> O-17 + p, from 1.53 MeV."""
    nitrogen, oxygen = _isotopes.isotope(N, 14), _isotopes.isotope(O, 17)
    after = [oxygen, _proton_atom]
    least = threshold(_helium, nitrogen, after)
    return nucleons_are_kept([_helium, nitrogen], after) and abs(
        least - quantity("1.533 MeV")
    ) < quantity("0.002 MeV")


@theorem
def water_slows_neutrons_in_18_hits_and_carbon_in_115():
    """From 2 MeV, as in fission, to 0.025 eV, as in a gas at room temperature."""
    fast, slow = 2 * _MEV, quantity("0.025 eV")

    # Hydrogen, with mass number 1, in water; carbon-12 in graphite.
    hydrogen, carbon = (hits_to_slow(a, fast, slow) for a in (1, 12))
    return 18 < hydrogen < 19 and 115 < carbon < 116


@theorem
def a_chain_reaction_turns_on_one_number():
    """Just above 1 it grows without limit, just below it dies out."""
    # Each neutron gives rise to 1% more, or 1% fewer, for 1000 generations.
    up, down = exact("1.01"), exact("0.99")
    return neutrons_after(1000, up) > 20_000 and neutrons_after(1000, down) < exact("0.0001")


# A compound nucleus: a projectile that is caught shares its energy among all the nucleons, and
# the nucleus that forms forgets how it was made (Bohr). It then leaves by any open channel c with
# a chance in proportion to that channel's transmission coefficient T_c, the chance that the
# channel would let the same particle in.


def _transmissions(transmissions):
    """Refuse anything but a list of one or more transmission coefficients."""
    if not isinstance(transmissions, tuple | list) or not transmissions:
        raise ChemError("give the transmission coefficients of the open channels as a list")
    return tuple(transmissions)


def hauser_feshbach(transmissions, entrance, exit):
    """The share of the cross-section from channel `entrance` to channel `exit`, for one total
    spin and parity: T_a T_b / sum of T_c over all open channels (Hauser and Feshbach 1952)."""
    chances = _transmissions(transmissions)
    return chances[entrance] * chances[exit] / sum(chances, exact(0))


def compound_cross_section(wavenumber, spin_weight, transmissions, entrance, exit):
    """The cross-section from channel `entrance` to channel `exit` through a compound nucleus:
    pi / k^2 times the spin weight times `hauser_feshbach`, for a projectile of `wavenumber`."""
    return pi / wavenumber**2 * spin_weight * hauser_feshbach(transmissions, entrance, exit)


def _open_channels(cross_section, wavenumber, spin_weight, transmissions, entrance, exit):
    """The wavenumber and the spin weight are above zero, each transmission coefficient is from
    0 to 1 with at least one above zero, and the entrance and exit are among the channels."""
    return (
        isinstance(transmissions, tuple | list)
        and len(transmissions) > 0
        and all(0 <= chance <= 1 for chance in transmissions)
        and any(chance > 0 for chance in transmissions)
        and wavenumber > quantity("0 m^-1")
        and spin_weight > 0
        and entrance in range(len(transmissions))
        and exit in range(len(transmissions))
    )


@law(
    when=_open_channels,
    source=(
        "Hauser and Feshbach, The inelastic scattering of neutrons, Phys. Rev. 87, 366 (1952), "
        "doi:10.1103/PhysRev.87.366; in the form of Carlson et al., Theoretical descriptions of "
        "compound-nuclear reactions, eqs. 1 to 3, arXiv:1403.0923"
    ),
)
def the_compound_nucleus_forgets_how_it_was_made(
    cross_section, wavenumber, spin_weight, transmissions, entrance, exit
):
    """The cross-section from one channel to another through a compound nucleus, for one total
    spin and parity, agrees with `compound_cross_section`: the chance of forming it times the
    share of the exit among all open channels.

    Approximate: it is an average over many overlapping or closely spaced resonances. It leaves
    out how the widths of the channels fluctuate together, which raises the elastic channel and
    lowers the others most when few channels are open, and it leaves out direct reactions that
    skip the compound nucleus.
    """
    expected = compound_cross_section(wavenumber, spin_weight, transmissions, entrance, exit)
    return agrees(cross_section, expected)


_channels = (exact("0.9"), exact("0.5"), exact("0.1"))
_k = quantity("1 fm^-1")


@theorem
def every_nucleus_that_forms_leaves_by_some_channel():
    """Summed over every exit, the compound cross-section from a channel is the cross-section to
    form the compound nucleus, pi / k^2 times its transmission coefficient: none is lost."""
    for entrance, chance in enumerate(_channels):
        total = sum(
            (compound_cross_section(_k, 1, _channels, entrance, b) for b in range(3)),
            0 * _k**-2,
        )
        if not agrees(total, pi / _k**2 * chance):
            return False
    return True


@theorem
def a_reaction_and_its_reverse_have_the_same_share():
    """The share from channel a to b is the share from b to a, as the reverse reaction needs."""
    return all(
        hauser_feshbach(_channels, a, b) == hauser_feshbach(_channels, b, a)
        for a in range(3)
        for b in range(3)
    )


@theorem
def how_it_leaves_does_not_depend_on_how_it_came():
    """The ratio of the cross-sections to two exits is the ratio of their transmission
    coefficients, whichever channel formed the compound nucleus: Bohr's independence."""
    return all(
        hauser_feshbach(_channels, a, 1) / hauser_feshbach(_channels, a, 2)
        == _channels[1] / _channels[2]
        for a in range(3)
    )


@theorem
def with_one_open_channel_every_capture_comes_back_out():
    """With a single open channel, fully open, all that the nucleus catches it sends back the
    same way: pi / k^2 of elastic scattering through the compound nucleus. A channel that lets
    in more than everything is refused."""
    law = the_compound_nucleus_forgets_how_it_was_made
    elastic = pi / _k**2
    return (
        law(elastic, _k, 1, [1], 0, 0)
        and not law(elastic / 2, _k, 1, [1], 0, 0)
        and not law.applies(elastic, _k, 1, [exact("1.2")], 0, 0)
    )


# How many levels the compound nucleus has to choose among. A nucleus heated to an excitation
# E* is a Fermi gas: with single-particle levels evenly spaced near the Fermi energy, its entropy
# is S = 2 sqrt(a E*) = 2 a T, with E* = a T^2, and the density of its levels is
# rho = e^S / (sqrt 48 E*) (Bethe), where a = pi^2 g / 6 is the level-density parameter,
# about A / 8 per MeV.
_CHARITY = (
    "Charity and Sobotka, Continuum corrections to the level density, Phys. Rev. C 71, 024310 "
    "(2005), doi:10.1103/PhysRevC.71.024310, arXiv:nucl-th/0405041, section II, the Bethe "
    "or Fermi-gas expression"
)


def _gas(excitation, parameter):
    """Refuse an excitation that is not an energy above zero, or a parameter not one over one."""

    def kind(value, unit):
        return isinstance(value, Quantity) and value.dimension == quantity(unit).dimension

    if not (kind(excitation, "1 MeV") and excitation > quantity("0 MeV")):
        raise ChemError(f"the excitation must be an energy above zero: it is {excitation!r}")
    if not (kind(parameter, "1 MeV^-1") and parameter > quantity("0 MeV^-1")):
        raise ChemError(f"the level-density parameter must be above zero per MeV: {parameter!r}")


def nuclear_entropy(excitation, parameter):
    """S = 2 sqrt(a E*): the entropy of a nucleus heated to E*, a Fermi gas."""
    _gas(excitation, parameter)
    return 2 * sqrt(parameter * excitation)


def nuclear_temperature(excitation, parameter):
    """T = sqrt(E* / a): the temperature of the heated nucleus, so that E* = a T^2."""
    _gas(excitation, parameter)
    return sqrt(excitation / parameter)


def level_density(excitation, parameter):
    """rho = e^(2 sqrt(a E*)) / (sqrt 48 E*): levels per unit of energy at an excitation E*."""
    return exp(nuclear_entropy(excitation, parameter)) / (sqrt(48) * excitation)


def _a_hot_fermi_gas(density, excitation, parameter):
    """An excitation above zero and a parameter above zero per MeV, with a E* at least 25, an
    entropy of 10 or more: hot enough that levels crowd, and above the shell effects of the
    lowest levels."""
    try:
        _gas(excitation, parameter)
    except ChemError:
        return False
    return parameter * excitation >= 25


@law(when=_a_hot_fermi_gas, source=_CHARITY)
def bethe_level_density(density, excitation, parameter):
    """The levels of a heated nucleus crowd as e^(2 sqrt(a E*)) / (sqrt 48 E*).

    Approximate: it takes the single-particle levels as evenly spaced within a few T of the
    Fermi energy, counts levels of every spin together, and leaves out pairing and the shell
    corrections that move a at low excitation, and the shrinking of a at high excitation.
    """
    return agrees(density, level_density(excitation, parameter))


@theorem
def the_slope_of_the_entropy_is_one_over_the_temperature():
    """dS/dE* = sqrt(a / E*) = 1 / T, and S = 2 a T: the Fermi gas is a heated body. (The source
    writes S = a T^2, which has the units of an energy; E* = a T^2 is meant.)"""
    a, energy = quantity("12 MeV^-1"), quantity("8 MeV")
    # The entropy 2 sqrt(a E*) as a series in E* around 8, in MeV.
    slope = _calculus.slope(lambda e: 2 * _calculus.root(12 * e), 8)
    t = nuclear_temperature(energy, a)
    return (
        agrees(slope / quantity("1 MeV"), 1 / t)
        and agrees(nuclear_entropy(energy, a), 2 * a * t)
        and agrees(energy, a * t**2)
    )


@theorem
def levels_near_the_neutron_binding_are_electronvolts_apart():
    """For A = 100, a = 12.5 per MeV, at the 8 MeV a captured neutron brings: S = 20, and the
    levels are 1 / rho, about 0.11 eV apart, the spacing of slow-neutron resonances. At 4 MeV
    they are over a hundred times sparser, and below a E* of 25 the law does not apply."""
    a = quantity("12.5 MeV^-1")
    high, low = quantity("8 MeV"), quantity("4 MeV")
    spacing = 1 / level_density(high, a)
    return (
        agrees(nuclear_entropy(high, a), 20)
        and quantity("0.1 eV") < spacing < quantity("0.12 eV")
        and level_density(high, a) > 100 * level_density(low, a)
        and bethe_level_density(level_density(high, a), high, a)
        and not bethe_level_density.applies(level_density(low, a), quantity("1 MeV"), a)
    )
