"""Giants: how a star that ran out of hydrogen burns helium, and what it leaves behind.

When the hydrogen in the middle of a star is gone, the ashes, helium, shrink and heat. A shell of
hydrogen outside them keeps burning, and the star swells into a giant. The helium in the middle
squeezes until it can burn too, but only three helium nuclei at once make carbon. This program has
three parts, and says for each what is worked out here and what is read from detailed models.

Worked out here, from the masses of nuclei and the laws of heat and quantum gases:

- the triple-alpha rate. Two helium nuclei make beryllium-8, which falls apart again almost at
  once. A third one finds it in a short time, and joins into an excited state of carbon-12 (the
  Hoyle state), which now and then sends out light and stays carbon. The rate is that of a balance,
  with the temperature of the gas deciding how many beryllium and Hoyle nuclei there are at any
  time (Saha), times how often the Hoyle state emits light. It grows as T^41 at 100 million kelvin.
- why a helium core flashes. At the density of a red giant core, electrons are packed so tightly
  that they push back, whatever the heat, so a core that heats does not expand and cool.
- how hot a core can get by squeezing before electrons stop it, which grows as mass^(4/3).

Read, since they need the whole star and not a few laws: from detailed models of stars, the mass of
the core at which helium lights (0.48 to 0.50 suns), how bright the star is by then, and how bright
it is while it burns helium in the middle (the horizontal branch); from white dwarfs in clusters,
the white dwarf that each star leaves; and from supernovae, the least star that makes one.

Each number that is read has its source named beside it. A number that is read is never used to
find a number that is worked out.

Left out: what happens during the flash, and the shells that flash later (AGB), burning of carbon
and oxygen, loss of mass, stars with less than 0.9 suns, and rotation. The rate leaves out how the
charges of the gas screen the nuclei, which moves the core at the flash by 0.02 suns when models
leave it out (Serenelli and others), and the part of the rate that does not go through the Hoyle
state, which matters at low heat (Suda and others). Models differ in both.
"""

from totum.units import middle

_binding = use("binding")
_compact = use("compact_stars")
_constants = use("constants")
_c, _k = _constants.speed_of_light, _constants.boltzmann
_hbar, _dalton = _constants.reduced_planck, _constants.dalton
_interiors = use("star_interiors")
_isotopes = use("isotopes")
_nuclear = use("nuclear_reactions")
_particles = use("particles")
_neutron_stars = use("neutron_stars")
_stars = use("stars")
_electron = _particles.electron
_expansion = use("expansion")
_solar = _stars.solar_mass

_helium = _isotopes.isotope(He, 4)
_beryllium = _isotopes.isotope(Be, 8)
_carbon = _isotopes.isotope(C, 12)

# Where the numbers that were read come from.
_ERIKSEN = "Eriksen et al., Phys. Rev. C 102, 024320 (2020), arXiv:2007.15374"
_KIBEDI = "Kibedi et al., Phys. Rev. Lett. 125, 182701 (2020)"
_DELLAQUILA = "Dell'Aquila et al., arXiv:2401.18026 (2024)"
_SUDA = "Suda, Hirschi, and Fujimoto, ApJ 741, 61 (2011), arXiv:1107.4984"
_SERENELLI = "Serenelli et al., A&A 606, A33 (2017), arXiv:1706.09910"
_WEISS = "Weiss et al., A&A 441, 1129 (2005), arXiv:astro-ph/0503408"
_FREEDMAN = "Freedman et al., ApJ 891, 57 (2020), arXiv:2002.01550"
_CUMMINGS = "Cummings et al., ApJ 866, 21 (2018), arXiv:1809.01673"
_SMARTT = "Smartt, Annu. Rev. Astron. Astrophys. 47, 63 (2009), arXiv:0908.0700"

# The Hoyle state of carbon-12, a 0+ level, as given in all of those papers: 7.654 MeV above the
# ground state. Four digits are given, and the last is
# good to 0.5 keV, so the 17 makes the bound (three times it) 0.5 keV.
hoyle_level = measured("7654.00(17) keV", _ERIKSEN)

# How strongly the Hoyle state sends out light, in meV, which is the only way that it makes carbon
# that lasts. It cannot be measured directly: it is a product of three measured numbers. The first
# is the one adopted in reviews (Freer and Fynbo, 2014, and NACRE) and the second what Eriksen and
# others made of one more precise number. The third is another group's different result.
adopted_width = measured("3.7(4) meV", _ERIKSEN)
eriksen_width = measured("3.28(20) meV", _ERIKSEN)
kibedi_width = measured("5.1(6) meV", _KIBEDI)


def reaction_energy():
    """The energy that three helium nuclei free when they make carbon-12."""
    return _nuclear.energy_freed([_helium] * 3, [_carbon])


def beryllium_gap():
    """How far the energy of beryllium-8 is above that of two helium nuclei, which is its decay."""
    return -_nuclear.energy_freed([_helium] * 2, [_beryllium])


def hoyle_gap():
    """How far the Hoyle state is above three helium nuclei at rest.

    It is the hump that the gas has to climb. The others are the masses of the nuclei, taken from
    `isotopes`, which are known far better than the level itself.
    """
    return hoyle_level - reaction_energy()


def carbon_made(helium_density, temperature, width=adopted_width):
    """How many carbon-12 nuclei the gas makes in each volume and each second.

    `helium_density` counts helium nuclei in each cubic metre, and `width` is the Hoyle state's
    radiative width.

    In a hot gas the helium nuclei, the short-lived beryllium, and the Hoyle state of carbon turn
    into one another, so quickly that their numbers are the ones of a balance (Saha), each step
    with its own wave length. Of the Hoyle nuclei, a share Gamma_rad / hbar sends out light every
    second and so is carbon for good. All other Hoyle nuclei break up into helium again, which
    is nearly all of them (more than 99.9%). So the width of the break-up and the width in total
    cancel to within 0.1%.

    The three nuclei have no spin, and the two levels weigh two and three times as much as helium,
    up to 0.01% of their mass.
    """
    heat = _k * temperature
    # The wave length of a helium nucleus, squared: 2 pi hbar^2 / (m k T).
    wave = 2 * pi * _hbar**2 / (_helium.mass * heat)

    # Beryllium: (2 m_He / m_He^2)^(3/2) = 2^(3/2) per wave volume. The Hoyle state on top of it:
    # (3/2)^(3/2). Together 3^(3/2) wave^3 per helium cubed.
    hoyle = 3 * sqrt(3) * helium_density**3 * wave**3 * exp(-hoyle_gap() / heat)
    return hoyle * width / _hbar


def power_per_mass(density, temperature, helium=1, width=adopted_width):
    """The power that burning helium gives off, for each kilogram of gas.

    `helium` is the share of the mass that is helium.
    """
    nuclei = density * helium / _helium.mass
    return carbon_made(nuclei, temperature, width) * reaction_energy() / density


def steepness(temperature):
    """The power of the temperature with which the rate grows.

    The rate is T^-3 times exp(-E / kT), so the power is E / kT - 3, with E from `hoyle_gap`.
    """
    return hoyle_gap() / (_k * temperature) - 3


def electrons_per_volume(density, nucleons_per_electron=2):
    """How many electrons there are in each cubic metre of helium, carbon, or oxygen."""
    return density / (nucleons_per_electron * _dalton)


def fermi_speed(density, nucleons_per_electron=2):
    """The momentum of the fastest electron in cold gas, in units of m c (as in `compact_stars`)."""
    # The same number as `compact_stars.crowding`: n = (x m c / hbar)^3 / (3 pi^2).
    cubed = 3 * pi**2 * electrons_per_volume(density, nucleons_per_electron)
    return exp(log(cubed * (_hbar / (_electron.mass * _c)) ** 3) / 3)


def fermi_temperature(density, nucleons_per_electron=2):
    """The heat at which gas would have as much energy as its fastest electron has when cold."""
    speed = fermi_speed(density, nucleons_per_electron)
    return (sqrt(1 + speed**2) - 1) * _electron.mass * _c**2 / _k


def degenerate_pressure(density, nucleons_per_electron=2):
    """The push of the electrons of this cold gas, from `compact_stars`."""
    return _compact.pressure(fermi_speed(density, nucleons_per_electron), _electron.mass)


def thermal_pressure(density, temperature, nucleons_per_electron=2):
    """The push that the heat of gas of helium alone would add if it were an ideal gas.

    Ions and electrons add n k T each. Helium has one ion for four daltons.
    """
    ions = density / (2 * nucleons_per_electron * _dalton)
    return (ions + electrons_per_volume(density, nucleons_per_electron)) * _k * temperature


def heat_for_each_kilogram(density, temperature, nucleons_per_electron=2):
    """The heat that raises one kilogram of helium gas by one kelvin, ions and electrons together.

    An ion takes 3/2 k. Of the electrons only those within kT of the top can take heat, so each
    takes pi^2 k (kT) E / (p c)^2, where E is the energy and p the momentum of the fastest one.
    """
    speed = fermi_speed(density, nucleons_per_electron)
    top = _electron.mass * _c**2 * sqrt(1 + speed**2)
    each = pi**2 * _k * _k * temperature * top / (speed * _electron.mass * _c**2) ** 2
    ions = density / (2 * nucleons_per_electron * _dalton)
    return (
        3 * _k / 2 * ions + each * electrons_per_volume(density, nucleons_per_electron)
    ) / density


def heating_time(density, temperature, helium=1, width=adopted_width):
    """How long burning helium takes to gain as much heat as it holds, at a constant volume.

    It is the heat that the gas holds over the power it gains, and an estimate: the bounds of the
    width and of the level are left out, and so is the rise of the heat of electrons with heat. It
    does not count the neutrinos and heat flowing away that keep a real core below it, so it is
    the time to run away if nothing cools.
    """
    gain = middle(power_per_mass(density, temperature, helium, width))
    return middle(heat_for_each_kilogram(density, temperature)) * temperature / gain


def hottest_squeeze(mass_):
    """The heat in the middle of a star of helium when the electrons stop it shrinking .

    A star of helium only contracts and heats. Let it be a ball of index 3, as in `star_interiors`,
    that squeezes itself: its middle has a heat T that is proportional to M / R, and a density
    that is
    proportional to M / R^3. The electrons are done squeezing when kT is as large as the energy
    of the fastest one, which grows as density^(2/3), that is as 1 / R^2. Shrinking beyond that
    no longer heats. Solving it, the largest heat in the middle is proportional to mass^(4/3).

    `kT = E_F` stands for where the gas turns from heat-driven to degenerate. Another factor of
    1 to 2 in that would move the heat by the same factor, and the mass that reaches a given
    heat by that factor to the power 3/4. Electrons are taken as slow, which holds when the answer
    is
    cooler than 500 million kelvin.
    """
    if not mass_ > 0 * mass_:
        raise ChemError("a star needs a mass above zero")
    particle = _interiors.particle_mass(0, 1)

    # A star of one solar radius, only to know how the middle scales with the radius.
    radius = _stars.sun.radius
    heat = _interiors.central_temperature(3, mass_, radius, particle)
    dense = _interiors.central_density(3, mass_, radius)

    # The slow Fermi energy of electrons at that density: m c^2 x^2 / 2, which goes as 1 / R^2.
    cold = _electron.mass * _c**2 * fermi_speed(dense) ** 2 / 2

    # Heat ~ 1 / R and Fermi energy ~ 1 / R^2: they meet when 1 / R is k T / E_F more than now.
    shrink = _k * heat / cold
    return thing(
        "the hottest squeeze",
        temperature=heat * shrink,
        density=dense * shrink**3,
        radius=radius / shrink,
    )


def heaviest_before_heat(temperature):
    """The mass of helium that has `hottest_squeeze` reach this heat (it grows as mass^(4/3))."""
    one = hottest_squeeze(_solar).temperature
    return _solar * exp(log(temperature / one) * exact("3/4"))


def runaway_time(density, temperature, helium=1, width=adopted_width):
    """How long until helium that burns and cannot cool has run away, at a constant volume.

    If the power grows as T^v, and the gas holds the same heat at every temperature, then the heat
    grows without end after `heating_time` over (v - 1). Pressure that does not rise with the heat,
    as in `degenerate_pressure`, is what holds the volume.
    """
    return heating_time(density, temperature, helium, width) / (middle(steepness(temperature)) - 1)


def lightest_to_ignite(time):
    """The lightest star of helium for which the hottest squeeze runs away within this time.

    It is found by halving the range of mass 40 times. The time to run away falls from
    one mass to the next heavier one without a break, as `hottest_squeeze` rises with the mass.
    """
    low, high = exact("1/5") * _solar, 2 * _solar
    for _ in range(40):
        mass_ = (low + high) / 2
        squeeze = hottest_squeeze(mass_)
        long = middle(runaway_time(squeeze.density, squeeze.temperature)) > middle(time)
        low, high = (mass_, high) if long else (low, mass_)
    return (low + high) / 2


# The helium cores of models of red giants at the moment that helium lights, in suns. They differ
# in the mass of the star, in metals, and in the nuclear rates and equations that the models use.
flash_core_masses = {
    "0.8 suns, Z = 0.0001, Weiss": exact("0.4990"),
    "1 sun, Z = 0.0001, Serenelli": exact("0.494"),
    "1 sun, Z = 0.004, Serenelli": exact("0.482"),
    "1 sun, no metals, Weiss": exact("0.4784"),
}

# Every model of Serenelli's table 2 that gives a mass of the helium core: its metals, its mass
# in suns, the mass of its core in suns, and the logarithm of its luminosity, in suns, at the tip.
tip_models = [
    (exact("0.0001"), exact("0.80"), exact("0.500"), exact("3.250")),
    (exact("0.0001"), exact("0.90"), exact("0.498"), exact("3.237")),
    (exact("0.0001"), exact("1.00"), exact("0.494"), exact("3.217")),
    (exact("0.0010"), exact("0.80"), exact("0.419"), exact("3.336")),
    (exact("0.0010"), exact("0.90"), exact("0.488"), exact("3.327")),
    (exact("0.0010"), exact("1.00"), exact("0.485"), exact("3.316")),
    (exact("0.0040"), exact("0.85"), exact("0.485"), exact("3.390")),
    (exact("0.0040"), exact("0.95"), exact("0.483"), exact("3.385")),
    (exact("0.0040"), exact("1.00"), exact("0.482"), exact("3.382")),
]
"""Serenelli et al. (2017), table 2. Every number is rounded to the digits given."""

# The luminosity of the tip grows with the 6th power of the core mass (Serenelli et al., 2017).
core_power = 6


def tip_log_luminosity(core, anchor_core, anchor_log_luminosity):
    """The logarithm to base ten of the luminosity at the tip, in suns, from the core mass.

    The mass of the core sets the temperature of the shell of hydrogen around it, and that sets
    its power, but the number that gets from one to the other, `core_power`, is read from models, as
    is the luminosity at the anchor. Only a small change of the core mass is covered, and the same
    metals at both.
    """
    return anchor_log_luminosity + core_power * log(core / anchor_core) / log(10)


def tip_power_range(heavy, light):
    """The least and the most the power of the core mass can be, from two rows of `tip_models`.

    Both numbers of a row are rounded to the digits given, so each is good to half the last digit.
    """
    half = exact("0.0005")
    drop = (heavy[3] - light[3]) - 2 * half, (heavy[3] - light[3]) + 2 * half
    grow = (
        log((heavy[2] - half) / (light[2] + half)) / log(10),
        log((heavy[2] + half) / (light[2] - half)) / log(10),
    )
    return middle(drop[0] / grow[1]), middle(drop[1] / grow[0])


def serenelli_tip_magnitude(colour):
    """The I band magnitude of the tip for stars between V - I of 1.4 and 2.4 (Serenelli et al.).

    The model fits it with a parabola from colours and bolometric corrections that were read from
    tables of atmospheres, and so does not follow from the luminosity alone here.
    """
    if not exact("1.4") <= colour < exact("2.4"):
        raise ChemError(f"the fit covers V - I from 1.4 up to 2.4, not {colour}")
    shift = colour - exact("1.4")
    return exact("-4.090") + exact("0.017") * shift + exact("0.036") * shift**2


# The measured tip, in magnitudes of the I band (Freedman et al., 2020), found from the distance
# of the Large Magellanic Cloud, from eclipsing stars, and so by no model of a star: 14.595 - 18.477
# - 0.165 = -4.047, with 0.022 from the sample and 0.039 from everything else, taken as independent.
measured_tip_magnitude = exact("-4.047")
measured_tip_error = sqrt(exact("0.022") ** 2 + exact("0.039") ** 2)

# Zero-age horizontal branch of Weiss et al. (2005), table 1, for 0.8 suns and Z = 0.0001: the
# logarithm of the luminosity in suns, for three choices of the rates of 14N(p, gamma) and 3 alpha.
horizontal_branch_log_luminosities = [exact("1.744"), exact("1.715"), exact("1.722")]
# Their tip, for the same three models.
tip_log_luminosities = [exact("3.285"), exact("3.237"), exact("3.246")]


def energy_for_each_kilogram_of_helium():
    """What a kilogram of helium frees when it becomes carbon."""
    return reaction_energy() / (3 * _helium.mass)


def energy_for_each_kilogram_of_hydrogen():
    """What a kilogram of hydrogen frees when it becomes helium, from `stars`."""
    return _stars.fusion_energy() / (4 * _isotopes.isotope(H, 1).mass)


# The white dwarf that a star leaves behind, from its mass at birth (Cummings et al., 2018).
# Each piece is a line: where it starts, where it ends, and then its slope and its value at 0.
_white_dwarf_pieces = [
    (exact("0.83"), exact("2.85"), exact("0.080"), exact("0.489")),
    (exact("2.85"), exact("3.60"), exact("0.187"), exact("0.184")),
    (exact("3.60"), exact("7.20"), exact("0.107"), exact("0.471")),
]
white_dwarf_scatter = exact("0.06")
"""The scatter of white dwarfs around the line, in suns (Cummings et al., 2018)."""


def white_dwarf_mass(initial):
    """The mass in suns of the white dwarf that a star of this mass in suns leaves behind.

    It is the line that Cummings and others fitted to 80 white dwarfs of clusters, and Sirius B,
    for the models called MIST. The mass at birth of each was read from the age of its cluster.
    Lighter stars are not old enough to have died, and heavier ones may end otherwise.
    """
    initial = exact(initial)
    for start, end, slope, zero in _white_dwarf_pieces:
        if start <= initial <= end:
            return slope * initial + zero
    raise ChemError(
        f"the white dwarfs were measured for stars of 0.83 up to 7.2 suns, not {initial}"
    )


def fate(initial):
    """What is left of a star of this mass in suns: a white dwarf, a neutron star, or a hole.

    Under 0.83 suns no star has died yet. Above 7.2 the white dwarfs were not measured, and
    stars that make a supernova start at 8 +- 1 suns (Smartt, 2009). Between them it is not known.
    A core that collapses ends as a neutron star or a black hole, but which depends on more than
    the
    mass, and is not decided here.
    """
    initial = exact(initial)
    if not initial >= exact("0.83"):
        raise ChemError(f"{initial} suns is too light to have died, and it is not covered here")
    if initial <= exact("7.2"):
        return "white dwarf"
    if initial < 9:
        return "white dwarf or neutron star (the least mass for a supernova is 8 +- 1 suns)"
    return "neutron star or black hole"


@theorem
def three_heliums_make_carbon_and_free_7_27_megaelectronvolts():
    """The masses of helium-4 and carbon-12 give 7.2747 MeV, and Suda and others use 7.274."""
    return abs(reaction_energy() - quantity("7.274 MeV")) < quantity("0.001 MeV")


@theorem
def beryllium_8_weighs_92_kiloelectronvolts_more_than_two_heliums():
    """So it falls apart again at once. Its life, about 8e-17 s, is long enough for a third
    helium to hit it in a gas that is dense and hot enough.

    The article on the triple-alpha process of Wikipedia gives -0.0921 MeV for the step, and
    that life, and names no source for them.
    """
    return abs(middle(beryllium_gap()) - quantity("0.0921 MeV")) < quantity("0.0005 MeV")


@theorem
def the_hoyle_state_is_380_kiloelectronvolts_above_three_heliums():
    """Its level is 7.654 MeV and three heliums at rest are 7.275 MeV, so the hump is 379 keV.

    Eriksen and others write E_3alpha = 0.38 MeV, which this agrees with. The hump is what the
    heat has to climb, and it sets the rate: exp(-379 keV / kT) at 100 million kelvin is
    exp(-44). The
    fit of the rate below has 44.027. It differs by the 0.06 that half a keV of the level gives.
    """
    heat = _k * quantity("1e8 K")
    return abs(hoyle_gap() - quantity("0.38 MeV")) < quantity("0.005 MeV") and (
        abs(middle(hoyle_gap() / heat) - exact("44.027")) < exact("0.06")
    )


@theorem
def helium_burns_as_a_fit_of_the_rate_says_within_the_error_of_the_width():
    """From the balance of beryllium and Hoyle nuclei alone, the power is that of a fit.

    The fit is q = 5.09e11 rho^2 Y^3 T8^-3 exp(-44.027 / T8) erg per gram and second, with rho in
    grams per cubic centimetre and T8 the heat in 100 million kelvin (Zingale's notes on
    computational astrophysics, which name no source for it). It is no measurement, and was made
    another way. The two may differ by one error of the width, 3.7(4) meV: 11%, since the rate is
    proportional to the width. They are compared at three heats, and with half of the gas helium.
    """
    allowed = middle(adopted_width.error / adopted_width.value) / 3
    density = exact(100000) * quantity("1 g/cm^3")
    found = []
    for kelvin in ("8e7", "1e8", "1.5e8"):
        heat = quantity(f"{kelvin} K")
        t8 = middle(heat / quantity("1e8 K"))
        for helium in (exact(1), exact("1/2")):
            ours = middle(power_per_mass(density, heat, helium)) / quantity("1e-4 J/kg/s")
            fit = (
                exact("5.09e11")
                * 100000**2
                * helium**3
                / t8**3
                * middle(exp(-exact("44.027") / t8))
            )
            found.append(abs(ours / fit - 1) < allowed)
    return all(found)


@theorem
def the_rate_grows_as_the_41st_power_of_the_heat_at_100_million_kelvin():
    """The power of T is E / kT - 3, which is 41.0: the 'about T^40' that stars are said to have.

    The 3 comes from the waves of the helium nuclei. The same number is found from the rate
    itself, by raising the heat by 0.1%.
    """
    heat = quantity("1e8 K")
    density = exact(10) ** 34 * quantity("1 m^-3")
    two = [middle(carbon_made(density, t)) for t in (heat, heat * exact("1.001"))]
    found = middle(log(two[1] / two[0]) / log(exact("1.001")))
    return abs(middle(steepness(heat)) - exact("41.0")) < exact("0.1") and (
        abs(found - middle(steepness(heat))) < exact("0.1")
    )


@theorem
def one_percent_more_heat_gives_half_as_much_burning_again():
    """1.01 to the power 41 is 1.50."""
    heat = quantity("1e8 K")
    density = exact(10) ** 34 * quantity("1 m^-3")
    more = middle(carbon_made(density, heat * exact("1.01")) / carbon_made(density, heat))
    return exact("1.45") < more < exact("1.55")


@theorem
def the_width_of_the_hoyle_state_is_not_settled():
    """The width that gives carbon was measured as 3.28(20) meV and as 5.1(6) meV.

    They differ by 1.8 meV, which is more than twice what their errors allow, so they are not
    two readings of one number. The rate is proportional to the width, so it is a factor 1.55
    apart, and the review value, 3.7(4), lies between them. A newer count of the branching, which
    is 4.2(6)e-4 of the decays (Dell'Aquila et al., 2024), is as in earlier adopted values and
    does not favour the larger one. This program uses 3.7(4).
    """
    gap = middle(kibedi_width - eriksen_width).value
    spread = sqrt((kibedi_width.error / 3) ** 2 + (eriksen_width.error / 3) ** 2)
    ratio = middle(kibedi_width / eriksen_width)
    return gap > 2 * spread and exact("1.5") < ratio < exact("1.6")


@theorem
def electrons_push_in_a_giants_core_whatever_the_heat():
    """At the density and heat where a model of a giant lights helium, the push is from electrons.

    Suda and others give 10^5.46 grams per cubic centimetre and 10^7.94 kelvin for the shell where
    a model of 1 sun lights helium. There the fastest electron has 0.53 times its mass times the
    speed of light, and the heat of the gas is a ninth of that which the electrons have when cold.
    The push of the electrons is larger than that of the heat of the ions and electrons, so heating
    the gas adds little to the push, and it does not expand or cool.
    """
    density = exact(288403) * quantity("1 g/cm^3")
    heat = quantity("8.7e7 K")
    speed = middle(fermi_speed(density))
    same = _compact.crowding(speed, _electron.mass)
    return (
        abs(middle(same / electrons_per_volume(density)) - 1) < exact("1e-6")
        and middle(heat / fermi_temperature(density)) < exact("1/5")
        and degenerate_pressure(density) > thermal_pressure(density, heat)
    )


@theorem
def less_than_half_of_the_push_in_a_core_depends_on_the_heat():
    """The most that the pressure can rise with the heat is the share that comes from the heat.

    That is, at most, the share of an ideal gas, which is less than half of the whole. For the
    Sun it is all of it, so a hotter Sun swells, and cools: this core does not.
    """
    density = exact(288403) * quantity("1 g/cm^3")
    heat = quantity("8.7e7 K")
    share = thermal_pressure(density, heat) / (
        degenerate_pressure(density) + thermal_pressure(density, heat)
    )
    return middle(share) < exact("1/2")


@theorem
def a_core_that_cannot_cool_runs_away_in_under_a_million_years():
    """There the helium would gain as much heat as it holds in 20 million years, and run away in
    0.5 million.

    The first is the heat that it holds over the power that it gains. The second is the time until
    the heat grows without end, if nothing cools it and its volume does not change. Neutrinos, and
    heat that flows out, slow that down for a while. So this shows that a core must run away, and
    not how long it takes.
    """
    density = exact(288403) * quantity("1 g/cm^3")
    heat = quantity("8.7e7 K")
    return (
        quantity("1e7 yr") < heating_time(density, heat) < quantity("5e7 yr")
        and quantity("3e5 yr") < runaway_time(density, heat) < quantity("1e6 yr")
        and runaway_time(density, quantity("1.1e8 K")) < runaway_time(density, heat) / 10
    )


@theorem
def the_hottest_squeeze_grows_as_the_mass_to_the_4_3():
    """Twice the mass gives 2^(4/3) times the heat, exactly, as it follows from the scalings."""
    one = hottest_squeeze(_solar / 4).temperature
    two = hottest_squeeze(_solar / 2).temperature
    return abs(middle(two / one) - middle(exp(exact("4/3") * log(2)))) < exact("1e-9")


@theorem
def a_star_of_0_4_suns_is_as_hot_as_the_models_before_helium_lights():
    """Suda and others find that the middle of a model reaches 10^7.80 K before it cools there.

    This gets 5.96e7 K, which is 94% of that, from squeezing alone. The two are compared to a
    factor of 2, since where gas turns degenerate is no sharp line: kT = E_F can as well be
    kT = 2 E_F, and the heat moves by the same factor.
    """
    models = middle(exp(exact("7.80") * log(10)))
    found = middle(hottest_squeeze(exact("0.404") * _solar).temperature / quantity("1 K"))
    return models / 2 < found < models * 2 and abs(found / models - 1) < exact("0.1")


@theorem
def the_gas_is_slow_where_squeezing_stops():
    """The squeeze is worked out for slow electrons, which holds if they move at less than a half
    of the speed of light times their mass, up to a helium core of 0.7 suns.
    """
    middle_ = hottest_squeeze(exact("0.7") * _solar)
    return fermi_speed(middle_.density) < exact("1/2")


@theorem
def a_star_of_helium_lighter_than_half_a_sun_cannot_light_it_within_the_age_of_the_universe():
    """From squeezing alone, the lightest to run away within the age of the universe is 0.52 suns.

    The time to run away falls so steeply with the mass that a thousand times more or less than
    the age of the universe (`expansion`) moves it between 0.47 and 0.58, and no further. The
    detailed models light helium at 0.48 to 0.50 suns, which is 6% below this. The squeeze does
    not count the heat from the shell of burning hydrogen around the core, which a real core
    also gets, so it is expected to be a little above them. This says why a helium core that is
    lighter does not flash: squeezing cannot heat it enough to run away in the age of the
    universe. Stars lighter than 0.9 suns are left out here.
    """
    now = _expansion.age()
    least = lightest_to_ignite(now)
    earlier, later = lightest_to_ignite(now / 1000), lightest_to_ignite(now * 1000)
    models = sum(flash_core_masses.values()) / len(flash_core_masses)
    return (
        exact("0.5") * _solar < least < exact("0.55") * _solar
        and exact("0.45") * _solar < later < least < earlier < exact("0.6") * _solar
        and exact("1") < middle(least / _solar) / models < exact("1.15")
    )


@theorem
def models_light_helium_in_a_core_of_about_half_a_sun():
    """Every model that gives it has 0.478 to 0.499 suns of helium at the flash.

    They differ in mass, metals, nuclear rates, and equations, and Serenelli and others find that
    two codes with the same input agree to 0.005. The line of one table that gives 0.419 for a
    star of 0.8 suns and Z = 0.001 is left out of the list. It has more light than its neighbour of
    0.9 suns, which has the heavier core, which no other line does, so 0.419 is likely a misprint.
    """
    masses = list(flash_core_masses.values())
    odd = tip_models[3]
    neighbour = tip_models[4]
    return (
        exact("0.47") < min(masses)
        and max(masses) < exact("0.5")
        and odd[3] > neighbour[3]
        and odd[2] < neighbour[2]
    )


@theorem
def the_tip_grows_as_the_sixth_power_of_the_core_in_models_of_few_metals():
    """For Z = 0.0001 and 0.001 the table of Serenelli and others allows the power of 6.

    The power of the core mass is found from the rows with the most and the least mass, at each
    set of metals, with the rounding of the table in both numbers. At Z = 0.004 the table allows
    1.9 to 5.0 and so not 6: the power of 6 that they give is no law that every model keeps, and
    the models need more than one number to give the tip.
    """
    low = tip_power_range(tip_models[0], tip_models[2])
    middling = tip_power_range(tip_models[4], tip_models[5])
    high = tip_power_range(tip_models[6], tip_models[8])
    return (
        low[0] < core_power < low[1]
        and middling[0] < core_power < middling[1]
        and high[1] < core_power
    )


@theorem
def the_sixth_power_follows_a_model_of_the_same_metals_to_a_hundredth():
    """From the core and light of a model of Z = 0.0001, the other two follow within 0.01 dex.

    Rounding of the table to three digits alone allows 0.006. That is the whole use of the relation:
    the core mass sets the light, for a given make of gas.
    """
    anchor = tip_models[0]
    return all(
        abs(tip_log_luminosity(row[2], anchor[2], anchor[3]) - row[3]) < exact("0.01")
        for row in tip_models[1:3]
    )


@theorem
def the_tip_shines_with_a_few_thousand_suns_in_every_model():
    """A core of 0.48 to 0.50 suns shines with 10^3.2 to 10^3.4 suns at the tip in every model.

    That is 1600 to 2500 times the Sun. Helium has not yet lit, so the light is that of the shell of
    hydrogen around the core.
    """
    rows = [row for row in tip_models if row is not tip_models[3]]
    return all(exact("3.2") < row[3] < exact("3.4") for row in rows)


@theorem
def models_of_the_tip_agree_with_the_measured_one_to_a_part_in_a_hundredth_of_a_magnitude():
    """The model gives M_I = -4.077 for a colour V - I of 1.8, and the Magellanic Cloud -4.047.

    The measured one rests on the distance to the cloud, found from stars that eclipse each other
    and not from any model. Its errors, 0.022 and 0.039, are added as if they were independent,
    which gives 0.045. The model is 0.030 from it. Both are in the I band, where the tip has the
    least to do with the metals. The colour of the tip is chosen as 1.8, as Freedman and others do.
    """
    model = serenelli_tip_magnitude(exact("1.8"))
    return abs(model - measured_tip_magnitude) < measured_tip_error


@theorem
def a_colour_the_fit_does_not_cover_is_refused():
    """The fit stops at V - I of 2.4."""
    try:
        serenelli_tip_magnitude(exact("2.4"))
    except ChemError as problem:
        return "from 1.4 up to 2.4" in str(problem)
    return False


@theorem
def a_giant_that_burns_helium_in_its_middle_is_30_times_fainter_than_at_the_tip():
    """After the flash the core is no longer degenerate, and its shell of hydrogen cools.

    Three models of Weiss and others of 0.8 suns and Z = 0.0001 have the tip at 10^3.2 to 10^3.3 and
    the horizontal branch, at its start, at 10^1.7 suns: 50 times the Sun. The ratio is 33 to 35
    in the three. Why the tip is so much brighter is read from the models and not worked out here.
    """
    drops = [
        middle(exp((tip - branch) * log(10)))
        for tip, branch in zip(
            tip_log_luminosities, horizontal_branch_log_luminosities, strict=True
        )
    ]
    return all(33 < x < 35 for x in drops) and all(
        exact("1.7") < x < exact("1.75") for x in horizontal_branch_log_luminosities
    )


@theorem
def a_kilogram_of_helium_frees_a_tenth_of_what_a_kilogram_of_hydrogen_does():
    """Helium to carbon frees 7.27 MeV from three helium atoms, hydrogen to helium 26.73 from four.

    That is 0.0914 of the energy for each kilogram, so the same star spends only about a tenth
    as long on every unit of mass of helium as on hydrogen, if it were equally bright. It is
    brighter, so the horizontal branch is much shorter than the main sequence.
    """
    share = middle(energy_for_each_kilogram_of_helium() / energy_for_each_kilogram_of_hydrogen())
    return exact("0.091") < share < exact("0.092")


@theorem
def a_star_leaves_a_white_dwarf_of_half_a_sun_up_to_a_sun_and_a_quarter():
    """The line of Cummings and others gives 0.56 for 0.83 suns, 0.99 for 4.88, and 1.24 for 7.2.

    Sirius B, which weighs 1.018 (`compact_stars`), came from 4.6 to 4.9 suns (Cummings and others,
    for two sets of models), and the line gives 0.96 to 0.99. It is one of the 80 that the line was
    fitted to, so it is no test, but is within the scatter of 0.06 that they find.
    """
    return (
        abs(white_dwarf_mass(exact("0.83")) - exact("0.555")) < exact("0.001")
        and abs(white_dwarf_mass(exact("4.88")) - exact("0.99")) < exact("0.01")
        and abs(white_dwarf_mass(exact("4.88")) - exact("1.018")) < white_dwarf_scatter
        and abs(white_dwarf_mass(exact("4.58")) - exact("1.018")) < white_dwarf_scatter
        and abs(white_dwarf_mass("72/10") - exact("1.24")) < exact("0.01")
    )


@theorem
def every_white_dwarf_of_the_line_is_lighter_than_the_limit_and_heavier_than_the_flash_core():
    """The heaviest, 1.24 suns from 7.2, is below 1.456 (`stars`), and `compact_stars` can build it.

    The lightest is heavier than the 0.5 of the core at the flash, since the core keeps growing
    while the star burns hydrogen and helium in shells afterwards. Even one standard error of
    the scatter heavier does not pass the limit.
    """
    heaviest = white_dwarf_mass(exact("7.2"))
    lightest = white_dwarf_mass(exact("0.83"))
    built = _compact.white_dwarf_of(heaviest * _solar)
    return (
        _stars.white_dwarfs_stay_below_the_limit((heaviest + white_dwarf_scatter) * _solar)
        and lightest > max(flash_core_masses.values())
        and built.radius < _compact.white_dwarf_of(lightest * _solar).radius
    )


@theorem
def a_core_at_the_limit_is_lighter_than_pulsars_so_a_collapse_can_leave_a_neutron_star():
    """A core of 1.456 suns, the limit of white dwarfs, collapses, and 2.08(7) is a pulsar.

    So a neutron star can outweigh the limit, and a collapse near it can leave one (`neutron_stars`
    builds them). The heaviest that it builds lies between 1.5 and 2.1, and a remnant above that
    has nothing to hold it up, and is a black hole. Which of the two a star leaves depends on more
    than its mass at birth. That is not worked out here.
    """
    limit = _stars.white_dwarf_limit() / _solar
    pulsar = _neutron_stars.heavy_pulsar
    return limit < pulsar and fate(5) == "white dwarf" and fate(30) == "neutron star or black hole"


@theorem
def a_star_that_has_not_died_yet_is_refused():
    """Under 0.83 suns no star in a cluster has died, and none of the lines covers them."""
    try:
        fate("1/2")
    except ChemError as problem:
        return "too light to have died" in str(problem)
    return False


@theorem
def a_star_outside_the_white_dwarfs_that_were_weighed_is_refused():
    """The line covers 0.83 to 7.2 suns."""
    try:
        white_dwarf_mass(8)
    except ChemError as problem:
        return "0.83 up to 7.2 suns" in str(problem)
    return False
