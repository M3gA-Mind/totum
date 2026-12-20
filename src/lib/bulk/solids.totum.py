"""Crystals, and how solids stretch, warm up, and conduct."""

_constants = use("constants")
_counting = use("counting")
_elasticity = use("elasticity")

# R, the gas constant, and k, Boltzmann's constant, which turns a temperature
# into an energy.
_R, _k = _constants.gas_constant, _constants.boltzmann
_identical = use("identical_particles")
_light = use("light")
_matter = use("matter")
_matter_waves = use("matter_waves")
_superposition = use("superposition")

# How many formula units one repeating cube of a crystal holds.
body_centred, face_centred, diamond_like, rock_salt = 2, 4, 8, 4


def crystal_density(substance, per_cell, edge):
    """The density of a crystal, from its repeating cube."""
    _counting.no_truth_values(per_cell=per_cell)
    # The mass of the units in one cube, a mole being 6.022e23 of them, over the
    # cube's volume.
    return per_cell * _matter.molar_mass(substance) / (_constants.avogadro * edge**3)


def _a_wave_on_layers(order, wavelength, spacing, angle):
    """The order is a whole number from 1, and the wavelength and the spacing are above zero."""
    return (
        isinstance(order, int)
        and not isinstance(order, bool)
        and order >= 1
        and wavelength > 0 * wavelength
        and spacing > 0 * spacing
    )


@law(
    when=_a_wave_on_layers,
    source="Bragg and Bragg, Proc. R. Soc. A 88, 428 (1913), doi:10.1098/rspa.1913.0040",
)
def bragg(order, wavelength, spacing, angle):
    """Layers of atoms reflect waves strongly where their paths differ by whole waves.

    The angle is measured from the layers, not from the line at right angles to them.
    """
    _counting.no_truth_values(order=order)
    return agrees(order * wavelength, 2 * spacing * sin(angle))


def reflected(layers, wavelength, spacing, angle):
    """The strength of a reflection from a stack of layers, compared with a single layer."""
    _counting.no_truth_values(layers=layers)
    # A wave reflected one layer deeper travels this much further, down and back
    # up.
    extra = 2 * spacing * sin(angle)

    # Add the amplitudes from every layer first, then square: the layers
    # interfere.
    return _superposition.chance(
        [_matter_waves.path_amplitude(i * extra, wavelength) for i in range(layers)]
    )


def _small_strain(stress, stiffness, strain):
    """The strain has magnitude below one thousandth."""
    return abs(strain) < exact("1/1000")


@law(
    when=_small_strain,
    source=(
        "OpenStax University Physics Volume 1, §12.3, Stress, Strain, and Elastic Modulus "
        "(Young's modulus, stress over strain in the linear limit)"
    ),
)
def hooke(stress, stiffness, strain):
    """Check uniaxial Hooke elasticity with free lateral faces.

    Pass stress and Young's modulus as pressures or as numbers in the same
    implicit pressure unit. The strain has magnitude below one thousandth.
    The proof from isotropic elasticity is in `elasticity.hooke`.
    """
    pressure = quantity("1 Pa")
    dimension = getattr(stiffness, "dimension", pi.dimension)
    if dimension != pressure.dimension:
        scale = pressure / Quantity(exact(1), dimension)
        stress, stiffness = stress * scale, stiffness * scale
    return _elasticity.hooke(stress, stiffness, strain)


def heat_capacity(temperature, einstein_temperature):
    """The heat capacity per mole of atoms, if each atom swings on its own (Einstein).

    Each atom swings in three directions, and the energy of each swing comes in quanta.
    """
    # How large one quantum of a swing is, compared with the warmth kT.
    x = einstein_temperature / temperature

    # The average number of quanta in each swing. Quanta of vibration are
    # bosons.
    occupation = _identical.mean_occupation(
        _k * einstein_temperature, quantity("0 J"), temperature, fermions=False
    )

    # Einstein's 3R x^2 e^x / (e^x - 1)^2, written with that average n, since n
    # (n + 1) is the same as e^x / (e^x - 1)^2.
    return 3 * _R * x**2 * occupation * (occupation + 1)


def _warm(capacity, temperature, einstein_temperature):
    """The solid is warmer than its Einstein temperature."""
    return temperature > einstein_temperature


@law(
    when=_warm,
    source=(
        "Arovas, Thermodynamics and Statistical Mechanics, §4.7, Ideal Gas Statistical Mechanics"
    ),
)
def dulong_petit(capacity, temperature, einstein_temperature):
    """A mole of atoms in any warm solid takes about 3R of heat per degree.

    Approximate: within 8%.
    """
    return abs(capacity - 3 * _R) < 3 * _R * exact("0.08")


def carriers(gap, temperature):
    """How full the lowest conducting states of a pure semiconductor are.

    The filling level lies in the middle of the gap.
    """
    return _identical.mean_occupation(gap, gap / 2, temperature, fermions=True)


def absorbs(gap, wavelength):
    """Whether light of this wavelength can lift an electron across the gap."""
    return _light.photon_energy(wavelength) > gap


# Room temperature, 25 degrees Celsius.
_room = quantity("298.15 K")

# The band gaps of silicon and diamond: the least energy that frees an electron
# to conduct.
_silicon_gap, _diamond_gap = quantity("1.14 eV"), quantity("5.5 eV")


@theorem
def x_rays_show_that_silicon_weighs_2_33_grams_per_cubic_centimetre():
    """The edge of the cube is a CODATA 2022 value."""
    edge = measured("5.431020511(89)e-10 m", use("sources").codata_2022)
    density = crystal_density(Si, diamond_like, edge)

    # The density of silicon as weighed, to within a thousandth of a gram per
    # cubic centimetre.
    return abs(density - quantity("2.3296 g cm^-3")) < quantity("0.001 g cm^-3")


@theorem
def metals_have_the_density_their_crystals_imply():
    """Edges are from Wikipedia, "Lattice constant", and densities from PubChem."""
    # Each metal, the way its atoms stack, the edge of its cube, and its
    # density.
    metals = [
        (Cu, face_centred, "3.597e-10 m", "8.933 g cm^-3"),
        (Al, face_centred, "4.046e-10 m", "2.70 g cm^-3"),
        (Fe, body_centred, "2.856e-10 m", "7.874 g cm^-3"),
        (W, body_centred, "3.155e-10 m", "19.3 g cm^-3"),
    ]
    return all(
        abs(crystal_density(metal, cell, quantity(edge)) / quantity(density) - 1) < exact("0.02")
        for metal, cell, edge, density in metals
    )


@theorem
def bragg_comes_from_adding_amplitudes():
    """At the Bragg angle ten layers reflect a hundred times as strongly as one."""
    # Layers 282 pm apart, half the edge of the cube of table salt below.
    spacing = quantity("282 pm")

    # A wavelength that the first order reflects at 45 degrees, since 2 sin(45
    # degrees) is sqrt(2).
    angle = pi / 4
    wavelength = spacing * sqrt(2)

    # A tenth of a radian away from that angle, the layers' waves partly cancel.
    beside = angle + exact("0.1")
    return (
        bragg(1, wavelength, spacing, angle)
        and agrees(reflected(10, wavelength, spacing, angle), 100)
        and reflected(10, wavelength, spacing, beside) < 10
    )


@theorem
def a_steel_wire_stretches_by_half_a_millimetre_per_metre():
    """Steel has a stiffness of 200 GPa."""
    # A pull of 100 MPa stretches it by 0.0005 of its length: half a millimetre
    # per metre.
    return hooke(quantity("100 MPa"), quantity("200 GPa"), exact("0.0005"))


@theorem
def hooke_does_not_cover_rubber_pulled_to_twice_its_length():
    """Hooke's law claims nothing for a strain of 1.

    That is far beyond its range of a thousandth.
    """
    return not hooke.applies(quantity("1 MPa"), quantity("1 MPa"), 1)


@theorem
def copper_and_iron_hold_about_3r():
    """Measured: 0.385 and 0.449 J/(g K), from OpenStax, Chemistry 2e, table 5.1."""
    # Heat per gram, times the grams in a mole, is heat per mole of atoms.
    copper = quantity("0.385 J g^-1 K^-1") * _matter.molar_mass(Cu)
    iron = quantity("0.449 J g^-1 K^-1") * _matter.molar_mass(Fe)
    return all(abs(capacity / (3 * _R) - 1) < exact("0.03") for capacity in (copper, iron))


@theorem
def quanta_give_3r_when_warm():
    """The rule agrees with the deeper model, down to the edge of its range."""
    # A solid with an Einstein temperature of 300 K, warmed to just above that
    # and beyond.
    limit = quantity("300 K")
    return all(
        dulong_petit(heat_capacity(t, limit), t, limit)
        for t in (quantity("301 K"), quantity("600 K"), quantity("3000 K"))
    )


@theorem
def diamond_is_too_stiff_for_the_rule():
    """Einstein fitted 1310 K for diamond, which holds about 6.1 J/(mol K) in a warm room."""
    stiff = quantity("1310 K")
    capacity = heat_capacity(_room, stiff)

    # A room is far colder than 1310 K, so the rule of 3R does not cover diamond
    # there.
    return not dulong_petit.applies(capacity, _room, stiff) and abs(
        capacity - quantity("6.1 J mol^-1 K^-1")
    ) < quantity("0.2 J mol^-1 K^-1")


@theorem
def silicon_is_dark_and_diamond_is_clear():
    """Visible light runs from about 380 to 750 nm."""
    violet, red = quantity("380 nm"), quantity("750 nm")

    # Even red light crosses silicon's gap, so silicon swallows all visible
    # light. Not even violet light crosses diamond's, so all of it passes
    # through.
    return absorbs(_silicon_gap, red) and not absorbs(_diamond_gap, violet)


@theorem
def warm_silicon_conducts_better():
    """Metals do the opposite."""
    # The share of conducting states that are filled, at 25 and at about 127
    # degrees Celsius.
    cold, hot = carriers(_silicon_gap, _room), carriers(_silicon_gap, quantity("400 K"))

    # The gap is many times kT wide, so the filling is almost exactly e^(-gap /
    # 2kT).
    half_gap = exp(-_silicon_gap / (2 * _k * _room))
    return hot > 100 * cold and abs(cold / half_gap - 1) < exact("1e-9")


@theorem
def table_salt_weighs_2_16_grams_per_cubic_centimetre():
    """A cube of salt crystal 564 pm on edge holds four NaCl.

    That gives the density of salt.
    """
    density = crystal_density(Na + Cl, rock_salt, quantity("5.64e-10 m"))
    return abs(density - quantity("2.16 g cm^-3")) < quantity("0.01 g cm^-3")


@theorem
def a_reflection_has_an_order_a_wavelength_and_layers():
    """Order 0, a wave of no length, and layers with no spacing are refused."""
    wave, gap, angle = quantity("0.154 nm"), quantity("0.3 nm"), exact("1/2")
    return bragg.applies(1, wave, gap, angle) and not any(
        (
            bragg.applies(0, wave, gap, angle),
            bragg.applies(exact("1/2"), wave, gap, angle),
            bragg.applies(1, 0 * wave, gap, angle),
            bragg.applies(1, wave, 0 * gap, angle),
        )
    )
