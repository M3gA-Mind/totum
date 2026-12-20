"""Heat on the move: conduction, cooling, expansion, radiation, and the churning of a warmed layer.

Heat flows down a temperature slope at a rate set by the conductivity of what it crosses (Fourier).
Where it piles up, the temperature changes as the heat equation says. A warm body also swells,
glows, and cools towards its surroundings. A fluid warmed from below starts to churn once the
Rayleigh number passes a published value. Heat never moves by itself from cold to hot.
"""

from totum.numbers.units import middle

use("sources")

_constants = use("constants")
_calculus = use("calculus")
_matter = use("matter")
_simulation = use("simulation")
_solids = use("solids")
_statistical = use("statistical_mechanics")
_thermodynamics = use("thermodynamics")

# The Stefan-Boltzmann constant, which sets how brightly a black body glows, a
# kelvin, and the unit of thermal conductivity: watts per metre per kelvin.
_sigma = _constants.stefan_boltzmann
_K = quantity("1 K")
_wm = "W m^-1 K^-1"

# Pure metals near 300 K. Conductivity: Wikipedia, "Thermal conductivities of the elements"
# (Lange's Handbook, 300 K). Resistivity: Wikipedia, "Electrical resistivities of the elements
# (data page)", 300 K column. Each is (conductivity, resistivity). The tables give no uncertainty,
# so each number carries one unit in its last digit.
_metals = {
    "copper": (
        measured(f"401(1) {_wm}", "wikipedia-element-transport"),
        measured("17.25(1) nohm m", "wikipedia-element-transport"),
    ),
    "aluminium": (
        measured(f"237(1) {_wm}", "wikipedia-element-transport"),
        measured("27.33(1) nohm m", "wikipedia-element-transport"),
    ),
    "silver": (
        measured(f"429(1) {_wm}", "wikipedia-element-transport"),
        measured("16.29(1) nohm m", "wikipedia-element-transport"),
    ),
    "gold": (
        measured(f"318(1) {_wm}", "wikipedia-element-transport"),
        measured("22.71(1) nohm m", "wikipedia-element-transport"),
    ),
    "iron": (
        measured(f"80.4(1) {_wm}", "wikipedia-element-transport"),
        measured("99.8(1) nohm m", "wikipedia-element-transport"),
    ),
}

# Liquid water at 20 C, from Wikipedia, "Water (data page)", table row 20 C: volume 1.0018 dm^3/kg,
# heat capacity 4.183 kJ/(kg K), expansion 0.209e-3 /K, conductivity 598.4 mW/(m K), viscosity
# 1001 uPa s. Again one unit in the last digit.
# Wikipedia, Water (data page), 20 C row
_volume = measured("1.0018(1)e-3 m^3/kg", "wikipedia-water-data")
_heat = measured("4183(1) J kg^-1 K^-1", "wikipedia-water-data")
_expansion = measured("0.209(1)e-3 K^-1", "wikipedia-water-data")

# Divided by the density, which is times the volume per kilogram: how fast
# motion spreads in water (its kinematic viscosity), and how fast heat spreads
# in it (its diffusivity).
_water_viscosity = measured("1001(1)e-6 Pa s", "wikipedia-water-data") * _volume
_water_spread = measured(f"0.5984(1) {_wm}", "wikipedia-water-data") * _volume / _heat


def _above_zero(name, value):
    """Refuse a number that is not above zero, and say which one it was."""
    if not value > 0 * value:
        raise ChemError(f"the {name} must be above zero: it is {value}")


def _thick(flux, conductivity, thickness, hot, cold):
    """The slab is at least a micrometre thick: in a thinner film heat can fly across unhindered.

    The cut is that of silicon at room temperature: its heat-carrying lattice waves go about
    300 nm before they scatter (Ju and Goodson, Appl. Phys. Lett. 74, 3005, 1999), and films
    thinner than about 1 um show a size effect (Goodson, "Thermal conduction in silicon micro- and
    nanostructures"). It is a floor and no guarantee: some waves go further, and a silicon
    membrane departs from Fourier's law at 1 to 10 um (Johnson et al., Phys. Rev. Lett. 110,
    025901, 2013). At low temperature the free paths are longer still.
    """
    return thickness >= quantity("1 um") and conductivity > 0 * conductivity


@law(
    when=_thick, source="A Heat Transfer Textbook, 6th ed., §2.2, steady conduction through a slab"
)
def fourier(flux, conductivity, thickness, hot, cold):
    """Heat flows from hot to cold, per area, as conductivity times temperature drop per length."""
    return agrees(flux, conductivity * (hot - cold) / thickness)


def resistance(thickness, conductivity):
    """How much a layer holds back heat: its thickness over its conductivity, for a unit of area."""
    _above_zero("thickness", thickness)
    _above_zero("conductivity", conductivity)
    return thickness / conductivity


def layered_flux(layers, hot, cold):
    """The steady heat flow per area through layers in a row, each as (thickness, conductivity)."""
    _above_zero("hot temperature", hot)
    _above_zero("cold temperature", cold)
    return (hot - cold) / sum(resistance(d, k) for d, k in layers)


def temperatures_between(layers, hot, cold):
    """The temperature at each face of the layers, from the hot side to the cold."""
    _above_zero("hot temperature", hot)
    _above_zero("cold temperature", cold)
    flux, faces = layered_flux(layers, hot, cold), [hot]
    for d, k in layers:
        faces.append(faces[-1] - flux * resistance(d, k))
    return faces


def _layers_between_faces(flux, layers, faces):
    """There is a face on each side of every layer, and each layer has a thickness and a
    conductivity above zero.
    """
    return len(faces) == len(layers) + 1 and all(d > 0 * d and k > 0 * k for d, k in layers)


@law(
    when=_layers_between_faces,
    source=(
        "OpenStax University Physics Volume 2, §1.6, Mechanisms of Heat Transfer "
        "(conduction through rods joined end to end, thermal resistances add)"
    ),
)
def steady_layers(flux, layers, faces):
    """In steady flow the same heat crosses every layer, and each one obeys Fourier's law."""
    return all(
        agrees(faces[i] - faces[i + 1], flux * resistance(d, k)) for i, (d, k) in enumerate(layers)
    )


def diffusivity(conductivity, density, heat_capacity):
    """How fast a temperature spreads: conductivity over density times heat per mass and degree."""
    _above_zero("conductivity", conductivity)
    _above_zero("density", density)
    _above_zero("heat capacity", heat_capacity)
    return conductivity / (density * heat_capacity)


def _a_temperature_that_spreads(temperature, rate, place, time):
    """The temperature is a function of place and time, and the diffusivity is above zero."""
    return callable(temperature) and rate > 0 * rate


@law(
    when=_a_temperature_that_spreads,
    source="Wikipedia, Heat equation, https://en.wikipedia.org/wiki/Heat_equation",
)
def heat_equation(temperature, rate, place, time):
    """Where a slope of temperature bends, the temperature changes: T_t = D T_xx.

    `temperature` takes a place and a time, and `rate` is the diffusivity D. This is Fourier's
    law together with the conservation of heat.
    """
    x, t = _calculus.variables(place, time, order=2)
    found = temperature(x, t)
    change = _calculus.derivative(found, 1).value
    return agrees(change, rate * _calculus.derivative(found, 0, 0).value)


def hump(amplitude, length, rate):
    """A smooth hump on a rod with both ends held at 0, fading: a solution of the heat equation."""
    _above_zero("length", length)
    _above_zero("diffusivity", rate)

    def temperature(x, t):
        """The temperature at place `x` and time `t`: half a sine wave, fading
        in time.
        """
        fade = _calculus.exponential(-(pi**2) * rate * t / length**2)
        return amplitude * _calculus.sine(pi * x / length) * fade

    return temperature


# The number of cells the raw rod is cut into.
_CELLS = 21


def _let_a_rod_cool(amplitude, length, rate, time):
    """Cut a rod into 21 cells that pass heat to their neighbours, and follow them in small steps.

    Both ends are held at 0. The rod starts as a hump, and the temperature of the middle cell is
    read after the time. No cell knows anything but its two neighbours.
    """
    # How fast heat passes between neighbours: the diffusivity over a cell's
    # width squared.
    share = rate / (length / _CELLS) ** 2

    def rule(state):
        """How fast each cell warms: by what its neighbours have more than it,
        on each side.
        """
        # Beyond each end sits a cell at minus the temperature, so the end
        # itself stays at 0.
        ghosts = (-state[0], *state, -state[-1])
        return tuple(share * (ghosts[i] - 2 * ghosts[i + 1] + ghosts[i + 2]) for i in range(_CELLS))

    # Start from half a sine wave, read at the middle of each cell. Take enough
    # steps that each one is short next to how fast a cell evens out with its
    # neighbours.
    start = [amplitude * middle(sin(pi * (2 * i + 1) / (2 * _CELLS))) for i in range(_CELLS)]
    count = 2 + int(middle(2 * time * share).value)
    return _simulation.follow(rule, start, time / count, count)[-1][_CELLS // 2]


def _watched_briefly(amplitude, length, rate, time):
    """The rod is watched for at most a quarter of L^2 / D, so that the hump has not faded far.

    The length and the diffusivity are above zero, and the time is not negative.
    """
    return (
        length > 0 * length
        and rate > 0 * rate
        and time >= 0 * time
        and 4 * rate * time <= length**2
    )


@reduction(
    of=_let_a_rod_cool,
    when=_watched_briefly,
    tried=[
        (quantity("1 K"), quantity("1 m"), quantity("1e-4 m^2/s"), quantity("1000 s")),
        (quantity("30 K"), quantity("0.2 m"), quantity("4e-5 m^2/s"), quantity("250 s")),
    ],
    within=exact("0.01"),
)
def rod_middle(amplitude, length, rate, time):
    """A rod that starts as one smooth hump keeps its shape and fades by e^(-pi^2 D t / L^2).

    Approximate: the 21 cells make the raw rod fade slower, as their rate is 4 sin^2(pi / 42) times
    21^2 D / L^2 and not pi^2 D / L^2: the exponent is off by 0.19%. The error in the answer is
    that share of the exponent, so it grows with the time, and the range keeps D t / L^2 under a
    quarter, where it is under 0.5%. A rod cut into fewer cells would be further off: the raw
    rod always has 21.
    """
    return amplitude * exp(-(pi**2) * rate * time / length**2)


def _within_a_sixtieth(start, surroundings):
    """Both temperatures are above zero and differ by at most a sixtieth of the surroundings'."""
    return (
        start > 0 * start
        and surroundings > 0 * surroundings
        and abs(start - surroundings) * 60 <= surroundings
    )


def _near(now, start, surroundings, time_constant, elapsed):
    """The body is within a sixtieth of its surroundings' absolute temperature of them, and the
    time constant is above zero and the time is not negative."""
    return (
        _within_a_sixtieth(start, surroundings)
        and time_constant > 0 * time_constant
        and elapsed >= 0 * elapsed
    )


@law(
    when=_near,
    source=(
        "Wikipedia, Newton's law of cooling, "
        "https://en.wikipedia.org/wiki/Newton%27s_law_of_cooling"
    ),
)
def newton_cooling(now, start, surroundings, time_constant, elapsed):
    """A body's temperature difference from its surroundings fades as e^(-t / tau) (Newton).

    Approximate: it needs heat lost in proportion to the difference, which radiation is only for
    small differences.
    """
    return agrees(now - surroundings, (start - surroundings) * exp(-elapsed / time_constant))


def _let_a_lump_glow(start, surroundings, capacity, area, emissivity, time):
    """A lump loses heat only by glowing, at e * sigma * A * (T^4 - T_s^4), and gains none back.

    It is followed in 200 steps, and its temperature above the surroundings is read at the end.
    """

    def rule(state):
        """How fast the lump's temperature changes: the heat it glows away, over
        its capacity.
        """
        return (-emissivity * _sigma * area * (state[0] ** 4 - surroundings**4) / capacity,)

    return _simulation.follow(rule, [start], time / 200, 200)[-1][0] - surroundings


def _printed(text):
    """A number as it is printed in a docstring here: half a unit of its last digit either way."""
    half = exact("0.5") / 10 ** len(text.partition(".")[2])
    return Quantity(exact(text), error=half, measured=True)


def _reads(value, text):
    """The value is the number printed in `text`, to the error of its sources and the rounding.

    The two together are what `agrees` is told to allow, so that a value with a wide error is held
    to the digits, and is not turned away for being wide. Nothing else is allowed. It checks that
    the numbers in the docstrings are those that the program works out: it is not a claim about
    nature, and the claims are stated beside it.
    """
    printed = _printed(text)
    return agrees(value, printed, within=value.error + printed.error)


def _lump(start, time, capacity="100 J/K"):
    """A lump of this heat capacity, 0.02 m^2 and an emissivity of 0.9, in surroundings at 300 K."""
    return (start, quantity("300 K"), quantity(capacity), quantity("0.02 m^2"), exact("0.9"), time)


def _close(start, surroundings, capacity, area, emissivity, time):
    """The lump is within a sixtieth of its surroundings' absolute temperature of them, and the
    time is at most 20 time constants. The capacity and area are above zero, the emissivity is
    above zero and at most 1, and the time is not negative.
    """
    if not _within_a_sixtieth(start, surroundings):
        return False
    if not (capacity > 0 * capacity and area > 0 * area and time >= 0 * time):
        return False
    if not 0 < emissivity <= 1:
        return False

    # The rate of Newton's law is 4 e sigma A T^3 / C, so this caps the time at
    # 20 over that rate.
    return time * 4 * emissivity * _sigma * area * surroundings**3 <= 20 * capacity


@reduction(
    of=_let_a_lump_glow,
    when=_close,
    # Lumps 5 K warmer and cooler than their surroundings, watched for various
    # times.
    tried=[
        _lump(quantity("305 K"), quantity("600 s")),
        _lump(quantity("305 K"), quantity("5000 s")),
        _lump(quantity("295 K"), quantity("2000 s")),
        _lump(quantity("296 K"), quantity("5000 s"), "500 J/K"),
    ],
    within=exact("0.05"),
)
def glowing_lump(start, surroundings, capacity, area, emissivity, time):
    """A lump that glows towards its surroundings follows Newton's law, with 4 e sigma A T^3 / C.

    Approximate: the rate is taken at the temperature of the surroundings, so a warmer lump cools
    a little faster than this says, and a cooler one warms a little slower. The gap, as a share of
    what is left of the difference, is about 1.5 times the difference over the temperature of the
    surroundings, and stays there however long it is watched: 2.5% at the edge of the range (the
    first terms of the series of T^4 around the surroundings, 3/2 x (1 + x) for a difference of x
    of the temperature, which is 2.53% at x = 1/60; the check is at the times tried). At
    the old edge of a thirtieth it was 5.05%, more than the 5% claimed.
    """
    # Glow grows as T^4, so for a small difference it grows by 4 T^3 for each
    # kelvin of it.
    rate = 4 * emissivity * _sigma * area * surroundings**3 / capacity
    return (start - surroundings) * exp(-rate * time)


def _modest(change, length, coefficient, temperature_change):
    """The temperature changes by at most 30 K: a metal's coefficient then moves by under 5%.

    The length is above zero.
    """
    return abs(temperature_change) <= quantity("30 K") and length > 0 * length


@law(when=_modest, source="OpenStax University Physics Volume 2, §1.3, Thermal Expansion")
def linear_expansion(change, length, coefficient, temperature_change):
    """A rod grows in proportion to its length and to the temperature change: dL = a L dT.

    Approximate: to 5%, as the coefficient itself changes with temperature. A change that is
    only known to a few percent counts as holding when its bounds reach the prediction, and
    a bound wider than a fifth of the prediction is refused.
    """
    # A measured change passes if its bounds reach the prediction, or if it lies
    # within 5% of it.
    predicted = coefficient * length * temperature_change
    return agrees(change, predicted, within=abs(predicted) / 5) or (
        abs(change - predicted) <= abs(predicted) / 20
    )


def _same_colour(emissivity, emitted, absorptivity, absorbed):
    """Both are for the same wavelength of light (and the same direction and polarization)."""
    return emitted == absorbed


@law(
    when=_same_colour,
    source="OpenStax University Physics Volume 2, §1.6, Mechanisms of Heat Transfer",
)
def kirchhoff(emissivity, emitted, absorptivity, absorbed):
    """A surface gives off as large a share of the black-body glow as it absorbs (Kirchhoff)."""
    return emissivity == absorptivity


def rayleigh(gap, drop, expansion, viscosity, rate):
    """How strongly buoyancy drives a layer, against what holds it back (viscosity is kinematic)."""
    _above_zero("gap", gap)
    _above_zero("kinematic viscosity", viscosity)
    _above_zero("thermal diffusivity", rate)
    return _constants.standard_gravity * expansion * drop * gap**3 / (viscosity * rate)


# The least Rayleigh number at which a layer between rigid plates churns is not worked out here.
# It is known from two sides, and between them is a band of 0.0012 that `convection_onset` does
# not decide.
#
# Above: `convection` proves, with a Ritz calculation in exact fractions, that the least number is
# below this (its theorem holds the Ritz bound under it). So a layer above it churns.
rigid_rayleigh_proved_above = exact("1707.7627")

# Below: the published value, 1707.762 (Chandrasekhar, Hydrodynamic and Hydromagnetic Stability,
# ch. II, eq. 217), kept as the decimal it is printed as and not rounded to a whole number. It is
# printed to three decimals, so the true value is taken to be at least half a unit of the last
# digit below it. This side is the published number, and is not proved here.
rigid_rayleigh_published = exact("1707.762")
rigid_rayleigh_published_below = rigid_rayleigh_published - exact("0.0005")


def _wide_and_warmed_below(churning, gap, width, drop, expansion, viscosity, rate):
    """The layer is warmer below and at least ten times wider than deep, so sides hardly matter,
    and its Rayleigh number is not between 1707.7615 and 1707.7627, where the least number is not
    known to the digits that would settle it.

    The depth, the viscosity, and the diffusivity are above zero.
    """
    return (
        drop > 0 * drop
        and gap > 0 * gap
        and viscosity > 0 * viscosity
        and rate > 0 * rate
        and width >= 10 * gap
        and not (
            rayleigh(gap, drop, expansion, viscosity, rate) >= rigid_rayleigh_published_below
            and rayleigh(gap, drop, expansion, viscosity, rate) <= rigid_rayleigh_proved_above
        )
    )


@law(
    when=_wide_and_warmed_below,
    source=(
        "Pellew and Southwell, Proc. R. Soc. A 176, 312 (1940), doi:10.1098/rspa.1940.0092; "
        "Chandrasekhar, Hydrodynamic and Hydromagnetic Stability (1961), ch. II, eq. 217"
    ),
)
def convection_onset(churning: bool, gap, width, drop, expansion, viscosity, rate):
    """Between two rigid flat plates a fluid churns exactly when the Rayleigh number is above
    1707.762, but not for a band around that number, which this law refuses to decide.

    "Exactly" is for plates that hold the fluid still at both faces (rigid, no slip). A free
    surface, as on an open pan, holds the fluid less, and the number is lower there, so this is
    not for it; `convection` works that number out (27 pi^4 / 4, about 657.5).

    The number is not worked out here. It is known from two sides. Above, `convection` proves with
    a Ritz calculation in exact fractions that the least Rayleigh number is at most 1707.7627, so a
    layer above that churns. Below, the published value is 1707.762 (Chandrasekhar), printed to
    three decimals, so a layer below 1707.7615 rests. Nothing here bounds the number from below
    but the publication, and a layer in the band between the two is neither said to churn nor to
    rest: the law does not cover it. The number 1708 that is often quoted is the published one
    rounded up to a whole number, and is above the true one, so it would have called a layer
    between them still when it churns.
    """
    return churning == (
        rayleigh(gap, drop, expansion, viscosity, rate) > rigid_rayleigh_proved_above
    )


@theorem
def a_centimetre_of_copper_passes_400_kilowatts_per_square_metre():
    """Conductivity of copper is 401 W/(m K), from Lange's Handbook at 300 K (see above)."""
    # A centimetre of copper, 10 K hotter on one face than the other.
    k, d, hot, cold = _metals["copper"][0], quantity("1 cm"), quantity("310 K"), quantity("300 K")
    flux, one, wide = quantity("401000 W/m^2"), quantity("1 W/m^2"), quantity("1 W/m/K")
    return (
        fourier(flux, k, d, hot, cold)
        and not fourier(2 * flux, k, d, hot, cold)
        and not fourier(-flux, k, d, hot, cold)
        # A film of 2 nm is too thin for Fourier's law; one of a micrometre is
        # not.
        and not fourier.applies(one, wide, quantity("2 nm"), hot, cold)
        and fourier.applies(one, wide, quantity("1 um"), hot, cold)
    )


@theorem
def heat_never_flows_from_cold_to_hot():
    """Fourier's flow makes entropy, as the second law needs. The reverse flow would destroy it."""
    k, d = _metals["aluminium"][0], quantity("5 mm")
    hot, cold = quantity("350 K"), quantity("290 K")

    # The heat that crosses a square metre in a second. The hot side loses
    # heat / hot of entropy, and the cold side gains heat / cold, which is more.
    flux = k * (hot - cold) / d
    heat = flux * quantity("1 m^2 s")
    return _thermodynamics.second_law(-heat / hot, heat / cold) and not (
        _thermodynamics.second_law(heat / hot, -heat / cold)
    )


@theorem
def metals_carry_heat_with_the_electrons_that_carry_charge():
    """Wiedemann and Franz: k * rho / T is about (pi^2/3) (k_B / e)^2 for every metal, not exactly.

    The measured conductivities and resistivities come from two tables (see above). At 300 K the
    ratio to the law's constant is off by: copper 5.6% low, aluminium 11.6% low, silver 4.6% low,
    gold 1.5% low, iron 9.5% high (each good to about 1%, from the tables' last digit, and the
    library bounds it at three times that). The claim is that none of the five agrees with the
    law, to the bounds of the tables, and that the deviations are those printed here to the rounding
    of the digits and to those bounds. Before this, each deviation was held to a range that
    was chosen around its value; no source says how far a metal should be off, so none is claimed.
    The law is not exact at this temperature, and this program does not show why. A factor of 2 or
    3 in the constant would not agree with any metal.
    """
    # The Lorenz number that the law predicts, and each metal's measured ratio
    # to it.
    lorenz = pi**2 / 3 * (_constants.boltzmann / _constants.elementary_charge) ** 2
    r = {name: k * rho / quantity("300 K") / lorenz for name, (k, rho) in _metals.items()}
    one = exact("1")
    digits = {
        "copper": "-0.056",
        "aluminium": "-0.116",
        "silver": "-0.046",
        "gold": "-0.015",
        "iron": "0.095",
    }
    return (
        all(not agrees(x, one) for x in r.values())
        and all(_reads(r[name] - one, text) for name, text in digits.items())
        # A law off by a factor of 2 or 3 either way would agree with no metal.
        and all(
            not agrees(x * f, one) for x in r.values() for f in (exact("1/2"), exact("1/3"), 2, 3)
        )
    )


@theorem
def layers_in_a_row_add_their_resistances():
    """Five millimetres of copper and of iron: the iron holds back most heat, in either order."""
    copper, iron = _metals["copper"][0], _metals["iron"][0]
    layers = [(quantity("5 mm"), copper), (quantity("5 mm"), iron)]
    hot, cold = quantity("400 K"), quantity("300 K")
    flux = layered_flux(layers, hot, cold)
    faces = temperatures_between(layers, hot, cold)
    swapped = temperatures_between(layers[::-1], hot, cold)

    # The wrong flow: as if the two metals sat side by side across the whole
    # 10 mm.
    side_by_side = (hot - cold) * (copper + iron) / quantity("10 mm")
    return (
        steady_layers(flux, layers, faces)
        and agrees(faces[-1], cold)
        and agrees(layered_flux(layers[::-1], hot, cold), flux)
        and faces[1] > quantity("380 K")
        and swapped[1] < quantity("320 K")
        and not steady_layers(side_by_side, layers, faces)
    )


@theorem
def copper_diffusivity_is_5_percent_above_a_flash_value_and_water_agrees():
    """Measured at 25 C by the laser flash method: copper 111 mm^2/s, water 0.143 mm^2/s.

    Both are from Wikipedia, "Thermal diffusivity" (Casalegno 2010; Blumm and Lindemann), with one
    unit in the last digit as the uncertainty. They were not worked out from conductivity.
    Copper: conductivity at 300 K (see above), its heat capacity 0.385 J/(g K) at 25 C (CRC, in
    Wikipedia, "Heat capacities of the elements (data page)"), and its density from the crystal
    (`solids`), whose edge is 3.61491 A at 25 C (Straumanis and Yu, Acta Cryst. A25, 676, 1969,
    https://journals.iucr.org/paper?a06566=).
    This gives 116.6 mm^2/s (bound 1.8), 5.0% above the flash value (111, bound 3.1), and the two
    do not agree: the gap is 5.6 and the bounds add up to 4.9. They are different samples, which
    may explain it, and no source gives how much they differ, so this is a disagreement and not a
    claim to 10%, which an earlier version made from the gap and its bound.

    Water uses the 25 C row of "Water (data page)": 607.2 mW/(m K), volume 1.0029 dm^3/kg, and
    agrees within the bounds (1.8% high).
    """
    # The density of copper, from the edge of its cube of four atoms.
    edge = measured("3.61491(1)e-10 m", "straumanis-yu-1969")
    density = _solids.crystal_density(Cu, _solids.face_centred, edge)
    capacity = measured("0.385(1) J g^-1 K^-1", "wikipedia-element-heat-capacities")
    copper = diffusivity(_metals["copper"][0], density, capacity)
    flash = measured("111(1) mm^2/s", "wikipedia-thermal-diffusivity")

    # Water's diffusivity at 25 C: its conductivity, times its volume per
    # kilogram, over its heat capacity at 20 C.
    water = (
        measured(f"0.6072(1) {_wm}", "wikipedia-water-data")
        * measured("1.0029(1)e-3 m^3/kg", "wikipedia-water-data")
        / _heat
    )
    water_flash = measured("0.143(1) mm^2/s", "wikipedia-thermal-diffusivity")
    return (
        not agrees(copper, flash)
        and copper > flash
        and _reads(copper / flash - 1, "0.050")
        and agrees(water, water_flash)
        and not agrees(2 * water, water_flash)
        and not agrees(2 * copper, flash)
    )


@theorem
def a_hump_on_a_rod_keeps_its_shape_as_it_fades():
    """A hump of half a sine wave solves the heat equation, so it keeps its
    shape as it fades.

    It solves it only for the diffusivity it fades with, and not for twice that.
    """
    rate, length, amplitude = quantity("1e-4 m^2/s"), quantity("1 m"), quantity("5 K")

    def holds(place, time, d=rate):
        """Whether a hump fading at diffusivity `d` obeys the heat equation here
        and then.
        """
        return heat_equation(hump(amplitude, length, d), rate, quantity(place), quantity(time))

    return all(holds(x, t) for x in ("0.2 m", "0.5 m") for t in ("10 s", "2000 s")) and not holds(
        "0.5 m", "2000 s", 2 * rate
    )


@theorem
def a_rod_of_cells_fades_as_the_smooth_solution_does():
    """The reduction was tried on two rods when the file was checked. Here is one more."""
    # The same rod at three times: well within the range, at its edge
    # (D t / L^2 is a quarter), and four times beyond it.
    case = (quantity("2 K"), quantity("0.5 m"), quantity("2e-5 m^2/s"), quantity("800 s"))
    edge = (quantity("2 K"), quantity("0.5 m"), quantity("2e-5 m^2/s"), quantity("3125 s"))
    late = (quantity("2 K"), quantity("0.5 m"), quantity("2e-5 m^2/s"), quantity("12500 s"))
    return (
        rod_middle.gap(*case) < exact("0.01")
        and rod_middle(*case) < quantity("1.1 K")
        and rod_middle.applies(*edge)
        and rod_middle.gap(*edge) < exact("0.005")
        and not rod_middle.applies(*late)
        and rod_middle.gap(*late) > exact("0.01")
    )


@theorem
def a_warm_lump_cools_as_newton_says_but_not_when_far_above_its_surroundings():
    """A lump 5 K above its surroundings cools as Newton's law says, but one
    200 K above does not.

    Its time constant, tau, follows from how it glows; half of it would not fit.
    """
    near, far = (
        _lump(quantity("305 K"), quantity("500 s")),
        _lump(quantity("500 K"), quantity("500 s")),
    )

    # The time constant of the lump: its heat capacity over 4 e sigma A T^3.
    tau = quantity("100 J/K") / (
        4 * exact("0.9") * _sigma * quantity("0.02 m^2") * quantity("300 K") ** 3
    )
    now = quantity("300 K") + glowing_lump(*near)
    args = (quantity("305 K"), quantity("300 K"))
    return (
        glowing_lump.applies(*near)
        and not glowing_lump.applies(*far)
        and glowing_lump.gap(*far) > exact("0.05")
        and newton_cooling(now, *args, tau, quantity("500 s"))
        and not newton_cooling(now, *args, tau / 2, quantity("500 s"))
        and not newton_cooling.applies(
            quantity("400 K"), quantity("500 K"), quantity("300 K"), tau, tau
        )
    )


@theorem
def metals_shrink_from_293_k_to_273_k_as_their_coefficients_say():
    """Measured contraction of copper, aluminium and gold, and each one's coefficient at 293 K.

    From table 2.1 of Corruccini and Gniewek, NBS Monograph 29 (1961):
    https://nvlpubs.nist.gov/nistpubs/Legacy/MONO/nbsmonograph29.pdf (copper 33, aluminium 45,
    gold 27.8, in 1e-5 of the length; coefficients 16.7, 23.0, 14.1 in 1e-6 per kelvin). The
    coefficient there comes from the same data, so the two are not fully independent. The table
    rounds, so each number carries one unit in its last digit.
    """
    # Cooling a metre of each metal by 20 K. Each pair is the measured shrink
    # and the coefficient.
    drop, length = quantity("-20 K"), quantity("1 m")
    source = "corruccini-gniewek-1961"
    metals = [("33(1)e-5", "16.7(1)e-6 K^-1"), ("45(1)e-5", "23.0(1)e-6 K^-1")]
    metals.append(("27.8(1)e-5", "14.1(1)e-6 K^-1"))
    return all(
        linear_expansion(-measured(c, source) * length, length, measured(a, source), drop)
        and not linear_expansion(
            -2 * measured(c, source) * length, length, measured(a, source), drop
        )
        for c, a in metals
    )


@theorem
def aluminium_cooled_to_80_k_is_beyond_a_steady_coefficient():
    """Measured: aluminium shrinks by 391e-5 of its length from 293 K to 80 K (NBS Monograph 29).

    A coefficient of 23.0e-6 per kelvin would give 490e-5, which is 25% too much.
    """
    source = "corruccini-gniewek-1961"
    length, drop, a = quantity("1 m"), quantity("-213 K"), measured("23.0(1)e-6 K^-1", source)
    shrink = -measured("391(1)e-5", source) * length
    return not linear_expansion.applies(shrink, length, a, drop) and abs(
        shrink / (a * length * drop) - 1
    ) > exact("0.15")


@theorem
def a_surface_that_absorbs_more_than_it_gives_off_would_warm_by_itself():
    """In a black enclosure at one temperature such a body would warm above it: cold to hot.

    That is why Kirchhoff's law must hold. The black glow is the Stefan-Boltzmann law of
    `statistical_mechanics`.
    """
    area, temperature, colour = quantity("1 m^2"), quantity("300 K"), quantity("500 nm")

    # Heat per second taken from the enclosure: (absorbed share - emitted share) * sigma * A * T^4.
    glow = _sigma * area * temperature**4
    greedy = (exact("0.9") - exact("0.5")) * glow * quantity("1 s")
    return (
        _statistical.stefan_boltzmann(glow, area, temperature)
        and kirchhoff(exact("0.8"), colour, exact("0.8"), colour)
        and not kirchhoff(exact("0.5"), colour, exact("0.9"), colour)
        and not kirchhoff.applies(exact("0.8"), colour, exact("0.3"), quantity("10 um"))
        and greedy > 0 * greedy
        and not _thermodynamics.second_law(-greedy / temperature, greedy / (temperature + _K))
    )


@theorem
def a_centimetre_of_water_churns_when_the_bottom_is_a_tenth_of_a_degree_warmer():
    """Water at 20 C: Ra = 1707.8 at a drop of about 0.12 K. A prediction, not a measurement."""
    # A layer of water 1 cm deep and 20 cm wide.
    gap, wide = quantity("1 cm"), quantity("20 cm")
    water = (_expansion, _water_viscosity, _water_spread)

    def case(drop, churning, depth=gap, width=wide):
        """The arguments of `convection_onset` for this layer, at a drop in
        temperature.
        """
        return (churning, depth, width, quantity(drop), *water)

    return (
        convection_onset(*case("0.11 K", False))
        and convection_onset(*case("0.13 K", True))
        and not convection_onset(*case("0.13 K", False))
        and agrees(rayleigh(gap, quantity("0.12 K"), *water), rigid_rayleigh_published)
        # The Rayleigh number grows as the cube of the depth.
        and agrees(
            rayleigh(2 * gap, quantity("0.1 K"), *water),
            8 * rayleigh(gap, quantity("0.1 K"), *water),
        )
        and not convection_onset.applies(*case("0.13 K", True, width=gap))
        and not convection_onset.applies(*case("-0.13 K", False))
    )


@theorem
def the_glowing_lump_is_within_five_percent_at_the_edge_of_its_range():
    """From 310 K to 300 K (100 J/K, 0.02 m^2, emissivity 0.9, 5000 s) the formula is 5.03% off
    the raw lump, more than the 5% claimed, so the range is a sixtieth and not a thirtieth. At a
    sixtieth, warming or cooling, the gap is 2.5%, however long the lump is watched, up to the
    20 time constants (18,100 s here) that the range allows."""
    # The series of T^4 around the surroundings, 1 + 3/2 x + x^2 + x^3 / 4 over the first term,
    # with x a sixtieth at the edge of the range.
    edge = exact("1/60")
    budget = exact("3/2") * edge * (1 + edge)
    cooling = _lump(quantity("305 K"), quantity("5000 s"))
    warming = _lump(quantity("295 K"), quantity("5000 s"))
    old_edge = _lump(quantity("310 K"), quantity("5000 s"))
    return (
        glowing_lump.applies(*cooling)
        and glowing_lump.applies(*warming)
        and glowing_lump.gap(*cooling) < budget
        and glowing_lump.gap(*warming) < budget
        and glowing_lump.applies(*_lump(quantity("305 K"), quantity("18000 s")))
        and glowing_lump.gap(*_lump(quantity("305 K"), quantity("18000 s"))) < budget
        and not glowing_lump.applies(*_lump(quantity("305 K"), quantity("19000 s")))
        and glowing_lump.gap(*old_edge) > exact("0.05")
        and not glowing_lump.applies(*old_edge)
    )


@theorem
def heat_formulas_refuse_what_makes_no_sense():
    """Surroundings at 0 K, a lump with no heat capacity, a time constant of 0, a negative
    thickness or viscosity: each is out of range, or refused with a message."""
    hot, cold = quantity("310 K"), quantity("300 K")
    absolute_zero, tau = quantity("0 K"), quantity("900 s")
    lump = _lump(quantity("305 K"), quantity("100 s"))

    # Each of these is refused with a message.
    refused = 0
    for call in (
        lambda: resistance(quantity("-1 mm"), quantity("1 W/m/K")),
        lambda: resistance(quantity("1 mm"), quantity("0 W/m/K")),
        lambda: layered_flux([(quantity("1 mm"), quantity("1 W/m/K"))], hot, absolute_zero),
        lambda: rayleigh(
            quantity("1 cm"), quantity("1 K"), _expansion, quantity("0 m^2/s"), _water_spread
        ),
        lambda: diffusivity(quantity("1 W/m/K"), quantity("0 kg/m^3"), quantity("1 J/kg/K")),
        lambda: hump(quantity("1 K"), quantity("0 m"), quantity("1e-4 m^2/s")),
    ):
        try:
            call()
        except ChemError:
            refused += 1
    return (
        refused == 6
        and not newton_cooling.applies(absolute_zero, absolute_zero, absolute_zero, tau, tau)
        and not newton_cooling.applies(hot, hot, cold, 0 * tau, tau)
        and not newton_cooling.applies(hot, hot, cold, tau, -tau)
        and newton_cooling.applies(hot, quantity("305 K"), cold, tau, tau)
        and not glowing_lump.applies(*lump[:2], 0 * quantity("1 J/K"), *lump[3:])
        and not glowing_lump.applies(*lump[:4], 2 * exact(1), lump[5])
        and not fourier.applies(
            quantity("1 W/m^2"), -quantity("1 W/m/K"), quantity("1 mm"), hot, cold
        )
        and not rod_middle.applies(quantity("1 K"), quantity("1 m"), -quantity("1e-4 m^2/s"), tau)
        and not rod_middle.applies(quantity("1 K"), quantity("1 m"), quantity("1e-4 m^2/s"), -tau)
        and not convection_onset.applies(
            True,
            quantity("1 cm"),
            quantity("20 cm"),
            quantity("1 K"),
            _expansion,
            0 * _water_viscosity,
            _water_spread,
        )
    )


@theorem
def layers_need_faces_and_a_thickness_and_heat_needs_a_diffusivity():
    """A missing face, a layer of no thickness, and no diffusivity are refused, not found wrong."""
    flux, wall = quantity("10 W/m^2"), (quantity("1 m"), quantity("1 W/m/K"))
    faces = [quantity("20 K"), quantity("10 K")]
    spread = quantity("1 m^2/s")
    return (
        steady_layers.applies(flux, [wall], faces)
        and heat_equation.applies(lambda x, t: x, spread, quantity("1 m"), quantity("1 s"))
        and not steady_layers.applies(flux, [wall], faces[:1])
        and not steady_layers.applies(flux, [(0 * wall[0], wall[1])], faces)
        and not heat_equation.applies(lambda x, t: x, 0 * spread, quantity("1 m"), quantity("1 s"))
        and not heat_equation.applies(spread, spread, quantity("1 m"), quantity("1 s"))
    )
