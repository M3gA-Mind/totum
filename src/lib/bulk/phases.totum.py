"""Solids, liquids, and gases, and the heat it takes to turn one into another."""

_R = use("constants").gas_constant
_matter = use("matter")
_thermodynamics = use("thermodynamics")

# The three states of matter, and the pressure and temperature that "at one
# atmosphere" and "in a room" mean here: 1 atm, and 25 degrees Celsius.
solid, liquid, gas = thing("solid"), thing("liquid"), thing("gas")
_ATMOSPHERE = quantity("1 atm")
_ROOM = quantity("298.15 K")


def _points(melts, boils, boiling_heat=None):
    """A substance's melting and boiling points, and its heat of boiling per
    mole if known.
    """
    known = {"melts": quantity(melts), "boils": quantity(boils)}
    if boiling_heat:
        known["boiling_heat"] = quantity(boiling_heat)
    return thing("melting and boiling points", **known)


# Melting and boiling points at one atmosphere. Elements are from
# https://pubchem.ncbi.nlm.nih.gov/periodic-table, and compounds from the NIST Chemistry
# WebBook. The heat of boiling water is from OpenStax, Chemistry 2e, appendix E.
_SUBSTANCES = {
    water: _points("273.15 K", "373.15 K", "40.656 kJ/mol"),
    ethanol: _points("159 K", "351.5 K"),
    benzene: _points("278.64 K", "353.3 K"),
    methane: _points("90.6 K", "111 K"),
    hydrogen: _points("13.81 K", "20.28 K"),
    nitrogen: _points("63.15 K", "77.36 K"),
    oxygen: _points("54.36 K", "90.2 K"),
    chlorine: _points("171.65 K", "239.11 K"),
    bromine: _points("265.95 K", "331.95 K"),
    molecule(He): _points("0.95 K", "4.22 K"),
    molecule(Hg): _points("234.32 K", "629.88 K"),
    molecule(Na): _points("370.95 K", "1156 K"),
    molecule(Al): _points("933.437 K", "2792 K"),
    molecule(Fe): _points("1811 K", "3134 K"),
    molecule(Cu): _points("1357.77 K", "2835 K"),
    molecule(Au): _points("1337.33 K", "3129 K"),
    molecule(Pb): _points("600.61 K", "2022 K"),
}


def points(substance):
    """The melting and boiling points of a substance at one atmosphere."""
    for known, found in _SUBSTANCES.items():
        if known == substance:
            return found
    raise ChemError(f"the melting and boiling points of {substance} are not listed")


def state(substance, temperature=_ROOM):
    """Whether a substance is `solid`, `liquid`, or `gas` at one atmosphere.

    Without a temperature, this means 298.15 K. Exactly at the melting or boiling point
    two states exist side by side, so there is no single answer.
    """
    known = points(substance)
    if temperature in (known.melts, known.boils):
        raise ChemError(f"{substance} is between two states at {temperature}")
    if temperature < known.melts:
        return solid
    return liquid if temperature < known.boils else gas


def vapour_pressure(temperature, substance):
    """The pressure at which a liquid boils at this temperature (Clausius-Clapeyron)."""
    known = points(substance)

    # It boils at one atmosphere at its boiling point, and the pressure grows
    # from there.
    return _ATMOSPHERE * exp(known.boiling_heat / _R * (1 / known.boils - 1 / temperature))


def boiling_point(pressure, substance):
    """The temperature at which a liquid boils at this pressure."""
    known = points(substance)
    return 1 / (1 / known.boils - _R / known.boiling_heat * log(pressure / _ATMOSPHERE))


def _near_boiling(pressure, temperature, substance):
    """The temperature is within 5% of the boiling point at one atmosphere."""
    boils = points(substance).boils
    return abs(temperature - boils) < boils / 20


@law(
    when=_near_boiling,
    source=(
        "Arovas, Thermodynamics and Statistical Mechanics, §2.11, Phase Transitions and Phase "
        "Equilibria"
    ),
)
def clausius_clapeyron(pressure, temperature, substance):
    """The vapour pressure of a liquid rises steeply with temperature.

    Approximate: within 2% for water in this range. It treats the vapour as an ideal gas, and
    the heat of boiling as fixed.
    """
    expected = vapour_pressure(temperature, substance)
    return abs(pressure - expected) < expected / 50


def _a_sample(heat, sample_mass, heat_per_mass):
    """The sample has a mass above zero."""
    return sample_mass > 0 * sample_mass


@law(when=_a_sample, source="OpenStax Physics, §11.3, Phase Change and Latent Heat")
def latent_heat(heat, sample_mass, heat_per_mass):
    """Melting or boiling takes heat in proportion to mass, and the temperature stays put."""
    return agrees(heat, sample_mass * heat_per_mass)


@theorem
def water_is_liquid_in_a_room():
    """In a room, water is a liquid, iron a solid, and oxygen a gas."""
    return state(H - O - H) == liquid and state(Fe) == solid and state(oxygen) == gas


@theorem
def mercury_and_bromine_are_the_liquid_elements():
    """Of the elements listed here, only bromine and mercury are liquid in a
    room.
    """
    elements = (hydrogen, He, nitrogen, oxygen, chlorine, bromine, Na, Al, Fe, Cu, Au, Hg, Pb)
    return [str(x) for x in elements if state(x) == liquid] == ["Br2", "Hg"]


@theorem
def water_freezes_and_boils():
    """Water is ice at -10 degrees Celsius and steam at 110."""
    cold, hot = quantity("263 K"), quantity("383 K")
    return state(water, cold) == solid and state(water, hot) == gas


@theorem
def water_follows_clausius_clapeyron():
    """Measured vapour pressures, from OpenStax, Chemistry 2e, appendix E."""
    # Degrees Celsius, and the pressure at which water boils at that
    # temperature.
    table = {"85": "57808 Pa", "90": "70101 Pa", "95": "84513 Pa", "100": "101325 Pa"}
    return all(
        clausius_clapeyron(
            quantity(pressure), exact(celsius) * quantity("1 K") + quantity("273.15 K"), water
        )
        for celsius, pressure in table.items()
    )


@theorem
def far_from_boiling_the_rule_does_not_apply():
    """In a room, 75 degrees below its boiling point, water lies outside the
    range of the rule.
    """
    return not clausius_clapeyron.applies(quantity("3173 Pa"), _ROOM, water)


@theorem
def water_boils_at_about_90_degrees_under_70_kilopascals():
    """Such a pressure is found about 3 km above the sea."""
    return abs(boiling_point(quantity("70.1 kPa"), water) - quantity("363.0 K")) < quantity("0.2 K")


@theorem
def liquid_and_vapour_are_in_balance_on_the_line():
    """On the line, `thermodynamics` finds that boiling changes no Gibbs energy."""
    warm, known = quantity("363 K"), points(water)

    # At the boiling point, the heat of boiling over the temperature is the gain
    # in entropy.
    entropy = known.boiling_heat / known.boils

    # A vapour at less than one atmosphere is thinner, and has more entropy,
    # by R ln(1 atm / p).
    thinner = _R * log(vapour_pressure(warm, water) / _ATMOSPHERE)
    return agrees(
        _thermodynamics.gibbs_change(known.boiling_heat, warm, entropy - thinner),
        quantity("0 J/mol"),
    )


@theorem
def boiling_takes_far_more_heat_than_warming():
    """Boil a kilogram of water, or warm it from freezing to boiling at 4.184 J/(g K)."""
    sample = quantity("1 kg")
    boil = points(water).boiling_heat * _matter.moles(water, sample)

    # Warm it by 100 K, at the specific heat of water, 4.184 J per gram per
    # kelvin.
    warm = sample * quantity("4.184 J g^-1 K^-1") * quantity("100 K")

    # The heat of boiling per gram: 40.656 kJ per mole, over 18.015 g, the mass
    # of a mole of water.
    return latent_heat(boil, sample, quantity("40656 J/mol") / quantity("18.015 g/mol")) and (
        5 * warm < boil < 6 * warm
    )


@theorem
def fuels_and_solvents_are_what_we_know_them_as():
    """Methane is a gas, and ethanol and benzene are liquids. Benzene freezes on a cold day."""
    return (
        state(methane) == gas
        and state(ethanol) == state(benzene) == liquid
        and state(benzene, quantity("273 K")) == solid
    )


@theorem
def a_wrong_vapour_pressure_is_refused():
    """Water at 90 degrees does not have the vapour pressure it has at 85."""
    return not clausius_clapeyron(quantity("57808 Pa"), quantity("363.15 K"), water)


@theorem
def a_sample_must_have_a_mass():
    """A sample with no mass, or a negative one, is refused, not found to take no heat."""
    heat, per_mass = quantity("334 kJ"), quantity("334 kJ/kg")
    return latent_heat.applies(heat, quantity("1 kg"), per_mass) and not any(
        latent_heat.applies(heat, mass, per_mass) for mass in (quantity("0 kg"), quantity("-1 kg"))
    )
