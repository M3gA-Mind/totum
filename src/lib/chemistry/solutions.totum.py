"""Things dissolved in water: Henry, Raoult, solubility products, and the colligative properties.

A solute lowers the chemical potential of its solvent, and that one fact gives the lowered vapour
pressure, the raised boiling point, the lowered freezing point, and osmotic pressure. The formulas
for the last two are held against a count of the ways to arrange solute and solvent. Ions shield one
another, which the Debye-Hueckel law says only in the dilute limit.

A solute that takes in light leaves less of it the more is dissolved (Beer and Lambert). That is
held against light that goes through one layer of molecules after another, and not against a
measurement.
"""

# `comb(n, k)` counts the ways to choose k places out of n.
from math import comb as _comb

use("sources")

# Other programs of the library: constants, equilibrium, phases of matter,
# `simulation` (for the middle of a number's bounds), and thermodynamics.
_constants = use("constants")
_counting = use("counting")
_equilibrium = use("equilibrium")
_phases = use("phases")
_scattering = use("photon_scattering")
_simulation = use("simulation")
_thermodynamics = use("thermodynamics")

# The gas constant; 25 C; one atmosphere; the standard concentration of
# 1 mol/L; and none at all.
_R = _constants.gas_constant
_ROOM = quantity("298.15 K")
_ATMOSPHERE = quantity("1 atm")
_STANDARD = quantity("1 mol/L")
_NONE = quantity("0 mol/L")

# How many places a lattice of solvent has, when the ways to arrange a
# solution are counted below. Chosen, not measured.
_SITES = 100_000

# Water at 25 C. Density: NISTIR 5078 (IAPWS-95), table 1. Relative permittivity: Fernandez et al.,
# J. Phys. Chem. Ref. Data 26, 1125 (1997), table 7, 78.41 at 298.14 K; four earlier formulations
# gave 78.38 to 78.47, and the bound covers that spread.
_WATER_DENSITY = quantity("997.00 kg/m^3")
# Fernandez et al. 1997, table 7
_PERMITTIVITY = measured("78.41(3)", "fernandez-1997")
# Heats of fusion: water from OpenStax, Chemistry 2e, section 10.3; benzene from the NIST
# Chemistry WebBook (Domalski and Hearing 1996). Both are measured and give no uncertainty, so each
# is taken as one unit in its last digit.
# OpenStax Chemistry 2e, section 10.3
_FUSION = {
    water: measured("6.01(1) kJ/mol", "openstax-chemistry-2e"),
    benzene: measured("9.87(1) kJ/mol", "nist-webbook"),
}


def _above_zero(**values):
    """Refuse a temperature, a count, or a solubility product that is zero or less."""
    for name, value in values.items():
        if not value > 0 * value:
            raise ChemError(f"the {name} must be above zero: it is {value}")


def _quantity_in(unit, **values):
    """Refuse a plain number, or a quantity of another kind, where a quantity in `unit` is due."""
    # Adding nothing of the unit fails unless the value is of the same kind.
    for name, value in values.items():
        try:
            value + 0 * quantity("1 " + unit)
        except ChemError, TypeError:
            raise ChemError(f"the {name} must be a quantity in {unit}: it is {value}") from None


def _not_below_zero(**values):
    """Refuse an amount of solute, or an ionic strength, that is less than none."""
    for name, value in values.items():
        if value < 0 * value:
            raise ChemError(f"the {name} cannot be below zero: it is {value}")


def _fusion_heat(solvent):
    """The listed heat of fusion of a solvent; any other solvent is refused."""
    for known, heat in _FUSION.items():
        if known == solvent:
            return heat
    raise ChemError(f"the heat of fusion of {solvent} is not listed: use water or benzene")


def _molar_mass(solvent):
    """The mass of one mole of a species, in g/mol."""
    return mass(solvent) * quantity("1 g/mol")


def _mostly_solvent(solution_pressure, pure_pressure, solvent_fraction):
    """The solvent is more than nine tenths of the molecules, and at most all of them."""
    return exact("9/10") < solvent_fraction <= 1


@law(
    when=_mostly_solvent,
    source="OpenStax Chemistry 2e, §11.4, Colligative Properties (Raoult's law)",
    source="OpenStax Chemistry 2e, §11.4, Colligative Properties (Raoult's law)",
)
def raoult(solution_pressure, pure_pressure, solvent_fraction):
    """A solvent's vapour pressure falls in proportion to its share of the molecules.

    Approximate: the lowering is right to a fifth. It treats solute and solvent as alike in how
    they pull on each other, so it fails for strongly interacting mixtures.
    """
    # Raoult's lowering, the solute's share of the pure vapour pressure, is
    # held to within a fifth of itself.
    lowering = pure_pressure - solvent_fraction * pure_pressure
    return abs(pure_pressure - solution_pressure - lowering) <= lowering / 5


def _share_of_water(solute_per_kg):
    """The share of the molecules that are water, with this solute per kg."""
    _not_below_zero(solute_per_kg=solute_per_kg)

    # How many moles of water there are in one kilogram of it.
    moles = 1 / _molar_mass(water).to("kg/mol")
    return moles / (moles + solute_per_kg.to("mol/kg"))


def boiling_point_of_solution(solute_per_kg):
    """Where a solution of a nonvolatile solute in water boils: its vapour pressure meets 1 atm."""
    # For the solution to reach 1 atm, pure water must reach 1 atm over its
    # share.
    return _phases.boiling_point(_ATMOSPHERE / _share_of_water(solute_per_kg), water)


def boiling_constant():
    """The rise in the boiling point of water per mol/kg of solute: R T^2 M / (heat of boiling)."""
    known = _phases.points(water)
    return _R * known.boils**2 * _molar_mass(water) / known.boiling_heat


def freezing_constant(solvent):
    """The drop in a freezing point per mol/kg of solute: R T^2 M / (heat of fusion)."""
    melts = _phases.points(solvent).melts
    return _R * melts**2 * _molar_mass(solvent) / _fusion_heat(solvent)


def _counted_ratio(solvents, solutes):
    """How many more arrangements there are with one more solvent molecule on the lattice.

    `solvents` and `solutes` molecules sit on sites, one to a site, in `comb(solvents + solutes,
    solutes)` ways. Its logarithm, times kT, is the entropy that a solvent molecule gains by being
    in the mix, and so the chemical potential it loses. The ratio of the two counts,
    `comb(n, k) / comb(n - 1, k)`, is `n / (n - k)`, here (solvents + solutes) / solvents, and
    that is used so that `solutes` need not be a whole number: rounded to one, a solute of
    0.001 mol/kg on 100,000 sites (1.8 molecules) was 11% off.
    """
    return exact(solvents + solutes) / solvents


def _counted_freezing_drop(solvent, molality):
    """Find where ice and a counted solution have the same chemical potential.

    Ice and the pure liquid differ in Gibbs energy by the heat of fusion less T times its
    entropy, as `thermodynamics` gives it. The liquid in a lattice of 100,000 solvent molecules is
    lower by kT times the log of the count ratio. The two meet where an interval, halved 30
    times, closes.

    The heat of fusion is taken at the middle of its bounds, so the bounds do not cover the
    gap between this and the formula. The count is exact for any number of solute molecules.
    """
    _not_below_zero(molality=molality)
    heat, melts = _simulation.middle(_fusion_heat(solvent)), _phases.points(solvent).melts

    # Solute molecules for each 100,000 of solvent: molality times the kg in a
    # mole of solvent.
    solutes = molality.to("mol/kg") * mass(solvent) / 1000 * _SITES
    mixing = log(_counted_ratio(_SITES, solutes))

    # The answer lies between half the melting point and the melting point.
    # Where melting still costs more than mixing gains, ice wins, so the
    # solution freezes above that temperature.
    low, high = melts / 2, melts
    for _ in range(30):
        halfway = (low + high) / 2
        ice_to_liquid = _thermodynamics.gibbs_change(heat, halfway, heat / melts)
        if ice_to_liquid - _R * halfway * mixing > 0 * heat:
            low = halfway
        else:
            high = halfway
    return melts - (low + high) / 2


def _dilute_solute(solvent, molality):
    """The solute is under 2% of the molecules."""
    _quantity_in("mol/kg", molality=molality)

    # Solute per mole of solvent is the molality times its g/mol over 1000,
    # so under 2% is under 20 here.
    return molality.to("mol/kg") * mass(solvent) < 20


@reduction(
    of=_counted_freezing_drop,
    # A solvent and a molality: some inside the range, two at its edge, and one
    # so dilute that only 1.8 solute molecules sit on the lattice.
    tried=[
        (water, quantity("0.1 mol/kg")),
        (water, quantity("1 mol/kg")),
        (benzene, quantity("0.1 mol/kg")),
        (benzene, quantity("0.25 mol/kg")),
        (water, quantity("1.11 mol/kg")),  # the edge
        (benzene, quantity("0.255 mol/kg")),  # the edge
        (water, quantity("0.001 mol/kg")),
    ],
    within=exact("0.03"),
    when=_dilute_solute,
)
def freezing_drop(solvent, molality):
    """A solute lowers the freezing point in proportion to its molality.

    Approximate: the count gives less, by 0.2% for 0.1 mol/kg in water, 1.6% for 1 mol/kg, and
    8% for 5 mol/kg, which is outside the range.
    """
    _not_below_zero(molality=molality)

    # The drop is Kf times the molality.
    return freezing_constant(solvent) * molality


def _counted_osmotic_pressure(concentration, temperature):
    """Push pure water until its chemical potential matches the counted solution's.

    Pure water gains its molar volume times the pressure. The solution is lower by kT times the
    log of the count ratio on 100,000 sites, with the solute per litre of water. The pressure that
    evens them is kT over the molar volume times that log. The density is that of 25 C.
    """
    _not_below_zero(concentration=concentration)
    _above_zero(temperature=temperature)

    # The volume of a mole of water, and the solute molecules for each
    # 100,000 of water.
    volume = _molar_mass(water) / _WATER_DENSITY
    solutes = concentration.to("mol/L") * volume.to("L/mol") * _SITES
    return _R * temperature / volume * log(_counted_ratio(_SITES, solutes))


def _dilute_in_water(concentration, temperature):
    """The solute is under 2% of the molecules: under 1.1 mol per litre of water."""
    _quantity_in("mol/L", concentration=concentration)

    # A litre of water is about 55.5 mol, and 2% of that is 1.1 mol.
    return concentration.to("mol/L") < exact("1.1")


@reduction(
    of=_counted_osmotic_pressure,
    # A concentration and a temperature, from 0 C to 350 K, up to the edge.
    tried=[
        (quantity("0.1 mol/L"), quantity("273.15 K")),
        (quantity("0.5 mol/L"), quantity("310 K")),
        (quantity("1 mol/L"), quantity("298.15 K")),
        (quantity("1.099 mol/L"), quantity("273.15 K")),  # the edge
        (quantity("0.001 mol/L"), quantity("350 K")),
    ],
    within=exact("0.012"),
    when=_dilute_in_water,
)
def osmotic_pressure(concentration, temperature):
    """The pressure that stops water crossing a membrane is the solute's, as if it were a gas.

    This is van 't Hoff's c R T, with c per litre of solvent. Approximate: the count gives less,
    by 0.09% for 0.1 mol/L and 0.9% for 1 mol/L, and 1.0% at the edge of the range, whatever
    the temperature, so `within` is 1.2 times that.
    """
    _not_below_zero(concentration=concentration)
    _above_zero(temperature=temperature)

    # As the ideal gas law, P = n R T / V, with n / V the concentration.
    return concentration * _R * temperature


def _dilute_gas(concentration, pressure, constant):
    """The dissolved gas is under 0.1 mol/L, which is under 0.2% of the molecules."""
    return concentration < quantity("0.1 mol/L")


@law(
    when=_dilute_gas,
    source="OpenStax Chemistry 2e, §11.3, Solubility (Henry's law)",
    source="OpenStax Chemistry 2e, §11.3, Solubility (Henry's law)",
)
def henry(concentration, pressure, constant):
    """The amount of a gas that dissolves is in proportion to its pressure above the liquid.

    Approximate: to a twentieth, about as close as the data here can test, since a table that
    gives 9.1 mg/L is good to 1% at best. It fails if the gas reacts with the solvent, as
    ammonia does.
    """
    # The amount dissolved is Henry's constant times the pressure, to 5%.
    return abs(concentration - constant * pressure) < concentration / 20


def _off_by(strength, weight):
    """How far a product of concentrations is from the product of activities, as a share.

    `strength` is an ionic strength in mol/L (water at 25 C, so that mol/L is mol/kg over the
    density), and `weight` is the sum of (count times charge squared) over the ions that the
    product holds. By the law of Debye and Hueckel as `activity_coefficient` has it, the product
    of activities is that of concentrations times exp(-weight) times (Bjerrum length) kappa / 2,
    so this is the exponential's inverse less one. The law is itself a limit, good to 2% only
    where `debye_hueckel` says so, and the share is read from it as a measure and not as a fact.
    """
    # mol/L to mol/kg: 1 mol/L is 1000 mol/m^3, over the kg in a m^3 of water.
    molal = strength / _STANDARD * quantity("1000 mol/m^3") / _WATER_DENSITY

    # The charge product is the weight, and the other charge is taken as 1.
    return 1 / activity_coefficient(molal, weight, 1) - 1


def _strength_and_weight(r, concentrations):
    """The ionic strength of the solution, and the weight of the ions that `r` makes or uses."""
    # Ionic strength: half the sum of each concentration times its charge
    # squared. Neutral species add nothing.
    seen = [(s, c) for s, c in concentrations.items()]
    strength = sum((c * charge(s) ** 2 for s, c in seen), 0 * _STANDARD) / 2

    # The weight: each species of the reaction, its count times its charge
    # squared.
    ions = {**r.reactants.amounts, **r.products.amounts}
    return strength, sum(n * charge(s) ** 2 for s, n in ions.items())


def _dilute_ions(r, concentrations, ksp):
    """Concentrations stand in for activities to a fifth, by the law of Debye and Hueckel.

    That needs the ionic strength, counted with the charges, to be small, and the more so for
    the ions of the salt that has a charge above one: for silver chloride it is under 0.006 mol/L.
    """
    strength, weight = _strength_and_weight(r, concentrations)

    # In range while concentrations are less than a fifth from activities.
    return strength >= 0 * _STANDARD and _simulation.middle(_off_by(strength, weight)) < exact(
        "1/5"
    )


@law(
    when=_dilute_ions,
    source="OpenStax Chemistry 2e, §15.1, Precipitation and Dissolution (solubility product)",
    source="OpenStax Chemistry 2e, §15.1, Precipitation and Dissolution (solubility product)",
)
def solubility_product(r, concentrations, ksp):
    """In a saturated solution, the ion product of a sparingly soluble salt is its constant.

    Pass the salt dissolving, with the solid at 1 mol/L, since a pure solid has no say.
    Approximate: to a fifth, because it uses concentrations and not activities. The range is
    that of the law of Debye and Hueckel in `activity_coefficient`, which is not exact itself.
    """
    # The product of the concentrations, each to the power of its count.
    quotient = _equilibrium.reaction_quotient(r, concentrations)
    return abs(quotient / ksp - 1) < exact("1/5")


def _root(ksp, cations, anions, extra):
    """The solubility, in mol/L as a number, for a constant `ksp` that is exact.

    The product of the ions grows with the amount dissolved, so the amount is found between two
    ends. The ends start at 1 and double or halve until they have a factor of two between them
    and the product is below `ksp` at the lower and not below it at the upper. Then the interval
    is halved 40 times, which settles the root to 1e-12 of itself, however small or large it is.
    """
    high = exact(1)

    def below(amount):
        """Whether the ion product, with `amount` dissolved, is below `ksp`."""
        return (cations * amount) ** cations * (anions * amount + extra) ** anions < ksp

    # Double the upper end until it is too much; halve the lower until it is
    # too little.
    while below(high):
        high *= 2
    low = high / 2
    while not below(low):
        high, low = low, low / 2

    # Then halve the interval 40 times, keeping the root inside it.
    for _ in range(40):
        middle = (low + high) / 2
        if below(middle):
            low = middle
        else:
            high = middle
    return (low + high) / 2


def solubility(ksp, cations, anions, added=_NONE):
    """How much of a salt dissolves, in mol/L, when some of its anion is already there.

    Each formula unit gives `cations` and `anions` ions. This solves (cations s)^cations
    (anions s + added)^anions = ksp by halving an interval that it first finds around the root,
    so the answer is good to 1e-12 of itself for any constant above zero, such as 1e-38 (1e-19
    mol/L). If `ksp` has bounds, each of them is carried: the answer is found at the middle and
    moved by the slope between the two ends of the bound, which holds if the slope is steady
    across it. The constant has no unit, since each concentration in it is taken over 1 mol/L.
    """
    _counting.no_truth_values(cations=cations, anions=anions)
    if isinstance(ksp, Quantity) and ksp.dimension != pi.dimension:
        raise ChemError(
            f"the solubility constant must have no unit: it is {ksp}; "
            "divide each concentration in it by 1 mol/L"
        )
    _above_zero(ksp=ksp, cations=cations, anions=anions)
    _not_below_zero(added=added)

    # Solve at the middle of the constant, with concentrations over 1 mol/L.
    extra = added / _STANDARD
    centre = _simulation.middle(ksp)
    answer = _root(centre.value if hasattr(centre, "value") else centre, cations, anions, extra)

    # A constant with bounds: carry them with the slope between its two ends.
    spread = getattr(ksp, "error", 0)
    if spread:
        slope = (
            _root(ksp.most, cations, anions, extra) - _root(ksp.least, cations, anions, extra)
        ) / (ksp.most - ksp.least)
        return (answer + slope * (ksp - centre)) * _STANDARD
    return answer * _STANDARD


def _dilute_salt(dissolved, ksp, cations, anions, added, cation_charge, anion_charge):
    """Concentrations stand in for activities to a tenth, by the law of Debye and Hueckel.

    That counts the ions of the salt and those of the added salt, which has a single charge on its
    other ion. For silver chloride the ionic strength must be under 0.0017 mol/L, and it is less
    for charges above one. A charge may be given with its sign or as a size. Neither may be zero,
    and those of one formula unit must cancel.
    """
    _counting.no_truth_values(
        cations=cations, anions=anions, cation_charge=cation_charge, anion_charge=anion_charge
    )
    # Only sizes count; a formula unit must have as much plus as minus.
    cation_charge, anion_charge = abs(cation_charge), abs(anion_charge)
    if cation_charge == 0 or cations * cation_charge != anions * anion_charge:
        return False

    # The ions of the salt, the added anions, and their partners of charge one,
    # as many as each added anion's charge.
    strength = (
        cations * dissolved * cation_charge**2
        + anions * dissolved * anion_charge**2
        + added * (anion_charge**2 + anion_charge)
    ) / 2

    # In range while concentrations are less than a tenth from activities.
    weight = cations * cation_charge**2 + anions * anion_charge**2
    return strength >= 0 * _STANDARD and _simulation.middle(_off_by(strength, weight)) < exact(
        "1/10"
    )


@law(
    when=_dilute_salt,
    source="OpenStax Chemistry 2e, §15.1, Precipitation and Dissolution (common ion effect)",
    source="OpenStax Chemistry 2e, §15.1, Precipitation and Dissolution (common ion effect)",
)
def common_ion_effect(dissolved, ksp, cations, anions, added, cation_charge, anion_charge):
    """A salt dissolves less in water that already holds one of its ions.

    The ion product still equals the constant, so the new ions must come out of the old ones.
    Approximate: to a tenth, because concentrations stand in for activities. Give the charge of
    each ion; `added` is of the anion, with a partner that has one charge.
    """
    # What dissolves when the ion product equals the constant, to a tenth.
    expected = solubility(ksp, cations, anions, added)
    return abs(dissolved - expected) < expected / 10


def absorbing_area(absorptivity):
    """The area within which one molecule stops light, from the molar absorptivity.

    Chemists count in powers of ten and in moles: the share of light that a solution lets through is
    10^-(absorptivity times concentration times length).
    """
    _quantity_in("L mol^-1 cm^-1", absorptivity=absorptivity)
    return log(10) * absorptivity / _constants.avogadro


def _layer():
    """How thick one layer of water is: the side of the cube that each molecule has to itself."""
    room = _molar_mass(water) / _WATER_DENSITY / _constants.avogadro
    return exp(log(room / quantity("1 nm^3")) / 3) * quantity("1 nm")


def _stopped_by_a_layer(concentration, absorptivity):
    """The share of the light that the molecules of the solute in one layer stop."""
    in_layer = concentration * _constants.avogadro * _layer()
    return in_layer * absorbing_area(absorptivity)


def _light_layer_by_layer(concentration, length, absorptivity):
    """Send light through a solution one layer of molecules after another.

    In each layer, the molecules of the solute stop the share of the light that falls on them. They
    lie side by side, so nothing shades them but the layers before.
    """
    digits = 10**40
    stopped = _simulation.middle(_stopped_by_a_layer(concentration, absorptivity)).value
    passes = digits - int(stopped * digits)
    layers = int(_simulation.middle(length / _layer()).value)

    # What passes one layer after another is a product. Square it to go through twice as many.
    left = digits
    while layers:
        if layers % 2:
            left = left * passes // digits
        passes, layers = passes * passes // digits, layers // 2
    return exact(left) / digits


def _clear_enough(concentration, length, absorptivity):
    """The solute is under 2% of the molecules, a layer of molecules stops under a thousandth of the
    light, and at least a ten-thousandth gets through.
    """
    return (
        concentration < quantity("1.1 mol/L")
        and _stopped_by_a_layer(concentration, absorptivity) < exact("0.001")
        and absorbance(concentration, length, absorptivity) <= 4
    )


def absorbance(concentration, length, absorptivity):
    """How many powers of ten a solution weakens light by. It has no unit."""
    _not_below_zero(concentration=concentration, length=length, absorptivity=absorptivity)
    return absorptivity * concentration * length


@reduction(
    of=_light_layer_by_layer,
    # A concentration, a length, and an absorptivity, which are chosen and not measured.
    tried=[
        (quantity("0.0001 mol/L"), quantity("1 cm"), quantity("10000 L mol^-1 cm^-1")),
        (quantity("0.00001 mol/L"), quantity("1 cm"), quantity("100000 L mol^-1 cm^-1")),
        (quantity("1 mol/L"), quantity("2 cm"), quantity("2 L mol^-1 cm^-1")),
        # Near the edge: a strong dye, so much of it that a hair's width stops most of the light.
        (quantity("0.1 mol/L"), quantity("4 um"), quantity("100000 L mol^-1 cm^-1")),
    ],
    within=exact("0.005"),
    when=_clear_enough,
)
def light_through(concentration, length, absorptivity):
    """The share of light of one colour that gets through a solution (Beer and Lambert).

    It falls by the same factor for each length, and for each amount dissolved: 10^-(e c L).
    Approximate: each molecule stops light on its own. Not covered are molecules that pair up or
    react as there are more of them, light that is scattered and not taken in, and light of many
    colours.
    """
    return exp(-log(10) * absorbance(concentration, length, absorptivity))


def dissolved(share, length, absorptivity):
    """The concentration of a solute, from the share of light that gets through."""
    if not 0 < share <= 1:
        raise ChemError(f"a share of light is above 0 and at most 1: it is {share}")
    return -log(share) / log(10) / (absorptivity * length)


def _bjerrum_length():
    """How near two charges can come before their repulsion equals the thermal energy."""
    # e^2 / (4 pi epsilon_0 epsilon_r k T), in water at 25 C.
    return _constants.elementary_charge**2 / (
        4 * pi * _constants.vacuum_permittivity * _PERMITTIVITY * _constants.boltzmann * _ROOM
    )


def bjerrum_length():
    """The Bjerrum length of water at 25 C, e^2 / (4 pi eps0 eps_r k T), about 0.714 nm.

    It is how near two single charges can come before their repulsion equals kT. Charges of z+
    and z- have the same energy at z+ z- times as far: that is the distance of an ion pair.
    """
    return _bjerrum_length()


def activity_coefficient(ionic_strength, z_plus, z_minus):
    """The mean activity coefficient of a salt in water at 25 C (Debye-Hueckel).

    Each ion gathers a cloud of opposite charge, of thickness 1/kappa, with kappa^2 = 8 pi
    (Bjerrum length) N_A (density) (ionic strength). The cloud lowers the ion's energy by
    (charge product) (Bjerrum length) kappa / 2, in units of kT.
    """
    _counting.no_truth_values(z_plus=z_plus, z_minus=z_minus)
    _not_below_zero(ionic_strength=ionic_strength)

    # kappa from the formula above; the density turns mol/kg into mol/m^3.
    length = _bjerrum_length()
    kappa = sqrt(8 * pi * length * _constants.avogadro * _WATER_DENSITY * ionic_strength)
    return exp(-abs(z_plus * z_minus) * length * kappa / 2)


def _dilute_electrolyte(gamma, ionic_strength, z_plus, z_minus):
    """Charges multiply to at most 2, and that times the ionic strength is at most 0.006 mol/kg."""
    product = abs(z_plus * z_minus)
    return product <= 2 and product * ionic_strength <= quantity("0.006 mol/kg")


@law(
    when=_dilute_electrolyte,
    source=(
        "Wikipedia, Debye–Hückel theory, "
        "https://en.wikipedia.org/wiki/Debye%E2%80%93H%C3%BCckel_equation, read on "
        "2026-12-20"
    ),
    source=(
        "Wikipedia, Debye-Hückel theory, "
        "https://en.wikipedia.org/wiki/Debye%E2%80%93H%C3%BCckel_equation, read on "
        "2026-12-20"
    ),
)
def debye_hueckel(gamma, ionic_strength, z_plus, z_minus):
    """Ions in a very dilute solution are less active than their concentration says.

    Approximate: to 2%, for salts of one charge on each ion up to 0.006 mol/kg, and for salts with
    a charge of two on one ion up to 0.003 mol/kg (CRC Handbook data for 1:1, 2:1 and 1:2 salts
    differ from it by at most 1.5% there). The error grows with the charges and the strength: at
    0.01 mol/kg it is 1.5% for sodium chloride and 2.2% for hydroiodic acid, and the law reads 11%
    low for sodium chloride at 0.1 mol/kg. Salts with a charge of two on both ions were not checked.
    """
    _counting.no_truth_values(z_plus=z_plus, z_minus=z_minus)
    # The measured coefficient matches the limiting law to 2%.
    expected = activity_coefficient(ionic_strength, z_plus, z_minus)
    return abs(gamma - expected) < expected / 50


_PURE_VAPOUR = quantity("3169.9 Pa")  # water at 25 C, NISTIR 5078, table 1


@theorem
def a_solute_lowers_the_vapour_pressure_by_its_share():
    """One mole in a kilogram of water leaves 98.2% of the molecules, so 56 Pa less at 25 C."""
    share = _share_of_water(quantity("1 mol/kg"))
    right = _PURE_VAPOUR * share

    # Twice the lowering fails the law, and so does none; half solute is out
    # of its range.
    return (
        quantity("55 Pa") < _PURE_VAPOUR - right < quantity("57 Pa")
        and not raoult(_PURE_VAPOUR - 2 * (_PURE_VAPOUR - right), _PURE_VAPOUR, share)
        and not raoult(_PURE_VAPOUR, _PURE_VAPOUR, share)
        and not raoult.applies(_PURE_VAPOUR / 2, _PURE_VAPOUR, exact("1/2"))
    )


@theorem
def the_count_of_arrangements_has_the_ratio_the_reductions_use():
    """For whole numbers the ratio of the two counts is (solvents + solutes) / solvents."""
    # Checked against the counts themselves, for a few sizes of lattice.
    return all(
        _counted_ratio(n, k) == exact(_comb(n + k, k)) / _comb(n - 1 + k, k)
        for n, k in ((10, 3), (100, 7), (1000, 1))
    )


@theorem
def solute_below_zero_and_a_solvent_fraction_above_one_are_refused():
    """A negative molality gave a freezing rise, and a fraction over one passed Raoult's range."""
    # Four requests with a value below zero; each must be refused, saying so.
    refused = 0
    for ask in (
        lambda: freezing_drop.formula(water, quantity("-1 mol/kg")),
        lambda: osmotic_pressure.formula(quantity("1 mol/L"), quantity("-300 K")),
        lambda: solubility(quantity("0"), 1, 1),
        lambda: activity_coefficient(quantity("-0.001 mol/kg"), 1, 1),
    ):
        try:
            ask()
        except ChemError as error:
            refused += "below zero" in str(error) or "above zero" in str(error)
    return refused == 4 and not raoult.applies(_PURE_VAPOUR, _PURE_VAPOUR, exact("11/10"))


@theorem
def water_boils_half_a_degree_higher_per_mole_per_kilogram():
    """With `phases`, a solution boils where Raoult's law gives it one atmosphere.

    Measured: Kb = 0.512 K kg/mol, OpenStax, Chemistry 2e, table 11.2.
    """
    # One mole of solute in a kilogram of water, against pure water at 100 C.
    molal = quantity("1 mol/kg")
    hotter = boiling_point_of_solution(molal)
    pure = quantity("373.15 K")
    # OpenStax Chemistry 2e, table 11.2
    table = measured("512(1)e-3 K kg mol^-1", "openstax-chemistry-2e")
    share = _share_of_water(molal)

    # The solution boils where Raoult says, not at 100 C, and the rise and the
    # constant both match the table.
    return (
        raoult(_ATMOSPHERE, _phases.vapour_pressure(hotter, water), share)
        and not raoult(_ATMOSPHERE, _phases.vapour_pressure(pure, water), share)
        and abs(hotter - pure - table * molal) < quantity("0.01 K")
        and abs(boiling_constant() - table) < quantity("0.01 K kg mol^-1")
    )


@theorem
def freezing_constants_follow_from_the_heat_of_fusion():
    """Measured: Kf is 1.86 for water and 5.12 for benzene, OpenStax, Chemistry 2e, table 11.2.

    The heats of fusion are from calorimetry, so the constants are not worked backwards.
    """
    # OpenStax Chemistry 2e, table 11.2
    water_kf = measured("186(1)e-2 K kg mol^-1", "openstax-chemistry-2e")
    # OpenStax Chemistry 2e, table 11.2
    benzene_kf = measured("512(1)e-2 K kg mol^-1", "openstax-chemistry-2e")

    # Both constants agree; 0.1 mol/kg in water freezes 0.186 K lower; at
    # 5 mol/kg the count is over 5% off, and the law is out of range.
    return (
        agrees(freezing_constant(water), water_kf)
        and agrees(freezing_constant(benzene), benzene_kf)
        and abs(freezing_drop(water, quantity("0.1 mol/kg")) - quantity("0.186 K"))
        < quantity("0.001 K")
        and freezing_drop.gap(water, quantity("5 mol/kg")) > exact("1/20")
        and not freezing_drop.applies(water, quantity("5 mol/kg"))
    )


@theorem
def seawater_freezes_a_tenth_less_than_ideal():
    """Counting every dissolved particle gives a drop of 2.12 K.

    The count is 1.160581 mol/kg for seawater of practical salinity 35 (IAPWS R13-08, 2008). That is
    its Reference Composition, whose sea salt weighs 31.404 g/mol on average, counted as ions and
    the two neutral molecules B(OH)3 and CO2, with no ion pairs. It is a stoichiometric count, not a
    measurement.

    Measured: 1.922 K at practical salinity 35, UNESCO technical paper 44, 1983, p. 29, which
    is Millero's fit to the measurements of Doherty and Kester (1974), good to 3 mK. Ions pull
    on one another, and the ionic strength is at least half the molality, far above the range of
    the Debye-Hueckel law.
    """
    # The particles of seawater per kg of water, and the drop that the count
    # of arrangements gives for them.
    molal = quantity("1.160581 mol/kg")
    ideal = freezing_drop.raw(water, molal)
    drop = measured("1922(3)e-3 K", "unesco-technical-paper-44")

    # The ideal drop is 5 to 15% too large; both laws are out of range here.
    return (
        exact("1.05") * drop < ideal < exact("1.15") * drop
        and not freezing_drop.applies(water, molal)
        and not debye_hueckel.applies(exact("0.9"), quantity("0.58 mol/kg"), 1, 1)
    )


def _sugar(grams_per_100g, atmospheres):
    """A measured pressure, and the solute per litre of water, for sucrose at 0 C."""
    # Grams per 100 g of water, times 10, is grams per kg; over g/mol, mol/kg.
    molality = exact(grams_per_100g) * 10 / mass(sucrose) * quantity("1 mol/kg")
    # Berkeley and Hartley 1916, table III
    pressure = measured(atmospheres, "berkeley-hartley-1916")
    return pressure, molality * quantity("999.79 kg/m^3")  # water, NISTIR 5078, table 1


@theorem
def sugar_water_follows_van_t_hoff_when_dilute_and_then_departs():
    """Measured by Berkeley and Hartley, Proc. R. Soc. A 92, 477 (1916), table III.

    Sucrose is 3.39 to 34 g per 100 g of water, and the pressures are in atmospheres. The 1916
    paper does not say 0 C beside that table. It gives the densities of its solutions at 0 C and
    sets up its later experiments in ice, and Berkeley, Hartley and Burton, Phil. Trans. A 218, 295
    (1919), table XIII, list these same direct pressures as the ones at 0 C. So 0 C is taken from
    those papers. Van 't Hoff's pressure is below the measured one by 0.4%, 2.7%, 5.8%, 9.1%,
    and 10.5% at the five points, which are 0.10, 0.30, 0.60, 0.89, and 0.99 mol/L, and the
    measured pressure is good to 0.5% at best (one unit in the last digit, taken as three).
    Only the first is within the 3% that the theorem asks, and the others are sizes that are
    compared and not agreed with: the formula departs from the sugar well inside its range of
    1.1 mol/L, since that range is held against a count of arrangements and not against sugar.
    The molar volume of water that the count uses is the one at 25 C,
    0.3% from that at 0 C, much less than the 1.2% that the reduction is held to.
    """
    # 0 C, and the five measured points: grams of sucrose per 100 g of water,
    # and the pressure in atmospheres.
    cold = quantity("273.15 K")
    pairs = [
        _sugar("3.3927", "223(1)e-2 atm"),
        _sugar("10.184", "685(1)e-2 atm"),
        _sugar("20.525", "1421(1)e-2 atm"),
        _sugar("30.608", "2187(1)e-2 atm"),
        _sugar("33.945", "2455(1)e-2 atm"),
    ]

    # Measured over van 't Hoff's pressure at each point, and the window that
    # each ratio is expected to lie in.
    ratios = [_simulation.middle(p / osmotic_pressure(c, cold)) for p, c in pairs]
    first, last = ratios[0], ratios[-1]
    sizes = [
        ("1.00", "1.01"),
        ("1.02", "1.035"),
        ("1.05", "1.065"),
        ("1.08", "1.10"),
        ("1.095", "1.115"),
    ]

    # The ratio grows with the sugar; the range takes the first point and not
    # 2 mol/L.
    return (
        abs(first - 1) < exact("3/100")
        and exact("21/20") < last < exact("23/20")
        and all(exact(a) < r < exact(b) for r, (a, b) in zip(ratios, sizes, strict=True))
        and ratios == sorted(ratios)
        and osmotic_pressure.applies(pairs[0][1], cold)
        and not osmotic_pressure.applies(2 * _STANDARD, cold)
    )


@theorem
def oxygen_in_water_follows_henry_and_dalton():
    """Air-saturated water at 20 C and one atmosphere holds 9.1 mg/L of oxygen.

    Measured: USGS TWRI 9-A6, table 6.2-6 (Weiss 1970), 9.1 mg/L at 760 mm of mercury. Henry's
    constant is 1.38 mmol/L at 101.3 kPa of oxygen at 20 C (OpenStax, Chemistry 2e, example 11.1).
    Dry air is 20.946(6)% oxygen (Machta and Hughes, Science 168, 1582 (1970), also in Jones, NIST
    1978) and the vapour above the water is 2.3393 kPa (NISTIR 5078, table 1). The book gives no
    uncertainty for its constant or the table for its 9.1, so each is one unit in its last digit.
    """
    # Henry's constant: 1.38 mmol/L of oxygen for each 101.3 kPa of it.
    constant = measured("1.38(1)e-3 mol/L", "openstax-chemistry-2e") / quantity("101.3 kPa")

    # Dalton: oxygen's pressure is its share of the dry air, which is one
    # atmosphere less the water vapour.
    air = measured("20946(6)e-5", "machta-hughes-1970")
    pressure = air * (quantity("101.325 kPa") - quantity("2.3393 kPa"))
    dissolved = constant * pressure
    # USGS TWRI 9-A6, table 6.2-6
    saturated = measured("91(1)e-1 mg/L", "usgs-twri-9-a6")

    # In mg/L it agrees with the table; twice as much fails the law; and half
    # a mole per litre is out of its range.
    return (
        agrees(dissolved * _molar_mass(oxygen), saturated)
        and not henry(2 * dissolved, pressure, constant)
        and not henry.applies(quantity("0.5 mol/L"), quantity("1 atm"), constant)
    )


# The ions, the two salts, and each salt dissolving into its ions.
_chloride, _silver, _lead = ion(Cl, -1), ion(Ag, 1), ion(Pb, 2)
_silver_chloride, _lead_chloride = molecule(Ag + Cl), molecule(Pb + Cl * 2)
_dissolve_silver = reaction(_silver_chloride >> _silver + _chloride)
_dissolve_lead = reaction(_lead_chloride >> _lead + 2 * _chloride)
# Solubility products at 25 C, OpenStax, Chemistry 2e, appendix J: AgCl 1.6e-10 and PbCl2 1.6e-5.
# They are measured and the book gives them to two digits and no uncertainty, so about 1% is
# assumed, written as 160(2): the bound is three times that. The true error may be larger.
# OpenStax Chemistry 2e, appendix J
_AG_KSP = measured("160(2)e-12", "openstax-chemistry-2e")
_PB_KSP = measured("160(2)e-7", "openstax-chemistry-2e")
# Standard Gibbs energies of formation at 25 C, OpenStax, Chemistry 2e, appendix G
# (https://openstax.org/books/chemistry-2e/pages/g-standard-thermodynamic-properties-for-selected-
# substances). They are measured and the book gives no uncertainty, so each is taken as one unit in
# its last digit.
# OpenStax Chemistry 2e, appendix G
_FORMATION = {
    _silver_chloride: measured("-109.8(1) kJ/mol", "openstax-chemistry-2e"),
    _silver: measured("77.11(1) kJ/mol", "openstax-chemistry-2e"),
    _chloride: measured("-131.2(1) kJ/mol", "openstax-chemistry-2e"),
    _lead_chloride: measured("-314.1(1) kJ/mol", "openstax-chemistry-2e"),
    _lead: measured("-24.43(1) kJ/mol", "openstax-chemistry-2e"),
}


def _constant_from_gibbs(r):
    """The equilibrium constant of `r` at 25 C, from Gibbs energies of
    formation.

    Products less reactants give the Gibbs energy of the reaction, and the
    constant is exp(-G / RT).
    """
    energy = _thermodynamics.reaction_enthalpy(r, _FORMATION)  # Hess's law works for any energy
    return _thermodynamics.equilibrium_constant(energy, _ROOM)


@theorem
def thermochemistry_gives_the_solubility_products_to_within_their_bounds():
    """Measured: Ksp of AgCl is 1.6e-10 and of PbCl2 is 1.6e-5, OpenStax, Chemistry 2e, appendix J.

    Gibbs energies of formation give 1.74e-10 and 1.67e-5, which are 9% and 4% above. Their bounds
    are about 30% and 45%, since an error of 2.5 kJ/mol is a factor of 2.7 in a constant, so
    this tells a factor of 10 from the table's value and no closer. Other tables list silver
    chloride near 1.8e-10.
    """
    silver, lead = _AG_KSP, _PB_KSP
    k_silver, k_lead = _constant_from_gibbs(_dissolve_silver), _constant_from_gibbs(_dissolve_lead)

    # Each agrees with the table within a factor of two, and neither with a
    # value ten times off.
    return (
        agrees(k_silver, silver, within=silver)
        and agrees(k_lead, lead, within=lead)
        and not agrees(k_silver, 10 * silver, within=10 * silver)
        and not agrees(k_lead, lead / 10, within=lead / 10)
    )


@theorem
def saturated_silver_chloride_obeys_its_product_and_lead_chloride_is_too_strong():
    """Silver chloride holds 1.3e-5 mol/L of each ion. Saturated PbCl2 has strength near 0.05.

    The solubility is the constant halved out by `solubility`, and the product test then uses the
    same constant, so this checks the halving against itself and the range against the charges,
    and not the constant against nature. That is done in the theorem on thermochemistry.
    """
    # Saturated silver chloride, and the same with ten times the silver. The
    # solid is at 1 mol/L, so that it counts for nothing in the product.
    ksp = _simulation.middle(_AG_KSP)
    root = _simulation.middle(solubility(_AG_KSP, 1, 1))
    full = {_silver_chloride: _STANDARD, _silver: root, _chloride: root}
    rich = {_silver_chloride: _STANDARD, _silver: 10 * root, _chloride: root}

    # Saturated lead chloride, with two chlorides for each lead ion.
    lead = _simulation.middle(solubility(_PB_KSP, 1, 2))
    heavy = {_lead_chloride: _STANDARD, _lead: lead, _chloride: 2 * lead}
    return (
        solubility_product(_dissolve_silver, full, ksp)
        and not solubility_product(_dissolve_silver, rich, ksp)
        and abs(root - quantity("1.265e-5 mol/L")) < quantity("0.001e-5 mol/L")
        and not solubility_product.applies(_dissolve_lead, heavy, _PB_KSP)
    )


@theorem
def a_salt_in_the_water_sets_the_range_of_the_solubility_product():
    """By `activity_coefficient`, a product of silver and chloride is 18% off at 0.005 mol/L.

    A background of 0.005 mol/L of potassium bromide is inside the range, and the salt saturated
    there, with its ion product 1.18 times the constant, is within the fifth that is claimed.
    At 0.0099 mol/L the same measure is 26% off, so the law is not offered, and it would fail.
    """
    ksp = _simulation.middle(_AG_KSP)
    potassium, bromide = ion(K, 1), ion(Br, -1)

    def case(background, factor):
        """Silver chloride saturated in a background of KBr, its ion product
        `factor` times the constant."""
        root = _simulation.middle(solubility(factor * ksp, 1, 1))
        found = {_silver_chloride: _STANDARD, _silver: root, _chloride: root}
        return {**found, potassium: background, bromide: background}

    inside, outside = (
        case(quantity("0.005 mol/L"), exact("1.18")),
        case(quantity("0.0099 mol/L"), exact("1.26")),
    )
    return (
        solubility_product.applies(_dissolve_silver, inside, ksp)
        and solubility_product(_dissolve_silver, inside, ksp)
        and not solubility_product.applies(_dissolve_silver, outside, ksp)
        and _equilibrium.reaction_quotient(_dissolve_silver, outside) / ksp - 1 > exact("1/5")
    )


@theorem
def salt_already_in_the_water_cuts_the_solubility():
    """With 0.001 mol/L of chloride, silver chloride dissolves about 80 times less.

    The closed form of the quadratic is compared with the halving of `solubility`, which is a check
    of one by the other and not of nature. At 0.002 mol/L the law is not offered: by
    `activity_coefficient` the concentrations are 11% from the activities, over its tenth.
    """
    # s (s + salt) = Ksp is a quadratic in s, solved by its formula.
    ksp, salt = _simulation.middle(_AG_KSP), quantity("0.001 mol/L")
    closed_form = (sqrt(salt**2 + 4 * ksp * _STANDARD**2) - salt) / 2
    pure = _simulation.middle(solubility(_AG_KSP, 1, 1))
    found = _simulation.middle(solubility(_AG_KSP, 1, 1, salt))

    # The law holds for the right amount and not for that of pure water; it is
    # not offered for more salt, or for ions of charge two.
    return (
        abs(found - closed_form) < quantity("1e-12 mol/L")
        and common_ion_effect(closed_form, ksp, 1, 1, salt, 1, 1)
        and not common_ion_effect(pure, ksp, 1, 1, salt, 1, 1)
        and not common_ion_effect.applies(closed_form, ksp, 1, 1, quantity("0.002 mol/L"), 1, 1)
        and not common_ion_effect.applies(closed_form, ksp, 1, 1, quantity("0.1 mol/L"), 1, 1)
        and not common_ion_effect.applies(closed_form, ksp, 1, 1, salt, 2, 2)
        and 70 < pure / closed_form < 90
    )


@theorem
def ions_in_dilute_salts_follow_the_limiting_law():
    """Measured mean activity coefficients at 25 C, CRC Handbook, 93rd ed., after Hamer and Wu.

    That is J. Phys. Chem. Ref. Data 1, 1047 (1972). NaCl is within 1% from 0.001 to 0.005 mol/kg;
    at 0.01 it is 1.5% off, but the law stops at 0.006, and at 0.1 it is 11% off. Na2SO4 at
    0.001 mol/kg has ionic strength 0.003 and gamma 0.886. One charge on each ion would give 0.938,
    so the charges matter. CaCl2 at 0.002 mol/kg (gamma 0.851, ionic strength 0.006) is 2% off,
    and the charges make that too strong for the law.
    """
    # NaCl at 0.001 and 0.005 mol/kg, then at 0.01 and 0.1; Na2SO4 at
    # 0.001 mol/kg; and CaCl2 at 0.002 mol/kg.
    rows = {"0.001": "965(1)e-3", "0.005": "928(1)e-3"}
    source_key = "crc-handbook-93"
    edge = measured("903(1)e-3", source_key)
    tenth = measured("779(1)e-3", source_key)
    sulfate = measured("886(1)e-3", source_key)
    calcium = measured("851(1)e-3", source_key)

    # The ionic strength of 0.001 mol/kg of Na2SO4.
    strength = quantity("0.003 mol/kg")
    return (
        all(
            debye_hueckel(measured(gamma, source_key), quantity(f"{m} mol/kg"), 1, 1)
            for m, gamma in rows.items()
        )
        and not debye_hueckel.applies(edge, quantity("0.01 mol/kg"), 1, 1)
        and not debye_hueckel.applies(calcium, quantity("0.006 mol/kg"), 1, 2)
        and not debye_hueckel.applies(sulfate, strength, 2, 2)
        and not debye_hueckel.applies(tenth, quantity("0.1 mol/kg"), 1, 1)
        and exact("0.10") < 1 - activity_coefficient(quantity("0.1 mol/kg"), 1, 1) / tenth
        and not debye_hueckel(exact("0.85"), quantity("0.001 mol/kg"), 1, 1)
        and debye_hueckel(sulfate, strength, 1, 2)
        and not debye_hueckel(sulfate, strength, 1, 1)
    )


# A dye that takes in light strongly, in a cell of the usual length. Chosen, not measured.
_DYE, _CELL = quantity("10000 L mol^-1 cm^-1"), quantity("1 cm")


@theorem
def twice_the_dye_stops_as_much_as_twice_the_length():
    """Only the concentration times the length counts (Beer), for any dye that the law covers.

    Two cells in a row let through the share of one, times the share of the other.
    """
    dye, strong = quantity("0.00003 mol/L"), quantity("0.00006 mol/L")
    once, twice = light_through(dye, _CELL, _DYE), light_through(strong, _CELL, _DYE)
    return agrees(twice, light_through(dye, 2 * _CELL, _DYE)) and agrees(twice, once**2)


@theorem
def the_molecules_of_a_dye_are_targets_for_light():
    """The same share as in `photon_scattering`, for targets of this area and number per volume.

    An absorptivity of 10,000 L/(mol cm) is an area of 0.0038 nm^2, far less than the molecule.
    """
    dye, area = quantity("0.0001 mol/L"), absorbing_area(_DYE)
    way = _scattering.depth(area, dye * _constants.avogadro)
    return agrees(_scattering.share_left(_CELL, way), light_through(dye, _CELL, _DYE)) and (
        quantity("0.0038 nm^2") < area < quantity("0.0039 nm^2")
    )


@theorem
def the_light_that_is_left_tells_how_much_is_dissolved():
    """A tenth of the light through 1 cm of such a dye means 0.1 mmol/L."""
    found = dissolved(exact("0.1"), _CELL, _DYE)
    return agrees(found, quantity("0.0001 mol/L")) and agrees(
        light_through(found, _CELL, _DYE), exact("0.1")
    )


@theorem
def a_crowded_solution_is_outside_the_range_of_beer():
    """5 mol/L is no dilute solution, and a cell that nothing gets through shows nothing."""
    crowded = quantity("5 mol/L"), _CELL, quantity("0.1 L mol^-1 cm^-1")
    dark = quantity("0.001 mol/L"), _CELL, _DYE
    return not light_through.applies(*crowded) and not light_through.applies(*dark)
