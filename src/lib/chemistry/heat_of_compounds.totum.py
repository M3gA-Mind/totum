"""Kopp's rule estimates the molar heat capacity of a solid by adding one contribution per atom.

Use additive_property for other quantities that add by formula, such as molar volume increments.
The exact arithmetic has its own proof. The room-temperature comparison keeps all nineteen
solids from the archived draft and uses a fixed 5% screen, based on the leading Debye correction
at the cutoff. See the chemistry README for the signed residuals and the elemental range status.

Kopp's tabulated increments were fitted to compounds. They are historical predictions, not
independent tests of the rule. Where the draft also had elemental measurements (PbS, MoS2 and
Mg2Si), the solid elements supply a separate estimate against the compound's own tabulated heat.
The JANAF notes give a secondary source for Mg2Si without identifying its Cp method. Its
residual is reported as a comparison of tabulations.
"""

from collections import Counter as _Counter

from totum import *

_sources = use("sources")
_constants = use("constants")
_waves = use("waves_of_atoms")

_J = quantity("1 J/mol/K")
_K = quantity("1 K")
_ROOM = quantity("298.15 K")
# The Debye heat capacity at fixed volume has leading fractional deficit
# (theta_D / T)^2 / 20 from 3R. At T = theta_D this sets a 5% reporting
# threshold, not a bound on compound Cp or on the error of fitted increments.
_TOLERANCE = exact("1/20")


def _atoms(compound):
    if not isinstance(compound, Species) or not compound.atoms:
        raise ChemError("give a compound with atoms, such as molecule(Mg + O)")
    counts = _Counter()
    for element, count in compound.atoms.items():
        counts[element.symbol] += count
    return counts


def _weighted_sum(terms):
    return sum(count * value for count, value in terms)


def additive_property(compound, values):
    """Add a table of quantities keyed by element symbol, once per atom in the formula.

    Give a species such as molecule(Mg + O) and common units for the elements it uses. Signed
    increments are allowed. Exact inputs give an exact sum. Bounded inputs carry their bounds
    and measurement sources through the positive counts and addition. Extra entries are unused.
    """
    atoms = _atoms(compound)
    if not isinstance(values, dict):
        raise ChemError("give a table of quantities keyed by element symbol")
    terms = []
    for symbol, count in atoms.items():
        value = values.get(symbol)
        if not isinstance(value, Quantity):
            raise ChemError(f"give a quantity for {symbol} in the element table")
        if terms and value.dimension != terms[0][1].dimension:
            raise ChemError(f"give all element values in compatible units; check {symbol}")
        terms.append((count, value))
    return _weighted_sum(terms)


@theorem
def one_element_count_is_repeated_addition():
    """For any count and exact increment, multiplying by the count adds one value per atom."""
    count, value = unknown("count"), unknown("increment")
    return sum_prefix(value, by=count, closed=_weighted_sum(((count, value),)))


@theorem
def the_weighted_sum_adds_centres_and_bounds_for_any_formula():
    """For any number of elements, each endpoint is the weighted centre plus or minus its error."""

    def endpoints(i):
        count = i.family("count")
        centre = i.family("centre")
        error = i.family("error")
        weighted_centre = _weighted_sum(((count, centre),))
        weighted_error = _weighted_sum(((count, error),))
        return (
            i.sum(count * (centre - error)) == i.sum(weighted_centre) - i.sum(weighted_error),
            i.sum(count * (centre + error)) == i.sum(weighted_centre) + i.sum(weighted_error),
        )

    return indexed(unknown("number of elements"), endpoints)


def _positive(value, unit):
    return isinstance(value, Quantity) and value.dimension == unit.dimension and value.least > 0


def _range_status(atoms, temperature, debye):
    if any(
        _positive(debye.get(symbol), _K) and temperature.most <= debye[symbol].least
        for symbol in atoms
    ):
        return "at or below cutoff"
    if all(
        _positive(debye.get(symbol), _K) and temperature.least > debye[symbol].most
        for symbol in atoms
    ):
        return "in range"
    return "undetermined"


def _warm(compound, heat, values, temperature, debye):
    """The temperature is above the Debye temperature of every elemental solid reference state.

    Supply positive heat capacities in J/mol/K and positive temperatures in K, with a Debye
    temperature for every element. The bounds must establish the inequality.
    """
    return (
        isinstance(compound, Species)
        and bool(compound.atoms)
        and _positive(heat, _J)
        and isinstance(values, dict)
        and all(_positive(values.get(symbol), _J) for symbol in _atoms(compound))
        and _positive(temperature, _K)
        and isinstance(debye, dict)
        and _range_status(_atoms(compound), temperature, debye) == "in range"
    )


def _residual(compound, heat, values):
    return additive_property(compound, values) / heat - 1


@law(
    when=_warm,
    source=(
        "Wikipedia, Kopp's law (Kopp–Neumann law), "
        "https://en.wikipedia.org/wiki/Kopp%E2%80%93Neumann_law, read on 2026-12-20"
    ),
    source=(
        "Wikipedia, Kopp's law (Kopp-Neumann law), "
        "https://en.wikipedia.org/wiki/Kopp%E2%80%93Neumann_law, read on 2026-12-20"
    ),
)
def neumann_kopp(compound, heat, values, temperature, debye):
    """The molar heat capacity of a solid is approximately the sum of its elemental contributions.

    The temperature is above the Debye temperature of every elemental solid reference state.
    Give heat and contributions for the intended phases and at the same temperature. The law
    checks whether the whole signed residual bound lies within 5% of the observed heat. Above
    the cutoff, elemental Debye modes approach equipartition. The cutoff constrains the element
    models only. Compound optical modes, bonding, and the difference between heat at fixed
    pressure and fixed volume can still matter. The 5% screen does not bound those effects.
    """
    residual = _residual(compound, heat, values)
    return residual.least >= -_TOLERANCE and residual.most <= _TOLERANCE


def _heat(number):
    # JANAF reports no uncertainty in the table. Carry three last-place units for tabulation
    # rounding only. This is not an uncertainty estimate for the calorimetry.
    return measured(f"{number}(1) J/mol/K", "nist-janaf", temperature=_ROOM)


# Perry's solid increments as reproduced by Spjut, Estimating Heat Capacities and Latent Heats.
# https://pages.hmc.edu/spjut/E82/lec/EstimatingCpAndDHV.pdf
_KOPP = {"C": "7.5", "H": "9.6", "B": "11", "Si": "16", "O": "17", "F": "21", "P": "23", "S": "26"}


def kopp_increments(compound):
    """Give Perry's tabulated solid increments for use with additive_property."""
    return {symbol: exact(_KOPP.get(symbol, "26")) * _J for symbol in _atoms(compound)}


# NIST-JANAF Fourth Edition, https://janaf.nist.gov/tables/, 298.15 K, crystal Cp
# in J/mol/K. Each comment gives the table ID. The comparison panel was fixed to
# the archive's nineteen formulae before taking these values from the tables.
_SOLIDS = {
    "NaCl": (molecule(Na + Cl), _heat("50.509")),  # Cl-053
    "KCl": (molecule(K + Cl), _heat("51.287")),  # Cl-036
    "CaF2": (molecule(Ca + F * 2), _heat("68.588")),  # Ca-014
    "MgO": (molecule(Mg + O), _heat("37.106")),  # Mg-008
    "Al2O3": (molecule(Al * 2 + O * 3), _heat("79.015")),  # Al-096, alpha
    "NaF": (molecule(Na + F), _heat("46.852")),  # F-033
    "LiCl": (molecule(Li + Cl), _heat("48.028")),  # Cl-041
    "LiF": (molecule(Li + F), _heat("41.815")),  # F-021
    "MoS2": (molecule(Mo + S * 2), _heat("63.555")),  # Mo-018
    "KBr": (molecule(K + Br), _heat("52.379")),  # Br-015
    "NaBr": (molecule(Na + Br), _heat("51.400")),  # Br-027
    "PbS": (molecule(Pb + S), _heat("49.438")),  # Pb-008
    "CsCl": (molecule(Cs + Cl), _heat("52.442")),  # Cl-005
    "CaO": (molecule(Ca + O), _heat("42.120")),  # Ca-027
    "CuO": (molecule(Cu + O), _heat("42.246")),  # Cu-015
    "MgF2": (molecule(Mg + F * 2), _heat("61.547")),  # F-072
    "SiO2": (molecule(Si + O * 2), _heat("44.589")),  # O-037, quartz
    "FeS2": (molecule(Fe + S * 2), _heat("62.124")),  # Fe-028, pyrite
    "Mg2Si": (molecule(Mg * 2 + Si), _heat("67.864")),  # Mg-034
}
_ELEMENTS = {
    "Mg": _heat("24.869"),  # Mg-002
    "Mo": _heat("23.933"),  # Mo-002
    "Pb": _heat("26.836"),  # Pb-002
    "S": _heat("22.698"),  # S-002, orthorhombic, per mole of S atoms
    "Si": _heat("20.000"),  # Si-002
}

# Kittel, Introduction to Solid State Physics, 8th ed., ch. 5, table 1.
# https://kaf70.mephi.ru/content/public/uploads/files/pdf/kittel_eng.pdf#page=137
# Orthorhombic sulfur: the low-temperature calorimetric value reviewed by
# Ma et al., https://publikationen.bibliothek.kit.edu/1000180604/158399983#page=3
# These are reference scales for the screening condition. For O, F, Cl and Br
# the standard reference state at room temperature is not a crystal.
_DEBYE = {
    symbol: quantity(f"{theta} K")
    for symbol, theta in {
        "Al": 428,
        "Ca": 230,
        "Cs": 38,
        "Cu": 343,
        "Fe": 470,
        "K": 91,
        "Li": 344,
        "Mg": 400,
        "Mo": 450,
        "Na": 158,
        "Pb": 105,
        "S": 250,
        "Si": 645,
    }.items()
}


def room_temperature_comparisons():
    """Return every compound's range status and signed residuals at 298.15 K.

    Each entry is (status, Perry increment residual, measured element residual or None).
    A positive residual means the sum exceeds the compound Cp. Where a solid elemental Debye
    scale is unavailable, the range is undetermined unless another element already fails it.
    Residuals outside or of undetermined range are still reported as comparisons.
    """
    return {
        name: (
            _range_status(_atoms(compound), _ROOM, _DEBYE),
            _residual(compound, heat, kopp_increments(compound)),
            _residual(compound, heat, _ELEMENTS)
            if _atoms(compound).keys() <= _ELEMENTS.keys()
            else None,
        )
        for name, (compound, heat) in _SOLIDS.items()
    }


@theorem
def the_elemental_range_includes_lead_sulfide_and_excludes_molybdenum_disulfide():
    """PbS passes the 5% screen with measured elemental heats. MoS2 is below the Mo cutoff."""
    lead, lead_heat = _SOLIDS["PbS"]
    molybdenum, molybdenum_heat = _SOLIDS["MoS2"]
    return neumann_kopp(lead, lead_heat, _ELEMENTS, _ROOM, _DEBYE) and not neumann_kopp.applies(
        molybdenum, molybdenum_heat, _ELEMENTS, _ROOM, _DEBYE
    )


@theorem
def both_molybdenum_disulfide_estimates_miss_the_screen():
    """The historical increments are about 23% high and the measured elemental sum about 9% high."""
    _, historical, elemental = room_temperature_comparisons()["MoS2"]
    return historical > exact("0.22") and elemental > exact("0.09")


# An independent harmonic model from the draft illustrates why warm modes tend to the same
# contribution. It models Cv of a chain, not the measured Cp of these compounds.
_R = _constants.gas_constant
_KG, _SPRING = quantity("1 kg"), quantity("1 N/m")
_ATOM = quantity("1 g/mol") / _constants.avogadro


def _mode_temperature(omega):
    return _constants.reduced_planck * omega / _constants.boltzmann


def _fastest_mode(light, heavy, stiffness):
    return _mode_temperature(sqrt(2 * stiffness * (1 / light + 1 / heavy)))


def _hot_chain(light, heavy, stiffness, temperature):
    """The temperature is at least twice the characteristic temperature of the fastest mode."""
    return (
        _positive(light, _KG)
        and _positive(heavy, _KG)
        and _positive(stiffness, _SPRING)
        and _positive(temperature, _K)
        and temperature.least >= (2 * _fastest_mode(light, heavy, stiffness)).most
    )


def _chain_heat(light, heavy, stiffness, temperature):
    """Sum the quantized acoustic and optical modes of an alternating chain in three directions."""
    cells, spacing = 8, quantity("1 m")
    total = exact(0)
    for index in range(cells):
        wave_number = pi * (2 * index + 1) / (4 * cells * spacing)
        for optical in (False, True):
            omega = _waves.diatomic_frequency(
                light, heavy, stiffness, spacing, wave_number, optical
            )
            x = _mode_temperature(omega) / temperature
            exponential = exp(x)
            total += x**2 * exponential / (exponential - 1) ** 2
    return 3 * _R * total / (2 * cells)


@reduction(
    of=_chain_heat,
    when=_hot_chain,
    tried=[
        (23 * _ATOM, 35 * _ATOM, 10 * _SPRING, quantity("500 K")),
        (23 * _ATOM, 35 * _ATOM, 10 * _SPRING, quantity("1000 K")),
        (16 * _ATOM, 24 * _ATOM, 30 * _SPRING, quantity("940 K")),
        (16 * _ATOM, 200 * _ATOM, 30 * _SPRING, quantity("1200 K")),
    ],
    within=exact("0.025"),
)
def warm_atoms_hold_3r(light, heavy, stiffness, temperature):
    """Approximate the chain heat per mole of atoms by 3R within 2.5% of the mode sum.

    The temperature is at least twice the characteristic temperature of the fastest mode.
    At this cutoff each mode has x = hbar omega / kT at most 1/2. The ratio of the classical
    value to a mode's quantum value is (sinh(x/2)/(x/2)) squared. For y = x/2 at most 1/4,
    sinh(y)/y is at most 1/(1-y**2/6), by bounding successive series term ratios by y**2/6.
    Squaring this bound gives a relative error below 2.5%, which also bounds the sum.
    """
    return 3 * _R


@theorem
def a_cold_chain_misses_the_warm_mode_bound():
    """A chain at one fifth of its fastest mode's temperature is outside the reduction range."""
    light, heavy, stiffness = 16 * _ATOM, 24 * _ATOM, 30 * _SPRING
    cold = _fastest_mode(light, heavy, stiffness) / 5
    return not warm_atoms_hold_3r.applies(light, heavy, stiffness, cold) and (
        warm_atoms_hold_3r.gap(light, heavy, stiffness, cold) > exact("0.025")
    )
