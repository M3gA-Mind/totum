"""Chemistry driven by electric charge."""

from totum import *

_constants = use("constants")
_faraday, _R = _constants.faraday, _constants.gas_constant
_matter = use("matter")
_thermodynamics = use("thermodynamics")
_ROOM = quantity("298.15 K")

# Standard potentials against hydrogen, from OpenStax, Chemistry 2e, appendix L.
potentials = {
    ion(Cu, 2): quantity("0.337 V"),
    ion(Zn, 2): quantity("-0.7618 V"),
    ion(Ag, 1): quantity("0.7996 V"),
    ion(Pb, 2): quantity("-0.1262 V"),
    ion(H, 1): quantity("0 V"),
}


@law
def electrolysis(of, deposited_mass, charge_passed, electrons):
    """The mass an electrode gains is proportional to the charge passed (Faraday).

    `electrons` is how many electrons each particle takes up or gives off. This assumes
    that no charge is lost to side reactions.
    """
    moles_of_electrons = charge_passed / _faraday
    return deposited_mass * electrons == moles_of_electrons * _matter.molar_mass(of)


def cell_gibbs_change(electrons, voltage):
    """The change in Gibbs energy per mole of reaction in a cell at this voltage."""
    return -electrons * _faraday * voltage


def standard_voltage(taking, giving):
    """The voltage of a cell at standard concentrations, from its two metal ions.

    The first ion takes up electrons, and the metal of the second gives them off.
    """
    return potentials[taking] - potentials[giving]


def cell_voltage(standard, electrons, quotient, temperature=_ROOM):
    """The voltage of a cell at any concentrations (Nernst)."""
    return standard - _R * temperature / (electrons * _faraday) * log(quotient)


@law
def nernst(voltage, standard, electrons, quotient, temperature=_ROOM):
    """A cell loses voltage as its products build up.

    Approximate: it uses concentrations in place of activities, which suits dilute solutions.
    """
    return agrees(voltage, cell_voltage(standard, electrons, quotient, temperature))


@theorem
def two_moles_of_electrons_plate_a_mole_of_copper():
    return electrolysis(Cu, quantity("63.546 g"), 2 * quantity("1 mol") * _faraday, 2)


@theorem
def a_daniell_cell_gives_about_212_kilojoules():
    change = cell_gibbs_change(2, quantity("1.10 V"))
    return abs(change + quantity("212.3 kJ/mol")) < quantity("0.1 kJ/mol")


_daniell = standard_voltage(ion(Cu, 2), ion(Zn, 2))


@theorem
def copper_and_zinc_give_1_0988_volts():
    return _daniell == quantity("1.0988 V")


@theorem
def ten_times_more_product_costs_about_30_millivolts():
    drop = _daniell - cell_voltage(_daniell, 2, 10)
    return abs(drop - quantity("29.58 mV")) < quantity("0.01 mV")


@theorem
def a_cell_runs_down_exactly_at_equilibrium():
    """`thermodynamics` gives the same Gibbs energy, and a flat battery is in equilibrium."""
    standard = cell_gibbs_change(2, _daniell)
    constant = _thermodynamics.equilibrium_constant(standard, _ROOM)
    voltage = cell_voltage(_daniell, 2, 10)
    return (
        agrees(cell_gibbs_change(2, voltage), _thermodynamics.gibbs_at(standard, _ROOM, 10))
        and constant > exact("1e37")
        and nernst(quantity("0 V"), _daniell, 2, constant)
    )
