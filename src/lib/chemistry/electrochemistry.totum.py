"""Chemistry driven by electric charge."""

_constants = use("constants")
_counting = use("counting")
_faraday, _R = _constants.faraday, _constants.gas_constant
_matter = use("matter")
_electrode = use("electrode_kinetics")
_thermodynamics = use("thermodynamics")

# Room temperature, 25 degrees Celsius, at which standard potentials are given.
_ROOM = quantity("298.15 K")

# Standard potentials against hydrogen, from OpenStax, Chemistry 2e, appendix L.
potentials = {
    ion(Cu, 2): quantity("0.337 V"),
    ion(Zn, 2): quantity("-0.7618 V"),
    ion(Ag, 1): quantity("0.7996 V"),
    ion(Pb, 2): quantity("-0.1262 V"),
    ion(H, 1): quantity("0 V"),
}


def _a_charge_through_a_cell(of, deposited_mass, charge_passed, electrons):
    """Each particle takes a whole number of electrons, from 1, and the mass and the charge are not
    below zero.
    """
    return (
        isinstance(electrons, int)
        and electrons >= 1
        and not deposited_mass < 0 * deposited_mass
        and not charge_passed < 0 * charge_passed
    )


@law(
    when=_a_charge_through_a_cell,
    source="OpenStax Chemistry 2e, §17.7, Electrolysis (Faraday's constant)",
    source="OpenStax Chemistry 2e, §17.7, Electrolysis (Faraday's constant)",
)
def electrolysis(of, deposited_mass, charge_passed, electrons):
    """The mass an electrode gains is proportional to the charge passed (Faraday).

    `electrons` is how many electrons each particle takes up or gives off. This assumes
    that no charge is lost to side reactions.
    """
    _counting.no_truth_values(electrons=electrons)
    # The Faraday constant is the charge of a mole of electrons, so dividing by
    # it counts them. Each particle deposited takes `electrons` of them.
    moles_of_electrons = charge_passed / _faraday
    return deposited_mass * electrons == moles_of_electrons * _matter.molar_mass(of)


def cell_gibbs_change(electrons, voltage):
    """The change in Gibbs energy per mole of reaction in a cell at this voltage."""
    _counting.no_truth_values(electrons=electrons)
    # The work a cell does is its charge times its voltage; a cell that does
    # work loses energy.
    return -electrons * _faraday * voltage


def standard_voltage(taking, giving):
    """The voltage of a cell at standard concentrations, from its two metal ions.

    The first ion takes up electrons, and the metal of the second gives them off.
    """
    return potentials[taking] - potentials[giving]


def cell_voltage(standard, electrons, quotient, temperature=_ROOM):
    """The thermodynamic Nernst voltage at a positive reaction quotient.

    Use a quotient of activities. Concentrations approximate activities in dilute solutions.
    """
    _counting.no_truth_values(electrons=electrons)
    # The quotient is products over reactants; as products build up, its
    # logarithm grows and the voltage falls by RT/(nF) for each factor of e.
    return standard - _R * temperature / (electrons * _faraday) * log(quotient)


@theorem
def two_moles_of_electrons_plate_a_mole_of_copper():
    """A copper ion takes two electrons, so two moles of them plate a mole.

    That is how electroplating is metered: weigh the metal, or count the
    charge.
    """
    # A mole of copper weighs 63.546 g.
    return electrolysis(Cu, quantity("63.546 g"), 2 * quantity("1 mol") * _faraday, 2)


@theorem
def a_daniell_cell_gives_about_212_kilojoules():
    """A Daniell cell gives 1.10 V: zinc wired to copper, each in its ions.

    Moving two moles of electrons across that voltage releases about 212 kJ
    per mole of zinc.
    """
    change = cell_gibbs_change(2, quantity("1.10 V"))
    return abs(change + quantity("212.3 kJ/mol")) < quantity("0.1 kJ/mol")


# In a Daniell cell copper ions take up electrons and zinc gives them off.
_daniell = standard_voltage(ion(Cu, 2), ion(Zn, 2))


@theorem
def copper_and_zinc_give_1_0988_volts():
    """The table gives the Daniell cell 0.337 V minus -0.7618 V: 1.0988 V.

    The voltage of a cell comes from the two halves alone, each measured
    against hydrogen.
    """
    return _daniell == quantity("1.0988 V")


@theorem
def ten_times_more_product_costs_about_30_millivolts():
    """With ten times more product, a two-electron cell loses 29.58 mV.

    That is RT ln(10) / 2F at room temperature, the slope of every such cell.
    """
    drop = _daniell - cell_voltage(_daniell, 2, 10)
    return abs(drop - quantity("29.58 mV")) < quantity("0.01 mV")


@theorem
def a_cell_runs_down_exactly_at_equilibrium():
    """`thermodynamics` gives the same Gibbs energy, and a flat battery is in equilibrium."""
    standard = cell_gibbs_change(2, _daniell)
    constant = _thermodynamics.equilibrium_constant(standard, _ROOM)
    voltage = cell_voltage(_daniell, 2, 10)

    # The voltage and Gibbs energy agree away from standard; the constant is
    # huge, so the cell runs almost to the end; and at the constant the voltage
    # is zero.
    return (
        agrees(cell_gibbs_change(2, voltage), _thermodynamics.gibbs_at(standard, _ROOM, 10))
        and constant > exact("1e37")
        and agrees(cell_voltage(_daniell, 2, constant), quantity("0 V"))
    )


@theorem
def cell_voltage_falls_as_the_reaction_quotient_rises():
    """At positive absolute temperature, more products lower the Nernst voltage.

    The reaction transfers a positive number of electrons and the two quotients are positive.
    The standard potential and all parameters other than the quotient are held fixed.
    """
    standard = unknown("standard", "V", role="parameter", description="standard potential")
    electrons = unknown("n", role="parameter", description="number of electrons transferred")
    temperature = unknown("T", "K", role="parameter", description="absolute temperature")
    low = unknown("low", role="parameter", description="lower reaction quotient")
    high = unknown("high", role="parameter", description="higher reaction quotient")
    with given(electrons > 0, temperature > quantity("0 K"), low > 0, high > low):
        return show(
            cell_voltage(standard, electrons, low, temperature)
            > cell_voltage(standard, electrons, high, temperature)
        )


@theorem
def cell_voltage_is_zero_exactly_at_equilibrium():
    """For positive temperature and electron count, the only zero is the equilibrium quotient.

    The equilibrium constant is exp(-ΔG°/(RT)), as in thermodynamics. Strict monotonicity
    then gives uniqueness over positive quotients.
    """
    standard = unknown("standard", "V", role="parameter", description="standard potential")
    electrons = unknown("n", role="parameter", description="number of electrons transferred")
    temperature = unknown("T", "K", role="parameter", description="absolute temperature")
    quotient = unknown("Q", role="parameter", description="reaction quotient")
    zero = quantity("0 V")
    example = [
        standard == zero,
        electrons == 2,
        temperature == _ROOM,
        quotient == 1,
    ]
    with given(electrons > 0, temperature > quantity("0 K"), quotient > 0, example=example):
        equilibrium = _thermodynamics.equilibrium_constant(
            cell_gibbs_change(electrons, standard), temperature
        )
        at_equilibrium = show(cell_voltage(standard, electrons, equilibrium, temperature) == zero)
        voltage = cell_voltage(standard, electrons, quotient, temperature)
        with given(voltage == zero, example=example):
            return at_equilibrium and show(quotient == equilibrium)


@theorem
def one_electron_current_is_zero_exactly_at_nernst_voltage():
    """Butler-Volmer balances at the thermodynamic Nernst voltage, and only there.

    Fix positive temperature and quotient Q = a_red/a_ox. Divide both activity
    terms by a_ox, absorbing it into the positive current scale. The oxidation
    bias is exp(-u) with u = F(E°-E)/(RT). Positive RT/F lets u span every voltage.
    """
    standard = unknown("standard", "V")
    u = unknown("u")
    temperature = unknown("T", "K")
    quotient = unknown("Q")
    scale = unknown("scale", "A/m^2")
    current = unknown("j", "A/m^2")
    zero = quantity("0 A/m^2")
    example = [
        standard == quantity("0 V"),
        u == 0,
        temperature == _ROOM,
        quotient == 1,
        scale == quantity("1 A/m^2"),
        current == zero,
    ]
    bias = exp(-u)
    with given(temperature > 0, quotient > 0, example=example):
        voltage = standard - (_R * temperature / _faraday) * u
        equilibrium = cell_voltage(standard, 1, quotient, temperature)
        with given(u == log(quotient), example=example):
            at_nernst = show(voltage == equilibrium)
        with given(voltage == equilibrium, example=example):
            at_exponent = show(u == log(quotient))

    unit_activity = [quotient == 1, u == 0]
    with given(quotient > 0, example=unit_activity):
        with given(quotient == exp(u), example=unit_activity):
            exponent = show(u == log(quotient))
            at_balance = show(quotient * bias == 1)
        with given(u == log(quotient), example=unit_activity):
            at_inverse = show(quotient == exp(u))

    with given(quotient > 0, scale > 0, example=example):
        core = _electrode.butler_volmer(current, scale, quotient, 1, bias)
        with given(core, current == zero, example=example):
            balance = _electrode.nernst_zero_current(scale, quotient, 1, bias)
            from_current = show(balance)
            with given(balance, example=example):
                inverse = show(quotient == exp(u))
        with given(core, quotient * bias == 1, example=example):
            zero_current = show(_electrode.current_at_balance(current, scale, quotient, 1, bias))
    return (
        from_current
        and inverse
        and exponent
        and at_nernst
        and at_exponent
        and at_inverse
        and at_balance
        and zero_current
    )


@theorem
def a_particle_takes_whole_electrons_and_charge_flows_one_way():
    """Half an electron, and a charge or a mass below zero, are refused and not found wrong."""
    mole, charge = quantity("63.546 g"), 2 * quantity("1 mol") * _faraday
    return electrolysis.applies(Cu, mole, charge, 2) and not any(
        electrolysis.applies(Cu, mass_, passed, number)
        for mass_, passed, number in (
            (mole, charge, exact("1/2")),
            (mole, charge, 0),
            (-mole, charge, 2),
            (mole, -charge, 2),
        )
    )
