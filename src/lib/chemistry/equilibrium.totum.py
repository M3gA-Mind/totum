"""Where a reversible reaction settles."""

_thermodynamics = use("thermodynamics")

# Concentrations are counted against a standard of 1 mol/L: a mole is 6.022e23
# of anything.
_STANDARD = quantity("1 mol/L")


def reaction_quotient(r, concentrations, standard=_STANDARD):
    """Products over reactants, each raised to its coefficient.

    `concentrations` maps each species to its concentration. Leave pure
    solids, pure liquids, and solvents out of the reaction you pass in. For gases, you can
    give pressures with a standard of 1 bar.
    """

    def side(contents):
        """One side of the quotient, products or reactants.

        Each concentration over the standard, raised to its coefficient, and
        all of them multiplied together.
        """
        result = exact(1)

        # A coefficient of 2 means the species meets itself, so its
        # concentration is squared.
        for s, n in contents.amounts.items():
            result = (concentrations[s] / standard) ** n * result
        return result

    return side(r.products) / side(r.reactants)


def _a_mixture_of_the_reaction(r, concentrations, constant, standard=_STANDARD):
    """Each reactant is above zero, each product not below zero, and the constant and the standard
    are above zero.
    """
    return (
        constant > 0 * constant
        and standard > 0 * standard
        and all(concentrations[s] > 0 * concentrations[s] for s in r.reactants.amounts)
        and all(not concentrations[s] < 0 * concentrations[s] for s in r.products.amounts)
    )


@law(
    when=_a_mixture_of_the_reaction,
    source="OpenStax Chemistry 2e, §13.2, Equilibrium Constants",
    source="OpenStax Chemistry 2e, §13.2, Equilibrium Constants",
)
def mass_action(r, concentrations, constant, standard=_STANDARD):
    """At equilibrium the reaction quotient equals the equilibrium constant.

    Approximate: it uses concentrations in place of activities, which suits dilute mixtures.
    """
    return agrees(reaction_quotient(r, concentrations, standard), constant)


@law(
    when=_a_mixture_of_the_reaction,
    source=(
        "OpenStax Chemistry 2e, §13.2, Equilibrium Constants (reaction quotient); "
        "OpenStax Chemistry 2e, §13.3, Shifting Equilibria: Le Châtelier's Principle"
    ),
    source=(
        "OpenStax Chemistry 2e, §13.2, Equilibrium Constants (reaction quotient); "
        "OpenStax Chemistry 2e, §13.3, Shifting Equilibria: Le Châtelier's Principle"
    ),
)
def moves_forward(r, concentrations, constant):
    """A reaction makes more product while its quotient is below the equilibrium constant."""
    return reaction_quotient(r, concentrations) < constant


# Dinitrogen tetroxide splits into two molecules of nitrogen dioxide:
# N2O4 -> 2 NO2. A sample mixture of the two, with 0.5 mol/L of N2O4 and
# 0.1 mol/L of NO2.
_pair, _single = molecule(N * 2 + O * 4), molecule(N + O * 2)
_split = reaction(_pair >> 2 * _single)
_mixture = {_pair: quantity("0.5 mol/L"), _single: quantity("0.1 mol/L")}


@theorem
def quotient_uses_the_coefficients():
    """The quotient squares NO2, as two come out: 0.1 squared over 0.5 is 0.02.

    A quotient that ignored the coefficients would give 0.2, so this pins
    down the exponents.
    """
    return mass_action(_split, _mixture, exact("0.02"))


@theorem
def too_little_product_makes_more():
    """With a quotient of 0.02 and a constant of 0.05, more N2O4 must split.

    So a reaction short of balance moves towards it.
    """
    return moves_forward(_split, _mixture, exact("0.05"))


@theorem
def equilibrium_is_where_gibbs_energy_stops_falling():
    """Thermodynamics fixes the constant, from formation data in the NIST Chemistry WebBook."""
    room, bar = quantity("298.15 K"), quantity("1 bar")

    # Heats of formation: 33.10 kJ/mol for each NO2, 9.08 kJ/mol for N2O4.
    # Entropies: 240.04 J/(mol K) for each NO2, 304.38 J/(mol K) for N2O4. Two
    # NO2 come out and one N2O4 goes in, so the changes are products minus
    # reactants.
    enthalpy = 2 * quantity("33.10 kJ/mol") - quantity("9.08 kJ/mol")
    entropy = 2 * quantity("240.04 J mol^-1 K^-1") - quantity("304.38 J mol^-1 K^-1")
    standard = _thermodynamics.gibbs_change(enthalpy, room, entropy)
    constant = _thermodynamics.equilibrium_constant(standard, room)

    # Pick pressures whose quotient is the constant: 1 bar of N2O4 and the
    # square root of the constant, in bar, of NO2. There the reaction should
    # gain nothing by going either way.
    mixture = {_pair: bar, _single: sqrt(constant) * bar}
    left = _thermodynamics.gibbs_at(standard, room, reaction_quotient(_split, mixture, bar))

    # The constant comes out near 0.148; mass action holds there; and the Gibbs
    # energy of the reaction is zero, so it has stopped falling.
    return (
        abs(constant - exact("0.148")) < exact("0.001")
        and mass_action(_split, mixture, constant, bar)
        and agrees(left, quantity("0 J/mol"))
    )


@theorem
def a_mixture_with_no_reactant_has_no_quotient():
    """No N2O4 gives no quotient, and a constant of none says nothing, so the laws refuse both."""
    empty = {_pair: quantity("0 mol/L"), _single: quantity("0.1 mol/L")}
    return (
        mass_action.applies(_split, _mixture, exact("0.02"))
        and not mass_action.applies(_split, empty, exact("0.02"))
        and not mass_action.applies(_split, _mixture, exact(0))
        and moves_forward.applies(_split, _mixture, exact("0.05"))
        and not moves_forward.applies(_split, empty, exact("0.05"))
    )
