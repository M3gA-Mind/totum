"""A pathway is reactions in a row, each feeding the next, and it adds up to one reaction.

Each step must balance its atoms and its charge, as any reaction must. The net reaction of a
pathway is then the sum of its steps, less what one step makes and a later one uses up. Adding
balanced steps can only give a balanced sum, so the net reaction needs no check of its own; the
theorems here check instead that it is the one the textbooks write.

Glycolysis is written as in the table of Garrett and Grisham (Biochemistry, 3rd edition, 2005,
pages 582 and 583), with the charged forms of `metabolites`. A pathway says which molecules turn
into which. It says nothing about how fast, whether a cell has the enzymes for it, or whether
other routes join it in a real cell.
"""

# The molecules of metabolism, in the charged forms they take in a cell, and the
# checks that a reaction keeps its atoms and its charge.
_m = use("metabolites")
_conservation = use("conservation")
_glucose, _water, _proton, _phosphate = _m.glucose, _m.water, _m.proton, _m.phosphate
_atp, _adp, _nad, _nadh = _m.atp, _m.adp, _m.nad, _m.nadh


def _mixture(amounts):
    """The mixture with these amounts, or None if there is nothing."""
    # Add up count times species for each species, leaving out any with no
    # amount.
    terms = [count * species for species, count in amounts.items() if count]
    if not terms:
        return None
    total = terms[0]
    for term in terms[1:]:
        total = total + term
    return total


def _checked(steps):
    """The steps, each a reaction and how many times it runs, a whole number from 1 up."""
    for entry in steps:
        # Each entry is a pair: (reaction, times).
        if not (isinstance(entry, tuple) and len(entry) == 2 and isinstance(entry[0], Reaction)):
            raise ChemError(
                f"each step of a pathway is a reaction with how many times it runs, such as "
                f"(step, 2), not {entry!r}"
            )
        times = entry[1]
        if isinstance(times, bool) or not isinstance(times, int) or times < 1:
            raise ChemError(
                f"a step runs a whole number of times, 1 or more, not {times!r}; to run it "
                "backwards, write step.reverse()"
            )
    return steps


def net(steps):
    """The reaction that a pathway adds up to.

    `steps` lists each reaction with how many times it runs, such as `[(step, 2)]`. What one step
    makes and another uses cancels, and only what is left on each side is written.
    """
    # How much of each species the whole pathway gains (plus) or loses (minus).
    change = {}
    for step, times in _checked(steps):
        for species, count in step.reactants.amounts.items():
            change[species] = change.get(species, 0) - times * count
        for species, count in step.products.amounts.items():
            change[species] = change.get(species, 0) + times * count

    # What is lost goes on the left, what is gained on the right, and what
    # cancels on neither.
    used = _mixture({s: -n for s, n in change.items() if n < 0})
    made = _mixture({s: n for s, n in change.items() if n > 0})
    if used is None or made is None:
        raise ChemError("a pathway that makes nothing, or uses nothing, has no net reaction")
    return reaction(used >> made)


@law(
    always=(
        "Atoms and charge are conserved in every chemical step, so a pathway of balanced steps "
        "adds up to a balanced reaction."
    ),
    source=(
        "OpenStax Chemistry 2e, §4.1, Balancing Equations (conservation of matter); "
        "OpenStax University Physics Volume 2, §5.1, Electric Charge (conservation of charge)"
    ),
)
def each_step_balances(steps):
    """Each step of a pathway keeps every element and the charge.

    A pathway whose steps balance adds up to a reaction that balances too.
    """
    return all(
        _conservation.atoms_are_conserved(step) and _conservation.charge_is_conserved(step)
        for step, _ in _checked(steps)
    )


def made(species, steps):
    """How many of a molecule a pathway makes in all; a negative number is how many it uses."""
    total = net(steps)
    return amount(species, total.products) - amount(species, total.reactants)


# The ten steps of glycolysis. Steps 6 to 10 run twice for each glucose, once for each of the two
# molecules of glyceraldehyde 3-phosphate that it splits into.
hexokinase = reaction(_glucose + _atp >> _m.glucose_6_phosphate + _adp + _proton)
phosphoglucose_isomerase = reaction(_m.glucose_6_phosphate >> _m.fructose_6_phosphate)
phosphofructokinase = reaction(
    _m.fructose_6_phosphate + _atp >> _m.fructose_bisphosphate + _adp + _proton
)
aldolase = reaction(
    _m.fructose_bisphosphate >> _m.dihydroxyacetone_phosphate + _m.glyceraldehyde_3_phosphate
)
triose_phosphate_isomerase = reaction(
    _m.dihydroxyacetone_phosphate >> _m.glyceraldehyde_3_phosphate
)
glyceraldehyde_phosphate_dehydrogenase = reaction(
    _m.glyceraldehyde_3_phosphate + _phosphate + _nad >> _m.bisphosphoglycerate + _nadh + _proton
)
phosphoglycerate_kinase = reaction(_m.bisphosphoglycerate + _adp >> _m.phosphoglycerate_3 + _atp)
phosphoglycerate_mutase = reaction(_m.phosphoglycerate_3 >> _m.phosphoglycerate_2)
enolase = reaction(_m.phosphoglycerate_2 >> _m.phosphoenolpyruvate + _water)
pyruvate_kinase = reaction(_m.phosphoenolpyruvate + _adp + _proton >> _m.pyruvate + _atp)

# Glycolysis: each step with how many times it runs for one glucose.
glycolysis = [
    (hexokinase, 1),
    (phosphoglucose_isomerase, 1),
    (phosphofructokinase, 1),
    (aldolase, 1),
    (triose_phosphate_isomerase, 1),
    (glyceraldehyde_phosphate_dehydrogenase, 2),
    (phosphoglycerate_kinase, 2),
    (phosphoglycerate_mutase, 2),
    (enolase, 2),
    (pyruvate_kinase, 2),
]

# Lactate dehydrogenase, which a muscle short of oxygen uses to make NAD+ again.
lactate_dehydrogenase = reaction(_m.pyruvate + _nadh + _proton >> _m.lactate + _nad)
fermentation = [*glycolysis, (lactate_dehydrogenase, 2)]


@theorem
def every_step_of_glycolysis_balances():
    """Each of the ten steps keeps its atoms and charge, so the pathway does too."""
    return each_step_balances(glycolysis)


@theorem
def glycolysis_is_the_textbook_reaction():
    """The ten steps add up to the net reaction of glycolysis that the textbooks write.

    That is glucose + 2 NAD+ + 2 ADP + 2 Pi -> 2 pyruvate + 2 NADH + 2 ATP + 2 H2O + 2 H+, as
    Garrett and Grisham write it. The sum here is worked out from the steps, so a step written
    wrong would show.
    """
    textbook = reaction(
        _glucose + 2 * _nad + 2 * _adp + 2 * _phosphate
        >> 2 * _m.pyruvate + 2 * _nadh + 2 * _atp + 2 * _water + 2 * _proton
    )
    return net(glycolysis) == textbook


@theorem
def glycolysis_makes_two_atp_and_two_nadh():
    """It spends 2 ATP in steps 1 and 3, and makes 4 in steps 7 and 10: 2 for each glucose."""
    return made(_atp, glycolysis) == 2 and made(_nadh, glycolysis) == 2


@theorem
def fermentation_gives_back_the_nad():
    """Turning pyruvate into lactate uses up the NADH, so glycolysis can go on without oxygen."""
    return made(_nad, fermentation) == 0 and made(_m.lactate, fermentation) == 2


@theorem
def burning_glucose_takes_six_oxygen():
    """Glucose + 6 O2 -> 6 CO2 + 6 H2O: the coefficients that `balance` finds, and no others."""
    # Leave the coefficients to `balance`, and check what it finds.
    burnt = balance(_glucose + oxygen >> carbon_dioxide + _water)
    return (
        amount(oxygen, burnt.reactants) == 6
        and amount(carbon_dioxide, burnt.products) == 6
        and amount(_water, burnt.products) == 6
        and amount(_glucose, burnt.reactants) == 1
    )


@theorem
def a_pathway_that_makes_nothing_is_refused():
    """A step and its reverse cancel, so they add up to no reaction at all."""
    # The pathway should be refused with a ChemError; returning a reaction would
    # be wrong.
    try:
        net([(enolase, 1), (enolase.reverse(), 1)])
    except ChemError:
        return True
    return False
