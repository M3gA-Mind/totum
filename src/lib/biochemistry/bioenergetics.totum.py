"""The energy of the chemistry of life, counted in ATP.

A cell pays for its work with ATP, which gives up energy when it is split into ADP and phosphate.
A pathway can go forwards only if its Gibbs energy falls, and a cell makes ATP by joining a
reaction that falls a long way, such as breaking down glucose, to one that climbs.

The energies are eQuilibrator's (https://equilibrator.weizmann.ac.il, read on 2026-12-14). It
estimates them from measured ones by the component contribution method (Noor et al. 2013, PLoS
Computational Biology 9:e1003098; Beber et al. 2022, Nucleic Acids Research 50:D603), at pH 7.5,
pMg 3, an ionic strength of 0.25 M, and 298.15 K. The "+-" that it prints is taken here as the
standard uncertainty. If it is wider than that, such as a 95% interval, the bounds here are wider
than they need to be, and no claim rests on them being narrow. Its equations leave out H+, because
the pH is fixed; the pathways here write it.

The estimates describe reactions in solution at stated concentrations. In a cell the
concentrations differ from place to place and moment to moment, and a pathway that falls here
may not in every cell.
"""

use("sources")

# The molecules of metabolism, the steps that join them, and the Gibbs energy of
# a reaction.
_m = use("metabolites")
_pathways = use("pathways")
_thermodynamics = use("thermodynamics")

# Where the energies come from, and the temperature that they are given at: 25
# degrees Celsius.
room = quantity("298.15 K")

atp_hydrolysis = reaction(_m.atp + _m.water >> _m.adp + _m.phosphate + _m.proton)
"""ATP is split by water into ADP and phosphate, giving up a proton."""

atp_split = measured("-29.6(6) kJ/mol", "equilibrator-3", temperature=room, ph=exact("7.5"))
"""The Gibbs energy of splitting ATP, with everything but water at 1 M."""

atp_split_at_millimolar = measured(
    "-46.8(6) kJ/mol", "equilibrator-3", temperature=room, ph=exact("7.5")
)
"""The same, with ATP, ADP, and phosphate each at 1 mM, nearer to what a cell holds."""

glycolysis_with_atp = measured(
    "-92.3(31) kJ/mol", "equilibrator-3", temperature=room, ph=exact("7.5")
)
"""Glucose + 2 NAD+ + 2 ADP + 2 Pi -> 2 pyruvate + 2 NADH + 2 ATP + 2 H2O, at 1 M."""

glycolysis_without_atp = measured(
    "-151.6(33) kJ/mol", "equilibrator-3", temperature=room, ph=exact("7.5")
)
"""Glucose + 2 NAD+ -> 2 pyruvate + 2 NADH, the same sugar broken down with no ATP made, at 1 M."""

burning_glucose = measured(
    "-2927.8(495) kJ/mol", "equilibrator-3", temperature=room, ph=exact("7.5")
)
"""Glucose + 6 O2 -> 6 CO2 + 6 H2O, with oxygen and carbon dioxide dissolved in water, at 1 M."""

# No change in Gibbs energy, per mole.
_nothing = quantity("0 kJ/mol")


@law(
    always=(
        "The second law at constant temperature and pressure: a reaction goes forwards only if its "
        "Gibbs energy falls, whatever its rate or its enzymes."
    ),
    source="OpenStax Chemistry 2e, §16.4, Free Energy, Table 16.3: a spontaneous process has dG < 0",
)
def runs_downhill(energy):
    """A reaction or a pathway can go forwards only if its Gibbs energy falls.

    This says nothing about how fast it goes, or whether a cell has the enzymes for it.
    """
    return energy < _nothing


def at_concentrations(standard, quotient):
    """The Gibbs energy of a reaction at room temperature, away from 1 M (mass action)."""
    return _thermodynamics.gibbs_at(standard, room, quotient)


@theorem
def splitting_atp_balances():
    """ATP4- + H2O -> ADP3- + HPO4 2- + H+ keeps its atoms and its charge."""
    return balanced(atp_hydrolysis)


@theorem
def splitting_atp_runs_downhill_and_more_so_in_a_cell():
    """ATP gives up energy at 1 M, and more at the low concentrations of a cell."""
    return (
        runs_downhill(atp_split)
        and runs_downhill(atp_split_at_millimolar)
        and atp_split_at_millimolar < atp_split
    )


@theorem
def a_millimolar_cell_is_mass_action():
    """The energy at 1 mM is the energy at 1 M, plus RT ln Q, with Q = (1/1000)(1/1000)/(1/1000).

    eQuilibrator gives both numbers, so this does not test it against anything else. It checks
    that the concentrations are read as eQuilibrator means them, and that mass action here agrees.
    """
    # ADP and phosphate made, over ATP used up, each at a thousandth of 1 M.
    # Water does not count.
    millimolar = exact("1/1000")
    quotient = millimolar * millimolar / millimolar
    return agrees(at_concentrations(atp_split, quotient), atp_split_at_millimolar)


@theorem
def glycolysis_still_runs_after_making_atp():
    """Making 2 ATP climbs, but breaking down the glucose falls further, so the whole runs."""
    return (
        # Two ATP are made, the whole still falls, and the fall without them
        # pays for both.
        _pathways.made(_m.atp, _pathways.glycolysis) == 2
        and runs_downhill(glycolysis_with_atp)
        and 2 * -atp_split < -glycolysis_without_atp
    )


@theorem
def glycolysis_frees_less_than_a_tenth_of_what_burning_does():
    """Breaking glucose into pyruvate frees under a tenth of the energy of burning it with oxygen.

    So the cell gets most of its energy from what comes after glycolysis, which needs oxygen.
    """
    return 10 * -glycolysis_without_atp < -burning_glucose
