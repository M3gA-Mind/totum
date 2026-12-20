"""Chain reactions carried by atoms and molecules with an unpaired electron.

Light splits a halogen molecule into two atoms. Each atom takes a hydrogen from an alkane, and the
alkyl radical that is left takes a halogen atom from another halogen molecule, which sets a new
atom free. These two steps repeat until two radicals meet. Each is a `mechanism` with one-electron
arrows, so the products follow from the arrows. Here the heat of each step comes from measured bond
energies, the share of each product from the number of each kind of hydrogen times a reactivity,
and the speed of the chain from following every concentration step by step. It says what a kind of
reaction does with a stated alkane and halogen, and not what any flask will give.
"""

use("sources")

# Other programs of the library: physical constants, the rate of crossing a
# barrier (Eyring), and `simulation`, whose `middle` gives the centre of a
# number's bounds.
_constants = use("constants")
_barriers = use("barriers")
_counting = use("counting")
_simulation = use("simulation")

# The gas constant R, Boltzmann's constant k, and Planck's constant h.
_R, _k, _h = _constants.gas_constant, _constants.boltzmann, _constants.planck

# Room temperature, 25 C, at which most of the shares below were measured.
_ROOM = quantity("298 K")

# ---- The steps, as arrows of one electron each.


def _halogen_atom():
    """A site for one halogen atom (F, Cl, Br, or I) with an unpaired
    electron."""
    return site(F, Cl, Br, I, unpaired=1)


def _light_splits():
    """A halogen molecule falls apart, and each atom keeps one electron of the bond."""
    one, other = site(F, Cl, Br, I), site(F, Cl, Br, I)
    return mechanism(
        one - other,
        arrow(one - other, one, electrons=1),
        arrow(one - other, other, electrons=1),
    )


def _atom_takes_hydrogen():
    """A halogen atom pairs its odd electron with one from a C-H bond, leaving a carbon radical."""
    halogen, hydrogen, carbon = _halogen_atom(), site(H), site(C)
    return mechanism(
        (halogen, hydrogen - carbon),
        arrow(halogen, halogen - hydrogen, electrons=1),
        arrow(hydrogen - carbon, hydrogen - halogen, electrons=1),
        arrow(hydrogen - carbon, carbon, electrons=1),
    )


def _radical_takes_halogen():
    """A carbon radical pairs its odd electron with one from X-X, which leaves an atom."""
    carbon, near, far = site(C, unpaired=1), site(F, Cl, Br, I), site(F, Cl, Br, I)
    return mechanism(
        (carbon, near - far),
        arrow(carbon, carbon - near, electrons=1),
        arrow(near - far, carbon - near, electrons=1),
        arrow(near - far, far, electrons=1),
    )


def _radicals_meet():
    """Two radicals pair their odd electrons into a bond, and the chain ends."""
    one, other = site(F, Cl, Br, I, C, unpaired=1), site(F, Cl, Br, I, C, unpaired=1)
    return mechanism(
        (one, other),
        arrow(one, one - other, electrons=1),
        arrow(other, one - other, electrons=1),
    )


# Each step, built once. Called on molecules, a step gives every reaction its
# arrows allow.
light_splits = _light_splits()
atom_takes_hydrogen = _atom_takes_hydrogen()
radical_takes_halogen = _radical_takes_halogen()
radicals_meet = _radicals_meet()

# Each halogen by its symbol: as the molecule X2, and as the element X.
_halogens = {"F": fluorine, "Cl": chlorine, "Br": bromine, "I": iodine}
_atoms = {"F": F, "Cl": Cl, "Br": Br, "I": I}


def _alone(symbol):
    """A lone halogen atom, named by its symbol, as a molecule with one unpaired
    electron."""
    return molecule(_atoms[symbol](unpaired=1))


def _unpaired(species):
    """How many unpaired electrons a species has: none if no bonds are drawn."""
    return species.graph.unpaired if species.graph is not None else 0


def _electrons_alone(mixture):
    """How many unpaired electrons a mixture holds, each species counted as
    often as it is there."""
    return sum(_unpaired(s) * n for s, n in mixture.amounts.items())


def carrying_steps(alkane, symbol):
    """The two steps that repeat: the atom takes a hydrogen, then the radical takes a halogen.

    Each step is a list of what the mechanism found, one reaction for each different product.
    """
    taken = atom_takes_hydrogen(_alone(symbol), alkane)

    # Each radical that the first step can leave goes on to meet a halogen
    # molecule.
    given = [radical_takes_halogen(_radical_of(r), _halogens[symbol]) for r in taken]
    return taken, given


def _radical_of(found):
    """The one product of a reaction that has an unpaired electron: the radical
    it leaves."""
    (radical,) = (s for s in found.products.amounts if _unpaired(s))
    return radical


def net_of(first, second):
    """What two steps do together, with what the first makes and the second uses crossed out."""
    start, end = {}, {}

    # Add up what goes into both steps, and what comes out of both.
    for into, steps in ((start, "reactants"), (end, "products")):
        for step in (first, second):
            for species, n in getattr(step, steps).amounts.items():
                into[species] = into.get(species, 0) + n

    # What is on both sides is made and used up again, so only what is left over
    # is kept.
    left = {s: n - end.get(s, 0) for s, n in start.items() if n > end.get(s, 0)}
    right = {s: n - start.get(s, 0) for s, n in end.items() if n > start.get(s, 0)}
    return left, right


@theorem
def the_two_carrying_steps_add_up_to_the_whole_reaction_and_keep_the_radicals():
    """Cl + CH4 then CH3 + Cl2 make CH4 + Cl2 -> CH3Cl + HCl, with one radical before and after."""
    # Methane's four hydrogens are all alike, so each step finds one reaction.
    (first,), (second,) = [found for found in carrying_steps(methane, "Cl")]
    (second,) = second
    left, right = net_of(first, second)
    methyl_chloride = molecule(C(H * 3) - Cl)

    # The net is the whole substitution, and each step has one radical in and
    # one out.
    return (
        dict(left) == {methane: 1, chlorine: 1}
        and dict(right) == {methyl_chloride: 1, hydrogen_chloride: 1}
        and _electrons_alone(first.reactants) == _electrons_alone(first.products) == 1
        and _electrons_alone(second.reactants) == _electrons_alone(second.products) == 1
    )


@theorem
def light_and_meeting_make_and_end_two_radicals_and_chlorine_gives_two_atoms():
    """Splitting Cl2 makes two atoms with an odd electron each, and two methyls meeting end both."""
    (split,) = light_splits(chlorine)

    # A methyl radical, CH3 with one unpaired electron; two of them that meet
    # make ethane.
    methyl = molecule(C(H * 3, unpaired=1))
    (met,) = radicals_meet(methyl, methyl)
    return (
        _electrons_alone(split.reactants) == 0
        and _electrons_alone(split.products) == 2
        and dict(met.products.amounts) == {ethane: 1}
        and _electrons_alone(met.reactants) == 2
        and _electrons_alone(met.products) == 0
    )


# ---- Heats of the carrying steps, from bond energies.

# CRC Handbook of Chemistry and Physics, "Bond Dissociation Energies" (Yu-Ran Luo), D(298 K) in
# kJ/mol, read from the copy at https://wiki.ch.ic.ac.uk/images/5/54/CCbonddiss.pdf. Table 1 has
# the diatomics, Table 3 the polyatomic ones. Cl-Cl is twice the enthalpy of formation of a gas
# Cl atom in its Table 2, 121.301(8), because the Cl-Cl row of the copy that was read is garbled.
_H_X = {  # D(H-X), Table 1
    "F": measured("569.680(11) kJ/mol", "luo-bond-dissociation"),
    "Cl": measured("431.361(13) kJ/mol", "luo-bond-dissociation"),
    "Br": measured("366.16(20) kJ/mol", "luo-bond-dissociation"),
    "I": measured("298.26(10) kJ/mol", "luo-bond-dissociation"),
}
_X_X = {  # D(X-X), Table 1, and Table 2 for chlorine
    "F": measured("158.670(96) kJ/mol", "luo-bond-dissociation"),
    "Cl": measured("242.602(16) kJ/mol", "luo-bond-dissociation"),
    "Br": measured("193.859(120) kJ/mol", "luo-bond-dissociation"),
    "I": measured("152.25(57) kJ/mol", "luo-bond-dissociation"),
}
_CH3_X = {  # D(CH3-X), Table 3
    "F": measured("460.2(84) kJ/mol", "luo-bond-dissociation"),
    "Cl": measured("350.2(17) kJ/mol", "luo-bond-dissociation"),
    "Br": measured("294.1(21) kJ/mol", "luo-bond-dissociation"),
    "I": measured("238.9(21) kJ/mol", "luo-bond-dissociation"),
}

# D(CH3-H), the C-H bond of methane that the first step breaks, Table 3.
_CH3_H = measured("439.3(4) kJ/mol", "luo-bond-dissociation")


def step_heat(broken, formed):
    """The heat taken in by a step: the bond that it breaks less the bond that it makes."""
    return broken - formed


def _known_halogen(symbol):
    """Refuse a halogen whose bond energies are not listed here."""
    if symbol not in _H_X:
        raise ChemError(f"no bond energies are listed for {symbol!r}: choose from {sorted(_H_X)}")


def first_step_heat(symbol):
    """X + CH4 -> HX + CH3: breaks C-H and makes H-X."""
    _known_halogen(symbol)
    return step_heat(_CH3_H, _H_X[symbol])


def second_step_heat(symbol):
    """CH3 + X2 -> CH3X + X: breaks X-X and makes C-X."""
    _known_halogen(symbol)
    return step_heat(_X_X[symbol], _CH3_X[symbol])


def _two_bond_energies(heat, broken, formed):
    """The energies of the bond that breaks and of the one that forms are above zero."""
    return broken > 0 * broken and formed > 0 * formed


@law(
    when=_two_bond_energies,
    source=(
        "OpenStax Chemistry 2e, §7.5, Strengths of Ionic and Covalent Bonds (average bond energies)"
    ),
    source=(
        "OpenStax Chemistry 2e, §7.5, Strengths of Ionic and Covalent Bonds (average bond energies)"
    ),
)
def heat_of_a_step(heat, broken, formed):
    """A step takes in the energy of the bond that it breaks and gives out that of the one it makes.

    This holds for bonds measured in the same state, as these are (gases at 298 K); the heats are
    as exact as the bond energies, which are known to a few kJ/mol (to 25 for C-F), so a heat
    closer than that to another is not told apart from it.
    """
    # 30 kJ/mol is a little above the widest bound of these bond energies, 25
    # for C-F.
    return agrees(heat, step_heat(broken, formed), within=quantity("30 kJ/mol"))


@law(
    always=(
        "A step must climb to its end, so a step that takes in heat has a barrier at least as "
        "high, and no barrier is below zero."
    ),
    source=(
        "Wikipedia, Energy profile (chemistry), "
        "https://en.wikipedia.org/wiki/Energy_profile_(chemistry), read on 2026-12-20"
    ),
    source=(
        "Wikipedia, Energy profile (chemistry), "
        "https://en.wikipedia.org/wiki/Energy_profile_(chemistry), read on 2026-12-20"
    ),
)
def a_step_climbs_at_least_its_heat(barrier, heat):
    """The barrier of a step is no lower than its heat, and no lower than zero.

    An uphill step must climb to its end, so its barrier is at least what it takes in. Nothing
    is said of how much higher.
    """
    return barrier >= heat and barrier >= 0 * heat


@theorem
def chlorine_takes_a_hydrogen_a_little_uphill_and_each_chain_turn_gives_off_heat():
    """The heats of both steps of each halogen, from the bond energies of the CRC Handbook.

    First step, in kJ/mol: F -130.4, Cl +7.9, Br +73.1, I +141.0. Second step: F -301.5,
    Cl -107.6, Br -100.2, I -86.7. A turn of the chain gives out 431.9 (F), 99.7 (Cl), 27.1 (Br),
    and takes in 54.3 (I).
    """
    # A turn of the chain is the two carrying steps, one after the other.
    first = {s: first_step_heat(s) for s in ("F", "Cl", "Br", "I")}
    second = {s: second_step_heat(s) for s in first}
    turn = {s: first[s] + second[s] for s in first}
    kj = quantity("1 kJ/mol")

    # A negative heat is given out, and a positive one taken in.
    return (
        agrees(first["F"], -exact("130.4") * kj, within=exact("2") * kj)
        and agrees(first["Cl"], exact("7.9") * kj, within=exact("2") * kj)
        and agrees(first["Br"], exact("73.1") * kj, within=exact("2") * kj)
        and agrees(first["I"], exact("141.0") * kj, within=exact("2") * kj)
        and second["F"] < -exact("250") * kj
        and turn["F"] < turn["Cl"] < turn["Br"] < 0 * kj < turn["I"]
        # The law holds for chlorine's first step, and tells it from a heat of
        # the opposite sign.
        and heat_of_a_step(first["Cl"], _CH3_H, _H_X["Cl"])
        and not heat_of_a_step(-first["Cl"], _CH3_H, _H_X["Cl"])
    )


# Cl + CH4 -> HCl + CH3, measured from 200 to 500 K by flash photolysis and resonance
# fluorescence (14 temperatures), fitted to k = 5.44e-19 T^2.50 exp(-608/T) cm^3/molecule/s:
# Whytock, Lee, Michael, Payne, Stief, J. Chem. Phys. 66 (1977), abstract opened at
# https://ntrs.nasa.gov/citations/19770044144 . Only the fit is given there, with no error bar
# on it, so the uncertainty here is the last digit of each number.


def chlorine_atom_on_methane(temperature):
    """The measured rate constant of Cl + CH4, in L/mol/s, from the fit that covers 200 to 500 K."""
    if not quantity("200 K") <= temperature <= quantity("500 K"):
        raise ChemError(
            f"the fit covers 200 K to 500 K, and the temperature is {temperature}: "
            "ask for one in it"
        )

    # The fit takes T in kelvin and gives cm^3 per molecule per second; T^2.50
    # is T^2 times root T.
    t = temperature / quantity("1 K")
    per_molecule = (
        measured("5.44(1)e-19", "whytock-1977")
        * t**2
        * sqrt(t)
        * exp(-measured("608(1)", "whytock-1977") / t)
    )

    # Per mole instead of per molecule (times Avogadro's number), and 1 cm^3 is
    # 1e-3 L.
    return per_molecule * _constants.avogadro * quantity("1e-3 L/mol/s") / quantity("1 mol^-1")


def _ceiling(heat, temperature):
    """The fastest a step can go: Eyring's rate for a barrier no lower than its heat."""
    # The barrier is set at the heat itself, and 2 molecules meet in the step,
    # so it is in L/mol/s.
    return _barriers.eyring_constant(heat, temperature, 2)


def _refuses_outside_the_fit():
    """Whether 600 K, outside the fit, is refused, with the range named."""
    try:
        chlorine_atom_on_methane(quantity("600 K"))
    except ChemError as error:
        return "200 K to 500 K" in str(error)
    return False


@theorem
def iodine_cannot_carry_the_chain_and_chlorine_runs_far_below_its_ceiling():
    """An iodine atom is capped 5e19 times below what is measured for chlorine, on methane at 298 K.

    The barrier of an uphill step is at least its heat (+141 kJ/mol for iodine). The heat is an
    enthalpy and Eyring's barrier a free energy, so the cap holds only if T times the entropy of
    activation does not take 85 kJ/mol off the heat (a gain of 290 J/mol/K), which is the room that
    the factor of 1e15 below leaves. At 298 K that
    caps the rate constant at 1.2e-12 L/mol/s: one hydrogen in 1e12 seconds at 1 mol/L. Chlorine,
    with a heat of +7.9, is capped at 2.5e11, and is measured at 6.5e7 L/mol/s (to 2%, as the
    fit is rounded): well under its ceiling, as a barrier above the heat needs.
    """
    kj = quantity("1 kJ/mol")

    # The most each atom could do on methane at room temperature, against what
    # chlorine does.
    iodine_cap = _ceiling(first_step_heat("I"), _ROOM)
    chlorine_cap = _ceiling(first_step_heat("Cl"), _ROOM)
    measured_chlorine = chlorine_atom_on_methane(_ROOM)
    per_second = quantity("1 L/mol/s")
    return (
        iodine_cap < exact("1e-10") * per_second
        and measured_chlorine < chlorine_cap
        and iodine_cap < measured_chlorine / exact("1e15")
        # The measured 6.5e7 L/mol/s, to within about 5%.
        and measured_chlorine > exact("6.2e7") * per_second
        and measured_chlorine < exact("6.9e7") * per_second
        # The measured rate rises steeply with the temperature, over the range
        # of the fit.
        and chlorine_atom_on_methane(quantity("500 K"))
        > 50 * chlorine_atom_on_methane(quantity("200 K"))
        and _refuses_outside_the_fit()
        # A barrier below the heat of the step, or below zero, breaks the law.
        and a_step_climbs_at_least_its_heat(quantity("28 kJ/mol"), first_step_heat("Cl"))
        and not a_step_climbs_at_least_its_heat(quantity("3 kJ/mol"), first_step_heat("Cl"))
        and not a_step_climbs_at_least_its_heat(-1 * kj, first_step_heat("F"))
    )


@theorem
def fluorine_gives_out_more_heat_in_one_turn_than_the_carbon_carbon_bond_of_ethane_holds():
    """One turn of the chain with F gives out 432 kJ/mol; ethane's C-C bond holds 377.4 kJ/mol.

    So the heat of one turn, kept in the molecule that it is made in, could break a bond between
    carbons. For Cl it is 100 and for Br 27. It says nothing of how fast heat leaves. The
    C-C energy is from the CRC Handbook, Table 3, CH3-CH3, 377.4(8) kJ/mol.
    """
    carbon_carbon = measured("377.4(8) kJ/mol", "luo-bond-dissociation")

    # The heat given out by one turn, as a positive number, for each halogen
    # whose turn gives heat.
    turn = {s: -(first_step_heat(s) + second_step_heat(s)) for s in ("F", "Cl", "Br")}
    return turn["F"] > carbon_carbon > turn["Cl"] > turn["Br"]


# ---- Which hydrogen is taken.


def _kind(graph, i):
    """How many carbons the carbon at `i` is joined to: 1 for primary, 2 secondary, 3 tertiary."""
    # Carbon is element number 6.
    return sum(graph.atoms[j].element.number == 6 for j in graph.neighbours[i])


def hydrogens_by_kind(alkane):
    """How many hydrogens are on primary, secondary, and tertiary carbons, as a dictionary."""
    graph = alkane.graph
    if graph is None:
        raise ChemError(
            f"draw the bonds of {alkane}: a formula does not say which carbon each H is on"
        )

    # Each hydrogen (element 1) is bonded to one carbon, and is counted by that
    # carbon's kind.
    counts = {}
    for i, atom in enumerate(graph.atoms):
        if atom.element.number == 1:
            (carbon,) = graph.neighbours[i]
            counts[_kind(graph, carbon)] = counts.get(_kind(graph, carbon), 0) + 1
    return counts


def kinds_the_mechanism_finds(alkane):
    """The kind of carbon that each product of the hydrogen-taking step is a radical on."""
    # Chlorine stands for any halogen: which radicals there can be depends on
    # the alkane alone.
    kinds = []
    for found in atom_takes_hydrogen(_alone("Cl"), alkane):
        radical = _radical_of(found)
        # The carbon that is left with the unpaired electron.
        (at,) = (i for i, a in enumerate(radical.graph.atoms) if a.unpaired)
        kinds.append(_kind(radical.graph, at))
    return kinds


def product_shares(alkane, reactivity):
    """The share of each kind of product: hydrogens of a kind times their reactivity, over the sum.

    `reactivity` says how many times faster one hydrogen of each kind is taken than a primary
    one. The mechanism finds which products there are; if it finds two of one kind (as
    2-methylbutane has two primary radicals), this is refused, since the shares are by kind.
    """
    kinds = kinds_the_mechanism_finds(alkane)
    if len(set(kinds)) != len(kinds):
        raise ChemError(f"{alkane} gives several products of one kind; shares here are by kind")
    counts = hydrogens_by_kind(alkane)
    missing = [kind for kind in kinds if kind not in reactivity]
    if missing:
        raise ChemError(f"give a reactivity for the kinds {missing}")
    _none_below_zero("reactivity", reactivity)

    # Each kind weighs as much as its number of hydrogens times how fast each
    # one is taken.
    weights = {kind: counts[kind] * reactivity[kind] for kind in kinds}
    total = sum(weights.values())
    if not total > 0:
        raise ChemError("at least one kind of hydrogen must react: every reactivity here is zero")
    return {kind: weight / total for kind, weight in weights.items()}


def _none_below_zero(what, by_kind):
    """Refuse a share or reactivity below zero, as nothing can react less than not at all."""
    for kind, value in by_kind.items():
        if value < 0:
            raise ChemError(f"the {what} of kind {kind} must not be below zero: it is {value}")


def reactivities_from(alkane, shares):
    """The reactivity of each kind of hydrogen, relative to a primary one, from measured shares."""
    counts = hydrogens_by_kind(alkane)
    if unknown := [kind for kind in shares if kind not in counts]:
        raise ChemError(f"{alkane} has no hydrogens of the kinds {unknown}, only {sorted(counts)}")
    if missing := [kind for kind in counts if kind not in shares and 1 in shares]:
        raise ChemError(f"give the share of the kinds {missing} too, so that they add up to 1")
    _none_below_zero("share", shares)

    # The share that each single hydrogen of a kind gets.
    each = {kind: share / counts[kind] for kind, share in shares.items()}
    if 1 not in each:
        raise ChemError(
            "the shares must include the primary kind, which the others are set against"
        )
    if not each[1] > 0:
        raise ChemError("the primary share must be above zero, as the others are set against it")

    # Published percents are rounded, so their sum may miss 1 by up to 0.02.
    if abs(_plain(sum(shares.values())) - 1) > exact("0.02"):
        raise ChemError(f"the shares must add up to 1, not {sum(shares.values())}")

    # Each kind, per hydrogen, against a primary hydrogen.
    return {kind: value / each[1] for kind, value in each.items()}


def _plain(x):
    """The middle of a number's bounds, as a plain exact number."""
    middle = _simulation.middle(x)
    # A quantity gives its number; a number with no unit is already plain.
    return getattr(middle, "value", middle)


def to_tenths(reactivity):
    """Reactivities as exact numbers, each the middle of its bounds rounded to a tenth.

    The bounds of a measured share are not carried on: the law below has a tolerance of its own.
    """
    # Times ten, rounded to a whole number, and divided by ten again.
    return {kind: exact(round(_plain(value) * 10)) / 10 for kind, value in reactivity.items()}


def _comparable(share, alkane, kind, reactivity, temperature, calibrated_at):
    """The share is at least 10%, and the temperature is above zero and within 20 K of the one
    the reactivities were set at."""
    zero = 0 * temperature

    # Below a share of 10%, the law can be off by a factor of two (see its
    # docstring).
    return (
        share >= exact("0.1")
        and temperature > zero
        and calibrated_at > zero
        and abs(temperature - calibrated_at) <= quantity("20 K")
    )


@law(
    when=_comparable,
    source=(
        "OpenStax Organic Chemistry, §10.2, Preparing Alkyl Halides from Alkanes: Radical "
        "Halogenation"
    ),
    source=(
        "OpenStax Organic Chemistry, §10.2, Preparing Alkyl Halides from Alkanes: Radical "
        "Halogenation"
    ),
)
def share_follows_count_times_reactivity(
    share, alkane, kind, reactivity, temperature, calibrated_at
):
    """A product's share is the number of its hydrogens times their reactivity, over the total.

    Approximate: to 3 percentage points of the share, for a chain in which the hydrogen step
    decides the product and nothing else does, with reactivities set on another alkane at a
    temperature within 20 K. Three points is a round number above the two disagreements that
    were measured (1 point for chlorine on butane, 2.2 for bromine on butane), and it was not
    worked out from anything else. It lets a factor of two through on a share of 5% or less
    (bromine on butane: 4.2% for the 2% that was measured), so shares under 10% are outside the
    range, and the theorems show the failure there.
    """
    _counting.no_truth_values(kind=kind)
    shares = product_shares(alkane, reactivity)
    if kind not in shares:
        raise ChemError(f"{alkane} gives no product of kind {kind}: the kinds are {sorted(shares)}")

    # Within 3 percentage points, the tolerance that the docstring explains.
    return abs(share - shares[kind]) < exact("0.03")


# Measured shares of the monohalogenated products, as published (whole percents, so each is
# known to half a percent). Where each comes from, all opened in this session:


def _share(percent, source):
    """A whole percent as a number whose bound is half a percent (the bound is three times (17))."""
    # 45 becomes 0.4500(17): the digits in brackets are the uncertainty of the
    # last two places.
    return measured(f"0.{percent:02d}00(17)", source)


# Chlorine on propane, butane, and isobutane. Each share is keyed by the kind of
# carbon that the halogen ends up on: 1 primary, 2 secondary, 3 tertiary.
_CL_PROPANE = {
    1: _share(45, "libretexts-reusch-chlorination"),
    2: _share(55, "libretexts-reusch-chlorination"),
}
_CL_BUTANE = {
    1: _share(30, "openstax-organic-chemistry"),
    2: _share(70, "openstax-organic-chemistry"),
}
_CL_ISOBUTANE = {
    1: _share(65, "openstax-organic-chemistry"),
    3: _share(35, "openstax-organic-chemistry"),
}
# Bauld, "Statistical Effects Can Be Important in Unselective Reactions Like Chlorination",
# https://research.cm.utexas.edu/nbauld/statistics.htm: "tertiary hydrogens are, per hydrogen, more
# reactive than the primary hydrogens ... by a factor of 4.5". No uncertainty or temperature is
# given, so the bound is one unit of the last digit.
_BAULD_TERTIARY = measured("4.5(1)", "bauld-isobutane")

# Bromine on propane and butane at 150 C, from Neuman.
_BR_PROPANE_HOT = {
    1: _share(8, "neuman-organic-chemistry"),
    2: _share(92, "neuman-organic-chemistry"),
}
_BR_BUTANE_HOT = {
    1: _share(2, "neuman-organic-chemistry"),
    2: _share(98, "neuman-organic-chemistry"),
}


@theorem
def propane_and_isobutane_set_the_chlorine_reactivities_and_butane_comes_out_within_a_point():
    """From propane (45:55) and isobutane (65:35), butane's primary share is 29%; it was 30%.

    The factors are 3.7 for a secondary and 4.8 for a tertiary hydrogen, against a primary one.
    Butane was not used to set them, and the products and counts come from the mechanism and the
    drawing. Propane is from LibreTexts (25 C); butane and isobutane are both from OpenStax, which
    gives no temperature for either: 298 K is assumed for both, a guess that the within-20-K range
    cannot check. Bauld (UT Austin) puts the tertiary factor at 4.5, not 4.8; Neuman's table at
    100 C gives 1100/250 = 4.4 for secondary and 1800/250 = 7.2 for tertiary, both against a
    primary hydrogen. Those are other temperatures and averages, so they are not used.
    """
    # Set each factor on the one alkane that has that kind of hydrogen besides
    # primary ones.
    secondary = reactivities_from(propane, _CL_PROPANE)[2]
    tertiary = reactivities_from(isobutane, _CL_ISOBUTANE)[3]
    reactivity = to_tenths({1: exact(1), 2: secondary, 3: tertiary})

    # Then foretell butane, which was not used, and hold it against what was
    # measured.
    guess = product_shares(butane, reactivity)
    return (
        reactivity[2] == exact("3.7")
        and reactivity[3] == exact("4.8")
        and abs(guess[1] - _plain(_CL_BUTANE[1])) < exact("0.02")
        and share_follows_count_times_reactivity(_CL_BUTANE[2], butane, 2, reactivity, _ROOM, _ROOM)
    )


@theorem
def with_chlorine_isobutane_gives_more_primary_than_tertiary_product_in_spite_of_nine_to_one():
    """The tertiary hydrogen is 4.8 times as reactive, but there are nine primary ones.

    So 65% of isobutane's chloride is primary, as OpenStax gives it. The LibreTexts page
    (Reusch) says 65% tertiary for the same reaction; that cannot stand beside its own 3:1
    reactivity of secondary to primary, nor beside OpenStax, which works out 7.2% per primary
    hydrogen. Its number is not used. OpenStax was chosen for that reason, and not because
    it fits something here. The shares are the input of the reactivity, so that the primary share
    is the larger is only the count of nine (from the drawing) against a factor below nine. The
    independent side is Bauld's factor of 4.5, measured apart from OpenStax's shares: it agrees
    with 4.86 from them only to their bounds, and the two differ by 7%.
    """
    counts = hydrogens_by_kind(isobutane)
    reactivity = reactivities_from(isobutane, _CL_ISOBUTANE)
    guess = product_shares(isobutane, reactivity)

    # Nine primary hydrogens and one tertiary, and a factor below nine, so
    # primary wins.
    return (
        counts == {1: 9, 3: 1}
        and guess[1] > guess[3]
        and reactivity[3] < counts[1]
        and agrees(reactivity[3], _BAULD_TERTIARY)
    )


# Bromine on propane at 25 C, to compare with the same reaction at 150 C.
_BR_PROPANE_COLD = {
    1: _share(3, "libretexts-reusch-chlorination"),
    2: _share(97, "libretexts-reusch-chlorination"),
}

# 150 C and 25 C, in kelvin.
_HOT, _WARM = quantity("423 K"), quantity("298 K")


@theorem
def propane_sets_the_bromine_reactivity_and_butane_is_right_about_the_main_product_only():
    """From propane at 150 C (8:92) a secondary hydrogen is 34.5 times a primary one for bromine.

    Butane then gets 4.2% of its primary product, and Neuman measured 2% at the same temperature.
    So the main product (98%) is right to 2.2 points, and the minor one is 2.1 times too large (at
    least 1.7 times, as 2% may be 2.5%): inside the 3 points, but outside the range of the law,
    which leaves out shares under 10% for that reason. The two alkanes carry different factors
    (34.5 from propane, 73.5 from butane alone, to within 26,
    so the two overlap). Neuman's own Table 11.6 gives 40000/500 = 80 for
    secondary over primary at 150 C, an average that is not used; it is near butane's factor, and
    with it butane's primary share would be 1.8%. So it is the propane figure of 8% (3.6% with a
    factor of 80) that does not fit the rest of that book, and nothing here says which is wrong.
    The same factor, used at 25 C where 97% of propane's bromide is secondary, is outside the
    20 K range and is 5 points off.
    """
    reactivity = to_tenths(reactivities_from(propane, _BR_PROPANE_HOT))
    guess = product_shares(butane, reactivity)
    return (
        reactivity[2] == exact("34.5")
        # Butane's main product is right, and its minor one, at 2%, is outside
        # the range.
        and share_follows_count_times_reactivity(
            _BR_BUTANE_HOT[2], butane, 2, reactivity, _HOT, _HOT
        )
        and not share_follows_count_times_reactivity.applies(
            _BR_BUTANE_HOT[1], butane, 1, reactivity, _HOT, _HOT
        )
        # And it is far off there: over one and a half times what was measured.
        and guess[1] > 3 * _BR_BUTANE_HOT[1] / 2
        # At 25 C, 125 K from where the factor was set, the law is out of range
        # and off by 5 points.
        and not share_follows_count_times_reactivity.applies(
            _BR_PROPANE_COLD[2], propane, 2, reactivity, _WARM, _HOT
        )
        and abs(_BR_PROPANE_COLD[2] - product_shares(propane, reactivity)[2]) > exact("0.03")
    )


@theorem
def counting_hydrogens_alone_is_far_from_every_measured_product_share():
    """If every hydrogen were as reactive, butane would give 60% primary; chlorine gives 30%.

    The law fails for that, and for a reactivity set on the wrong kind of hydrogen. A kind with
    no stated reactivity is refused, with the kinds named.
    """
    # Every kind of hydrogen as reactive as every other: the share is then the
    # count alone.
    level = {1: exact(1), 2: exact(1), 3: exact(1)}

    # Isobutane gives a tertiary product, and no reactivity is given for it.
    refused = False
    try:
        product_shares(isobutane, {1: exact(1)})
    except ChemError as error:
        refused = "[3]" in str(error)

    # Butane has six primary hydrogens out of ten.
    return (
        product_shares(butane, level)[1] == exact("0.6")
        and not share_follows_count_times_reactivity(_CL_BUTANE[1], butane, 1, level, _ROOM, _ROOM)
        # A secondary factor of 1.5 is far below the 3.7 that propane gives.
        and not share_follows_count_times_reactivity(
            _CL_PROPANE[2], propane, 2, {1: exact(1), 2: exact("1.5")}, _ROOM, _ROOM
        )
        and refused
    )


@theorem
def the_more_uphill_step_is_the_more_choosy_one_and_choosiness_grows_as_it_cools():
    """Bromine's step is +73 kJ/mol and chlorine's +8, and bromine is the choosier.

    Choosiness is how many times faster a secondary hydrogen of propane is taken than a primary
    one, as a gap of free energy, RT ln of it. At 25 C it is 97 times for bromine and 3.7 for
    chlorine, so the gaps are 11.3 and 3.2 kJ/mol. Both are from the shares of one temperature, so
    like is compared with like. The shares are whole percents: the 3% of bromine is 2.5 to 3.5.

    At 150 C bromine is less choosy: 34 times. That rests on the 8% of propane, which does not fit
    butane well (see above); a share that does, 4%, gives 72 times, which is still less than 97. No
    heat is worked out from the two temperatures, as the percents are too rough for it.
    """
    # How many times a secondary hydrogen of propane beats a primary one, for
    # each case.
    cold = reactivities_from(propane, _BR_PROPANE_COLD)[2]
    hot = reactivities_from(propane, _BR_PROPANE_HOT)[2]
    chlorine = reactivities_from(propane, _CL_PROPANE)[2]

    # A ratio of rates stands for a gap of free energy of RT ln(ratio), at 25 C.
    bromine_gap, chlorine_gap = (_R * _ROOM * log(times) for times in (cold, chlorine))
    return (
        first_step_heat("Cl") < first_step_heat("Br")
        and quantity("10.5 kJ/mol") < bromine_gap < quantity("12 kJ/mol")
        and quantity("3 kJ/mol") < chlorine_gap < quantity("3.4 kJ/mol")
        and hot < exact(72) < cold
    )


# ---- The speed of the chain, from following every concentration.


def _near(x):
    """A number rounded to 1e-16, which keeps the fractions of a long run short."""
    return exact(round(x * 10**16)) / 10**16


def _slopes(state, light, take, give, end_atom, end_alkyl, loss):
    """How fast each amount changes: atoms X, radicals R, alkane S, halogen Y, and product P."""
    x, r, s, y, _made = state
    # The rates of the two carrying steps, and of pairs of atoms and of radicals
    # that meet.
    taking, giving = take * s * x, give * r * y
    meeting_x, meeting_r = end_atom * x * x, end_alkyl * r * r

    # Light makes atoms from X2, half a molecule each; each meeting ends two;
    # each turn makes one P.
    return [
        light - taking + giving - 2 * meeting_x,
        taking - giving - 2 * meeting_r - loss * r,
        -taking,
        -light / 2 - giving + meeting_x,
        giving,
    ]


def _follow_the_chain(light, take, give, end_atom, end_alkyl, loss, alkane, halogen, time):
    """Follow every amount in a chain, step by step, and say how much product was made.

    Atoms X are made by light at `light` mol/L/s (each split makes two), take a hydrogen from the
    alkane at `take`, and the radicals R that this makes take a halogen from X2 at `give`. Two X
    end as X2 at `end_atom`, two R end at `end_alkyl`, and R is also lost at `loss` per second,
    as by oxygen or a wall. Atoms and radicals do not end each other here. The steps are the
    shortest time in which anything changes, rounded down to a power of a half. Halved or quartered,
    they move the answer by under 1e-6 of it, but the bounds of the numbers do not cover them.
    """
    _positive(light=light, take=take, give=give, end_atom=end_atom, end_alkyl=end_alkyl)
    _positive(alkane=alkane, halogen=halogen, time=time)
    if loss < 0 * loss:
        raise ChemError(f"the loss must not be below zero: it is {loss}")

    # Every rate and amount as a bare exact number, in litres, moles, and
    # seconds.
    unit_rate, unit, second = quantity("1 L/mol/s"), quantity("1 mol/L"), quantity("1 s")
    k = [
        (light * second / unit).value,
        (take / unit_rate).value,
        (give / unit_rate).value,
        (end_atom / unit_rate).value,
        (end_alkyl / unit_rate).value,
        (loss * second).value,
    ]
    time_left = (time / second).value

    # At the start there are no atoms, no radicals, and no product yet.
    state = [exact(0), exact(0), (alkane / unit).value, (halogen / unit).value, exact(0)]

    # Each step is shorter than the time in which the fastest process changes
    # anything much.
    while time_left > 0:
        x, r, s, y, _ = state
        quickest = max(k[1] * s, k[2] * y, k[5], 2 * k[3] * x, 2 * k[4] * r)
        # A power of a half, so that the time left stays a simple fraction.
        size = min(time_left, exact(1) / 2 ** int(quickest + 1).bit_length())
        state = _step(state, size, k)
        time_left -= size
    return state[4] * unit


def _step(state, size, k):
    """One step of Runge and Kutta."""

    def slope(at):
        """How fast each amount changes, at the amounts `at`."""
        return _slopes(at, k[0], k[1], k[2], k[3], k[4], k[5])

    def shift(by, move):
        """The amounts of the step's start, moved on for a time `by` at the
        slopes `move`."""
        return [a + b * by for a, b in zip(state, move, strict=True)]

    k1 = slope(state)
    k2 = slope(shift(size / 2, k1))
    k3 = slope(shift(size / 2, k2))
    k4 = slope(shift(size, k3))

    # The four slopes weighed 1, 2, 2, 1, and each amount rounded to keep its
    # fraction short.
    return [
        _near(a + size * (b + 2 * c + 2 * d + e) / 6)
        for a, b, c, d, e in zip(state, k1, k2, k3, k4, strict=True)
    ]


def _positive(**amounts):
    """Refuse an amount, rate, or time that is zero or below, and say which."""
    for name, value in amounts.items():
        if not value > 0 * value:
            raise ChemError(f"the {name} must be above zero: it is {value}")


def _atoms_and_radicals(light, take, give, end_atom, end_alkyl, alkane, halogen):
    """Amounts of atoms and radicals when they are made as fast as pairs of them end.

    Each radical turns into the other kind as fast as the carrying steps say, so there are `r`
    radicals for every atom, and what light makes must equal what pairs end.
    """
    _positive(light=light, take=take, give=give, end_atom=end_atom, end_alkyl=end_alkyl)
    _positive(alkane=alkane, halogen=halogen)

    # Atoms turn into radicals as fast as radicals turn back:
    # take * S * X = give * Y * R.
    ratio = take * alkane / (give * halogen)

    # Light makes atoms as fast as pairs end:
    # light = 2 end_atom X^2 + 2 end_alkyl R^2.
    atoms = sqrt(light / (2 * end_atom + 2 * end_alkyl * ratio**2))
    return atoms, ratio * atoms


def _steady(light, take, give, end_atom, end_alkyl, loss, alkane, halogen, time):
    """Everything is above zero; chains are long and settled; little is used; pairs end them."""
    rates = (light, take, give, end_atom, end_alkyl, alkane, halogen, time)
    if not all(value > 0 * value for value in rates) or loss < 0 * loss:
        return False
    atoms, radicals = _atoms_and_radicals(light, take, give, end_atom, end_alkyl, alkane, halogen)

    # How long a radical lives, and the slowest of that and the two steps: the
    # time to settle.
    lives = (atoms + radicals) / light
    settled = max(lives, 1 / (take * alkane), 1 / (give * halogen))
    made = take * alkane * atoms * time
    by_pairs = 2 * end_atom * atoms**2 + 2 * end_alkyl * radicals**2

    # Each atom from light leads to 10 turns or more; the run is 60 times the
    # time to settle; at most 1% of either reactant is used; and radicals lost
    # alone are 1% or less of those that end in pairs.
    return (
        take * alkane * atoms >= 10 * light
        and time >= 60 * settled
        and 100 * made <= min(alkane, halogen)
        and 100 * loss * radicals <= by_pairs
    )


@reduction(
    of=_follow_the_chain,
    # Two chosen cases inside the range: equal steps with no loss, and a faster
    # first step with a small loss. Each is light, take, give, end_atom,
    # end_alkyl, loss, alkane, halogen, time.
    tried=[
        (
            quantity("1e-6 mol/L/s"),
            quantity("20 L/mol/s"),
            quantity("20 L/mol/s"),
            quantity("1e6 L/mol/s"),
            quantity("1e6 L/mol/s"),
            quantity("0 s^-1"),
            quantity("1 mol/L"),
            quantity("1 mol/L"),
            quantity("60 s"),
        ),
        (
            quantity("1e-6 mol/L/s"),
            quantity("40 L/mol/s"),
            quantity("20 L/mol/s"),
            quantity("1e6 L/mol/s"),
            quantity("1e6 L/mol/s"),
            quantity("0.01 s^-1"),
            quantity("1 mol/L"),
            quantity("1 mol/L"),
            quantity("60 s"),
        ),
    ],
    within=exact("0.06"),
    when=_steady,
)
def chain_product(light, take, give, end_atom, end_alkyl, loss, alkane, halogen, time):
    """The product after a time, from the amounts of atoms and radicals that stay level.

    The chain makes `take * alkane * atoms` each second, where atoms and radicals are made by
    light as fast as pairs of them end, so it goes with the square root of the light.
    """
    _positive(time=time)
    if loss < 0 * loss:
        raise ChemError(f"the loss must not be below zero: it is {loss}")

    # The loss is only checked: the range leaves it too small to count.
    atoms, _ = _atoms_and_radicals(light, take, give, end_atom, end_alkyl, alkane, halogen)
    return take * alkane * atoms * time


def chain_length(light, take, give, end_atom, end_alkyl, alkane, halogen):
    """How many molecules of product each radical made by light leads to, at steady state."""
    atoms, _ = _atoms_and_radicals(light, take, give, end_atom, end_alkyl, alkane, halogen)
    return take * alkane * atoms / light


# A long chain, for every argument after the light: both steps at 40 L/mol/s,
# pairs ending at 1e6 L/mol/s, no loss, 1 mol/L of alkane and of halogen,
# and 60 s. Chosen, not measured.
_LONG = (
    quantity("40 L/mol/s"),
    quantity("40 L/mol/s"),
    quantity("1e6 L/mol/s"),
    quantity("1e6 L/mol/s"),
    quantity("0 s^-1"),
    quantity("1 mol/L"),
    quantity("1 mol/L"),
    quantity("60 s"),
)


@theorem
def four_times_the_light_gives_twice_the_product_and_half_as_long_a_chain():
    """Following every concentration, four times the light makes 1.99 times the product, not 4.

    That is the root, because radicals end in pairs. The ratio is 1.986, within 0.02 of 2 (the two
    products are off the formula by 2.5% and 3.2%), and the formula says exactly 2, so a rate that
    went with the light itself (a ratio of 4) is far from it. Each radical leads to 20 molecules at
    the light of 1e-6 mol/L/s and 10 at four times that: the chain gets shorter as it is lit.
    """
    # Follow the raw chain at two lights, four times apart.
    low, high = quantity("1e-6 mol/L/s"), quantity("4e-6 mol/L/s")
    weak = _follow_the_chain(low, *_LONG)
    strong = _follow_the_chain(high, *_LONG)
    ratio = strong / weak
    return (
        chain_product.applies(low, *_LONG)
        and chain_product.applies(high, *_LONG)
        and abs(ratio - 2) < exact("0.02")
        and abs(ratio - 4) > 1
        # The chain length takes no loss and no time: those are left out.
        and abs(chain_length(low, *_LONG[:4], *_LONG[5:7]) - 20) < exact("0.01")
        and abs(chain_length(high, *_LONG[:4], *_LONG[5:7]) - 10) < exact("0.01")
    )


@theorem
def a_radical_trap_or_a_short_chain_is_outside_the_square_root_and_is_far_off_it():
    """Radicals lost one by one, or a chain of 1.5: the formula is off by 190% (trap) and 19%.

    Radicals lost alone make their number go with the light, not its root, so the product
    differs from the formula; and when each radical leads to only 1.5 molecules the steady
    amounts of atoms and radicals differ. Zero or negative light, time, or amounts are outside
    the range too, and it does not fail on them.
    """
    low = quantity("1e-6 mol/L/s")

    # A trap that takes radicals away one at a time, each at a rate of 5 per
    # second.
    trapped = (low, *_LONG[:4], quantity("5 s^-1"), *_LONG[5:])

    # Slow steps of 3 L/mol/s, which make a chain of 1.5, followed for 30 s.
    short = (
        low,
        quantity("3 L/mol/s"),
        quantity("3 L/mol/s"),
        *_LONG[2:4],
        _LONG[4],
        *_LONG[5:7],
        quantity("30 s"),
    )

    # No light at all, and a time that runs backwards.
    zero_light = (0 * low, *_LONG)
    backwards = (low, *_LONG[:7], -quantity("1 s"))

    # `gap` is how far the formula is from the raw chain, as a share of it.
    return (
        not chain_product.applies(*trapped)
        and chain_product.gap(*trapped) > exact("0.3")
        and not chain_product.applies(*short)
        and chain_product.gap(*short) > exact("0.1")
        and not chain_product.applies(*zero_light)
        and not chain_product.applies(*backwards)
    )


@theorem
def a_bond_energy_is_above_zero():
    """A bond that takes no energy to break, or gives out none, is refused as a bond."""
    bond = quantity("400 kJ/mol")
    return heat_of_a_step.applies(bond, 2 * bond, bond) and not any(
        heat_of_a_step.applies(bond, broken, formed)
        for broken, formed in ((0 * bond, bond), (bond, -bond))
    )
