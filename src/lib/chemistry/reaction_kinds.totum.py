"""Kinds of organic reactions, drawn with curly arrows, and what tells one road from another.

Atoms in carbon compounds change partners in a few ways: one group takes the place of another, two
leave and a double bond forms, or a double bond takes two in. Each way is a `mechanism` here, and
finds its own products. Two mechanisms can give the same molecules and still differ in which atom
went where, or in which hand comes out. That can be measured, with heavy atoms and with light that
molecules turn, and it decides between them.
"""

use("sources")

# Rate laws from the library, for how fast the turning of light fades.
_kinetics = use("kinetics")


def _substitution():
    """One group comes in from behind with its own pair, while another leaves with the old one."""
    coming, carbon, leaving = site(O, S, I, Br, charge=-1), site(C, joined=4), site(Cl, Br, I)
    return mechanism(
        (coming, carbon - leaving),
        arrow(coming, coming - carbon),
        arrow(carbon - leaving, leaving),
        flips=carbon,
    )


def _elimination():
    """A base takes a hydrogen next to the carbon that a group leaves, and a double bond forms."""
    base, hydrogen, near = site(O, charge=-1), site(H), site(C, joined=4)
    far, leaving = site(C, joined=4), site(Cl, Br, I)
    return mechanism(
        (base, hydrogen - near - far - leaving),
        arrow(base, base - hydrogen),
        arrow(hydrogen - near, near - far),
        arrow(far - leaving, leaving),
    )


def _capture():
    """A negative ion gives its pair to a positive carbon. It may come from either side."""
    coming, carbon = site(Cl, Br, I, charge=-1), site(C, charge=1)
    return mechanism((coming, carbon), arrow(coming, coming - carbon))


def _proton_to_carbon():
    """An acid gives its proton to one end of a double bond, and the other end turns positive."""
    group, hydrogen, taking, left = site(Cl, Br, I), site(H), site(C), site(C)
    return mechanism(
        (group - hydrogen, taking - double - left),
        arrow(taking - left, taking - hydrogen),
        arrow(group - hydrogen, group),
    )


def _onto_carbonyl():
    """The oxygen of O-H joins the carbon of C=O, whose other oxygen takes the hydrogen."""
    hydrogen, coming, carbon, oxygen = site(H), site(O, joined=2), site(C), site(O)
    return mechanism(
        (hydrogen - coming, carbon - double - oxygen),
        arrow(coming, coming - carbon),
        arrow(carbon - oxygen, oxygen - hydrogen),
        arrow(hydrogen - coming, coming),
    )


def _off_carbonyl():
    """The way back: a carbon with two O-R groups lets one go, with a hydrogen of the other."""
    hydrogen, staying, carbon, leaving = site(H), site(O), site(C, joined=4), site(O)
    return mechanism(
        hydrogen - staying - carbon - leaving,
        arrow(hydrogen - staying, staying - carbon),
        arrow(carbon - leaving, leaving - hydrogen),
    )


def _onto_alcohol():
    """The other road: the oxygen of an acid takes the carbon of an alcohol, and its O-H leaves."""
    hydrogen, coming, beside, oxygen = site(H), site(O), site(C), site(O)
    carbon, leaving = site(C, joined=4), site(O, joined=2)
    return mechanism(
        (hydrogen - coming - beside - double - oxygen, carbon - leaving),
        arrow(coming, coming - carbon),
        arrow(carbon - leaving, leaving - hydrogen),
        arrow(hydrogen - coming, coming),
    )


# Each mechanism, built once. Called on molecules, it gives every reaction
# that its arrows allow.
substitution, elimination = _substitution(), _elimination()
proton_to_carbon, capture = _proton_to_carbon(), _capture()
onto_carbonyl, off_carbonyl, onto_alcohol = _onto_carbonyl(), _off_carbonyl(), _onto_alcohol()

# Groups used below: methyl CH3, ethyl CH2-CH3, and the hydroxide ion OH-.
_methyl, _ethyl = C(H * 3), C(H * 2) - C(H * 3)
_hydroxide = ion(O(H, charge=-1))


def _sum(steps):
    """What several steps use up and what they make, with what is made and used again left out."""
    # Count what each step uses as minus, and what it makes as plus.
    net = {}
    for step in steps:
        for side, sign in ((step.reactants, -1), (step.products, 1)):
            for species, n in side.amounts.items():
                net[species] = net.get(species, 0) + sign * n

    # What is made and used again comes to zero, and is in neither side.
    return (
        {species: -n for species, n in net.items() if n < 0},
        {species: n for species, n in net.items() if n > 0},
    )


@law(
    always=(
        "What a step uses counts as minus and what it makes as plus, so what is made and used "
        "again cancels in the sum of any steps."
    ),
    source="OpenStax Chemistry 2e, §12.6, Reaction Mechanisms",
    source="OpenStax Chemistry 2e, §12.6, Reaction Mechanisms",
)
def steps_add_up(steps, whole):
    """The steps of a reaction add up to the whole, and what comes between them cancels."""
    return _sum(steps) == _sum([whole])


@theorem
def hydrogen_bromide_adds_to_ethylene_in_two_steps():
    """A positive ion forms and is used up again, so it is not in the sum.

    Without the second step the sum is another reaction.
    """
    # The proton goes to ethylene, then bromide meets the positive carbon.
    acid = molecule(H - Br)
    (first,) = proton_to_carbon(acid, ethylene)
    (second,) = capture(*first.products.amounts)

    # The whole reaction: HBr and ethylene make bromoethane.
    whole = reaction(acid + ethylene >> molecule(_methyl - C(H * 2) - Br))
    return steps_add_up([first, second], whole) and not steps_add_up([first], whole)


# Which hand comes out.

# A chain of six carbons, which with a methyl makes the eight of octane.
_HEXYL = C(H * 2) - C(H * 2) - C(H * 2) - C(H * 2) - C(H * 2) - C(H * 3)


def _octyl(halogen, turn):
    """2-iodooctane or its like, in one of its two hands."""
    # Carbon 2 holds four different groups, so it has two mirror-image hands.
    return molecule(C(H, _methyl, _HEXYL, halogen, turn=turn))


# The two hands of 2-iodooctane.
_right, _left = _octyl(I, clockwise), _octyl(I, anticlockwise)


def _hand_after(molecule_):
    """The hand that an iodide leaves behind when it takes the place of the old one."""
    (exchanged,) = substitution(ion(I, -1), molecule_)

    # The products are the new iodide and the iodide ion that left; keep the
    # one with no charge.
    return next(s for s in exchanged.products.amounts if s.charge == 0)


def _short(x):
    """A number rounded to 1e-20, which keeps the fractions of a long run short."""
    return exact(round(x * 10**20)) / 10**20


def _exchange_step_by_step(exchange, time):
    """Let iodide replace iodide in 400 steps, and count both hands after each.

    Where each molecule goes is read from the mechanism, and not assumed. Each step takes the share
    that reacts halfway through it. With 800 steps the answer moves by 0.005% at most.
    """
    # Which hand each hand turns into, as the mechanism says.
    hands = [_right, _left]
    becomes = [hands.index(_hand_after(hand)) for hand in hands]

    # The share of molecules that exchange in one of the 400 steps.
    share = (exchange * time).value / 400

    def after(start, flowing):
        """The amounts after one step from `start`, as `flowing` exchange."""
        result = list(start)
        for hand, amount_ in enumerate(flowing):
            result[hand] -= share * amount_
            result[becomes[hand]] += share * amount_
        return [_short(x) for x in result]

    # Start from one pure hand. Each step uses the amounts halfway through it.
    amounts = [exact(1), exact(0)]
    for _ in range(400):
        halfway = [(a + b) / 2 for a, b in zip(amounts, after(amounts, amounts), strict=True)]
        amounts = after(amounts, halfway)

    # The two hands turn light opposite ways, so what is left is their
    # difference.
    return amounts[0] - amounts[1]


def _not_over(exchange, time):
    """A rate above zero in 1/s, a time above zero in s, and at most 2 exchanges a molecule."""
    try:
        return (
            exchange > 0 * quantity("1 s^-1")
            and time > 0 * quantity("1 s")
            and exchange * time <= 2
        )
    except ChemError:  # a bare number, or the wrong unit
        return False


@reduction(
    of=_exchange_step_by_step,
    # Each case is a rate of exchange per molecule, and a time.
    tried=[
        (quantity("0.001 s^-1"), quantity("100 s")),
        (quantity("0.001 s^-1"), quantity("1000 s")),
        (quantity("0.02 s^-1"), quantity("100 s")),  # the edge of the range
    ],
    within=exact("0.0002"),
    when=_not_over,
)
def rotation_left(exchange, time):
    """How much of its turning of light a pure hand keeps, if each exchange flips the molecule.

    A flipped molecule cancels one that is not flipped, so two are lost for each exchange, and the
    turning fades twice as fast as atoms are exchanged.
    """
    # First order: what is left falls as exp(-2 * exchange * time).
    return _kinetics.left_first_order(1, 2 * exchange, time)


# How fast 2-iodooctane's turning of light faded, and how fast radioactive
# iodine went into it: rate constants for one iodide meeting one molecule.
_fading = measured("2.62(3)e-3 L/mol/s", "hughes-1935")
_exchanging = measured("1.36(11)e-3 L/mol/s", "hughes-1935")


@theorem
def each_iodide_that_comes_in_flips_the_hand():
    """Radioactive iodide took the place of iodide in 2-iodooctane, and its turning of light faded.

    If each exchange flips the hand, it fades twice as fast as atoms exchange. Measured: 1.93 times,
    and 1.5 to 2.6 within the bounds. If the iodide left first, the new one could come from either
    side, and both would be equally fast. That is ruled out. The exchange is the rougher number: its
    error of 8% is 24% at three times its size, so the ratio alone cannot tell 2 from 1.5. Both
    numbers come from a lecture page, and were not read in the paper of 1935.
    """
    # The mechanism flips the hand, and the fading is twice the exchange.
    return (
        _hand_after(_right) == _left
        and agrees(_fading, 2 * _exchanging, within=quantity("8e-4 L/mol/s"))
        and _fading > _exchanging
    )


@theorem
def after_two_exchanges_for_each_molecule_the_turning_is_nearly_gone():
    """2% of it is left. Beyond that the formula was not compared, and it is refused."""
    # 0.001 exchanges a second for 2000 s: two for each molecule, so exp(-4).
    rate = quantity("0.001 s^-1")
    left = rotation_left(rate, quantity("2000 s"))

    # 2100 s is past two exchanges, and a time below zero is no time at all.
    return (
        exact("0.018") < left < exact("0.019")
        and not rotation_left.applies(rate, quantity("2100 s"))
        and not rotation_left.applies(rate, quantity("-1 s"))
    )


# Which oxygen goes where.

# A benzene ring with one place free (phenyl), benzoic acid, and methanol and
# water whose oxygen is the heavy isotope, oxygen-18.
_PHENYL = ring(C - double - C(H) - C(H) - double - C(H) - C(H) - double - C(H))
benzoic_acid = molecule(_PHENYL - C(double - O) - O - H)
_heavy_methanol = molecule(_methyl - O(H, isotope=18))
_heavy_water = molecule(O(H * 2, isotope=18))


def by_way_of_four(acid, partner):
    """All that forms when O-H joins C=O and something leaves again, as reactions of both steps.

    In the flask, protons hop on and off by way of the acid and the solvent. Each step here is the
    sum of such hops.
    """
    # The partner's O-H joins the acid's C=O; then each way that what forms
    # can let an O-R group go.
    return [
        (joined, parted)
        for joined in onto_carbonyl(partner, acid)
        for between in joined.products.amounts
        for parted in off_carbonyl(between)
    ]


def _makes(steps, wanted):
    """Whether the last step of any of these roads makes `wanted`."""
    return any(wanted in step[-1].products.amounts for step in steps)


@theorem
def the_water_of_an_ester_comes_from_the_acid():
    """Methanol with heavy oxygen gives methyl benzoate with all of it, and water with none.

    Roberts and Urey measured it in 1938 (J. Am. Chem. Soc. 60, 2391). The result is taken from the
    lecture "Derivatives of carboxylic acids" (Newton, Chy 253); the paper itself was not opened.
    So the oxygen of methanol joins the acid. If the acid took the methyl group from methanol, the
    water would have the heavy oxygen.
    """
    # Methyl benzoate, with the heavy oxygen in it or without.
    heavy_ester = molecule(_PHENYL - C(double - O) - O(isotope=18) - _methyl)
    light_ester = molecule(_PHENYL - C(double - O) - O - _methyl)

    # The two roads: methanol's oxygen joins the acid, or the acid takes
    # methanol's carbon.
    joining = by_way_of_four(benzoic_acid, _heavy_methanol)
    (taking,) = onto_alcohol(benzoic_acid, _heavy_methanol)

    # The first gives what was measured, and the second does not.
    return (
        _makes(joining, heavy_ester)
        and _makes(joining, water)
        and not _makes(joining, light_ester)
        and not _makes(joining, _heavy_water)
        and taking.products == light_ester + _heavy_water
    )


@theorem
def heavy_water_labels_both_oxygens_of_an_acid():
    """Benzoic acid in heavy water takes up the heavy oxygen in both of its places.

    Roberts and Urey found that the acid exchanges both of its oxygens with the water (Nature 142,
    954, 1938; J. Am. Chem. Soc. 61, 2584, 1939); this was not read in the papers themselves. If
    water only took the place of O-H, the C=O oxygen would stay light. The mechanism gives both
    places. It does not say how much is in each, which a mass spectrometer cannot tell either.
    """
    steps = by_way_of_four(benzoic_acid, _heavy_water)

    # The heavy oxygen turns up in the O-H, and in the C=O.
    return _makes(steps, molecule(_PHENYL - C(double - O) - O(H, isotope=18))) and _makes(
        steps, molecule(_PHENYL - C(double - O(isotope=18)) - O - H)
    )


@theorem
def esters_form_and_fall_apart_by_the_same_road():
    """Each step has a way back, so the steps of making an ester, reversed, take it apart."""
    # The roads from benzoic acid and methanol that give off water.
    made = [
        pair for pair in by_way_of_four(benzoic_acid, methanol) if water in pair[1].products.amounts
    ]

    # The roads from the ester and water, which take it apart.
    ester = molecule(_PHENYL - C(double - O) - O - _methyl)
    back = by_way_of_four(ester, water)

    # Each road that makes the ester, run backwards and in reverse order, is
    # one of those.
    return all(
        any((second.reverse(), first.reverse()) == (joined, parted) for joined, parted in back)
        for first, second in made
    ) and bool(made)


# Which double bond forms.


def _drawn(molecule_):
    """Refuse anything but a molecule with its bonds drawn."""
    if getattr(molecule_, "graph", None) is None:
        raise ChemError(
            f"give a drawn molecule, such as molecule(C(H * 3) - Br), not {molecule_!r}"
        )


def carbons_around(alkene):
    """How many carbons are joined to the two of its double bond."""
    _drawn(alkene)
    graph = alkene.graph

    # Every double bond (bond order 2) between two carbons.
    doubles = [
        tuple(ends)
        for ends, pairs in graph.orders.items()
        if pairs == 2 and all(graph.atoms[i].element.symbol == "C" for i in ends)
    ]
    if len(doubles) != 1:
        raise ChemError(f"{alkene} must have one double bond between carbons, not {len(doubles)}")
    ((one, other),) = doubles

    # Each end of the double bond counts the other end, so take those two off.
    around = [*graph.neighbours[one], *graph.neighbours[other]]
    return sum(graph.atoms[i].element.symbol == "C" for i in around) - 2


def alkenes(bromide, base):
    """Each alkene that a base can make from a bromide, by taking one of its hydrogens."""
    # Of each elimination's products, keep the one with a double bond.
    found = []
    for way in elimination(base, bromide):
        for product in way.products.amounts:
            if product.graph is not None and 2 in product.graph.orders.values():
                found.append(product)
    return found


def _carbons_at(graph, i):
    """How many carbons the atom at `i` is joined to."""
    return sum(graph.atoms[j].element.symbol == "C" for j in graph.neighbours[i])


# Ethoxide, CH3-CH2-O-: the one small base in Brown's table.
_ethoxide = ion(O(_ethyl, charge=-1))


def _room_for_the_base(bromide, base, shares):
    """An open-chain bromide with one Br, no carbon joined to four others, and ethoxide."""
    for drawn in (bromide, base):
        _drawn(drawn)
    graph = bromide.graph
    symbols = [atom.element.symbol for atom in graph.atoms]

    # Only C, H, and one Br; single bonds; no ring; no carbon with four carbons
    # on it; and ethoxide as the base.
    return (
        set(symbols) <= {"C", "H", "Br"}
        and symbols.count("Br") == 1
        and set(graph.orders.values()) == {1}
        and len(graph.orders) < len(graph.atoms)  # a chain of n atoms has n - 1 bonds
        and all(_carbons_at(graph, i) < 4 for i, symbol in enumerate(symbols) if symbol == "C")
        and base == _ethoxide
    )


@law(
    when=_room_for_the_base,
    source="OpenStax Organic Chemistry, §11.7, Elimination Reactions: Zaitsev's Rule",
    source="OpenStax Organic Chemistry, §11.7, Elimination Reactions: Zaitsev's Rule",
)
def zaitsev(bromide, base, shares):
    """The alkene with the most carbons around its double bond forms the most.

    `shares` gives how much of each alkene was measured, by alkene; cis and trans are one alkene
    here, and their shares add. A tendency, as more carbons steady the double bond. The range is
    that of Brown's table: bromides of open chains with only single bonds, and ethoxide, the one
    small base in it. Other small bases may well do the same, and were not measured there. Left out
    are rings, where a hydrogen must be opposite the leaving group (menthyl chloride gives the
    other alkene), double bonds in the bromide, where one that is conjugated wins, and fluorides,
    which lean the other way. It fails where the base or the bromide is crowded: the base then
    takes a hydrogen that sticks out. It says which alkene wins, and not by how much.
    """
    possible = alkenes(bromide, base)

    # The shares must be measured, and only of alkenes that can form here.
    if not isinstance(shares, dict):
        raise ChemError("`shares` is a dictionary from each alkene to its measured share")
    if not shares or any(alkene not in possible for alkene in shares):
        raise ChemError("`shares` must name alkenes that this bromide gives by an elimination")
    if not all(isinstance(share, Quantity) and share.measured for share in shares.values()):
        raise ChemError("each share is a measurement, made with measured(value, source)")

    # The alkene measured most has no fewer carbons around its double bond than
    # any other that can form.
    most = max(shares, key=shares.get)
    return all(carbons_around(most) >= carbons_around(alkene) for alkene in possible)


# Brown, Moritani, Okamoto, J. Am. Chem. Soc. 78, 2193 (1956), table IV, as given by Master Organic
# Chemistry, "Comparison of olefin product distribution in elimination reactions". Per cent. The
# table gives no errors. A standard error of half a per cent is assumed here.
# Brown, Moritani, Okamoto 1956, table IV; the error is assumed

# Two crowded bases: tert-butoxide, and triethylmethoxide (three ethyls on the
# carbon). _END is the CH2 at the end of a double bond.
_tert_butoxide = ion(O(C(_methyl, _methyl, _methyl), charge=-1))
_triethyl = ion(O(C(_ethyl, _ethyl, _ethyl), charge=-1))
_END = C(H * 2)

# Each bromide of the table, with its two alkenes: first the one with the
# double bond at the end, then the one with more carbons around it.
_butyl = molecule(_methyl - C(H, Br) - _ethyl)
_butenes = (
    molecule(_END - double - C(H) - _ethyl),
    molecule(_methyl - C(H) - double - C(H) - _methyl),
)
_amyl = molecule(C(_methyl, _methyl, Br) - _ethyl)
_pentenes = (
    molecule(_END - double - C(_methyl) - _ethyl),
    molecule(C(_methyl, _methyl) - double - C(H) - _methyl),
)
_branched = molecule(C(_methyl, _methyl, Br) - C(H, _methyl) - _ethyl)
_hexenes = (
    molecule(_END - double - C(_methyl) - C(H, _methyl) - _ethyl),
    molecule(C(_methyl, _methyl) - double - C(_methyl) - _ethyl),
)
_crowded = molecule(C(_methyl, _methyl, Br) - C(H * 2) - C(_methyl, _methyl, _methyl))
_octenes = (
    molecule(_END - double - C(_methyl) - C(H * 2) - C(_methyl, _methyl, _methyl)),
    molecule(C(_methyl, _methyl) - double - C(H) - C(_methyl, _methyl, _methyl)),
)


def _found(alkenes_, first):
    """The shares of two alkenes, from that of the one with its double bond at the end."""
    # In per cent, with the assumed standard error of 0.5; the two add to 100.
    share = measured(f"{first}(5)", "brown-moritani-okamoto-1956")
    return dict(zip(alkenes_, (share, 100 - share), strict=True))


@theorem
def a_small_base_makes_the_alkene_with_more_carbons_around_it():
    """Ethoxide gives 69% and 77.5% of it, from two bromides. The other way round is false."""
    # Each number is the share of the alkene with its double bond at the end.
    return (
        zaitsev(_amyl, _ethoxide, _found(_pentenes, "31.0"))
        and zaitsev(_branched, _ethoxide, _found(_hexenes, "22.5"))
        and not zaitsev(_amyl, _ethoxide, _found(_pentenes, "69.0"))
    )


@theorem
def a_crowded_base_makes_the_other_one():
    """With tert-butoxide and larger bases the double bond at the end wins, by 53% to 97%.

    The law is refused there. It is refused, too, where the bromide itself is crowded.
    """
    # A bromide, a crowded base, and the measured share of the end alkene.
    cases = [
        (_butyl, _tert_butoxide, _found(_butenes, "53.0")),
        (_amyl, _tert_butoxide, _found(_pentenes, "72.5")),
        (_amyl, _triethyl, _found(_pentenes, "88.5")),
        (_branched, _tert_butoxide, _found(_hexenes, "73.0")),
        (_branched, _triethyl, _found(_hexenes, "92.0")),
        (_crowded, _tert_butoxide, _found(_octenes, "97.0")),
    ]

    # Out of range each time, and the alkene that won is the one with the
    # fewest carbons around its double bond.
    return all(
        not zaitsev.applies(*case)
        and carbons_around(max(case[2], key=case[2].get)) < 3
        and max(case[2], key=case[2].get) == min(case[2], key=carbons_around)
        for case in cases
    ) and not zaitsev.applies(_crowded, _ethoxide, {})  # no share was measured for this pair


@theorem
def zaitsev_is_refused_for_rings_double_bonds_chlorides_fluorides_and_other_bases():
    """Where the rule is known to fail or was not measured, the law does not speak.

    Brown's table has only open-chain bromides. Rings need a hydrogen opposite the leaving group,
    a conjugated alkene can win, and fluorides give the less crowded alkene. None is measured here.
    """
    # Bromocyclohexane, a bromide beside a benzene ring, and 2-chloro and
    # 2-fluorobutane.
    ring_bromide = molecule(ring(C(H * 2) - C(H * 2) - C(H * 2) - C(H * 2) - C(H * 2) - C(H, Br)))
    with_phenyl = molecule(_PHENYL - C(H, Br) - _methyl)
    chloride = molecule(_methyl - C(H, Cl) - _ethyl)
    fluoride = molecule(_methyl - C(H, F) - _ethyl)

    # None is in range with ethoxide, and hydroxide is not in range at all.
    return not any(
        zaitsev.applies(x, _ethoxide, {}) for x in (ring_bromide, with_phenyl, chloride, fluoride)
    ) and not zaitsev.applies(_butyl, _hydroxide, {})


@theorem
def the_base_can_take_the_place_of_the_bromine_instead():
    """Hydroxide and 2-bromobutane can give an alcohol or either of two alkenes.

    All three are possible on paper. Which wins depends on the base, the solvent, and how hot it is,
    and no law here says so.
    """
    # Everything that substitution makes from 2-bromobutane and hydroxide.
    alcohol = [s for way in substitution(_hydroxide, _butyl) for s in way.products.amounts]

    # Butan-2-ol is among it, and elimination gives two alkenes.
    return (
        molecule(_methyl - C(H, O - H) - _ethyl) in alcohol
        and len(alkenes(_butyl, _hydroxide)) == 2
    )
