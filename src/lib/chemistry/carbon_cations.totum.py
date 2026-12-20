"""Carbon with a positive charge: how steady it is, and what that decides.

A carbon that has lost its pair of electrons wants them back, and the more carbons sit around
it the less it wants them. That one fact picks the end of a double bond where H+ adds
(Markovnikov), sets the order of speeds of substitution through a cation, and moves a hydrogen
along a chain. The energy inputs are NIST radical thermochemistry and ionisation energies
and gas-phase cation enthalpies from Active Thermochemical Tables (ATcT).

Approximate, and only about order: gas-phase energies say which cation is steadier, not by how
much in a solvent. Every bound is three times the printed uncertainty. Ion energies follow
NIST's electron convention, which shifts all of them by about 6 kJ/mol alike, so differences
stand. A primary cation (n-propyl, isobutyl) is not a minimum: in computed rearrangements of
larger ions the closed primary shape is a transition state (Sandbeck and others, 2016). What
is listed for it is the energy at the ionisation threshold of the radical, which is at or above
the lowest ion that the radical can make, so its gap to the steadier cation is an upper bound
for that ion.
The radical route puts tert-butyl about 17 kJ/mol below where proton affinities and NIST's own
value for the ion put it, so the steps above it are 8 to 17 kJ/mol larger here than those from
the basicity of alkenes.
For ionic HBr addition to 1-butene, the bromide made from the lower-energy cation agrees with
the measured major product. The peroxide experiment reverses the preference and is outside the
law. The rule predicts product identity only. It gives no yield, product ratio or stereochemistry.

Styrene is outside the checked range. The open 2-phenylethyl cation has no local gas-phase
energy minimum (Kuck, Mass Spectrom. Rev. 9, 583-630 (1990), p. 606, ion 56).
[Read the review](https://noah.nrw/ubbihs/download/pdf/5105943#page=24).
2-Methyl-2-butene, methylenecyclohexane and 1-methylcyclohexene also lack a complete set of
sourced cation energies here. The 2-pentene hydrogen count ties, and neither cation has a
sourced energy here.

Olah and Hockswender (J. Org. Chem. 39, 3478-3481 (1974), Table I) measured the HBr addition
products by gas chromatography and NMR. The purified controls had no detectable anti-Markovnikov
product. With phosphorus tribromide, the reported Markovnikov to anti-Markovnikov shares were
80:20 for styrene, 60:40 for 2-methyl-2-butene and 82:18 for 1-methylcyclohexene.
The authors used the rule to label the orientations and attributed the anti-Markovnikov
component to radical addition. These runs are outside the ionic range.
[Read Table I](https://www.electronicsandbooks.com/edt/manual/Magazine/J/Journal%20of%20Organic%20Chemistry%20US/1974%20v.39/24%20%283463-3618%29/3478-3481.pdf#page=2).
"""

from totum.units import middle

use("sources")

# Avogadro's number, which turns an energy per ion in eV into one per mole.
_constants = use("constants")


# The hydrogen atom: 217.998(6) kJ/mol (CODATA, via NIST); electron affinity 0.754195(18) eV
# (Lykke and others 1991, via NIST).
_H_ATOM = measured("217.998(6) kJ/mol", "nist-webbook")
_H_AFFINITY = measured("0.754195(18) eV", "nist-webbook") * _constants.avogadro

# Heat of formation of the radical (Tsang 1996), its ionisation energy (photoelectron or
# photoionisation, as NIST lists it), and the heat of formation of the molecule with one more H.
# For tert-butyl NIST lists 6.70(3) eV (Houle and Beauchamp 1979, used here) and 6.58(1) eV (Dyke
# and others 1977), which would put the cation 12 kJ/mol lower still. Its other two are for a
# vertical ionisation (6.95) and by electron impact (6.93), and do not give the settled ion. NIST
# prints no uncertainty for methane and propene; 0.5 kJ/mol is the size it prints for propane. The
# values 147 to 70 kJ/mol are Tsang 1996; the ionisation energies are NIST's first listed
# photoelectron or photoionisation values, and each page was opened again to check them.
# Each row holds those three in that order:
# kJ/mol, eV, kJ/mol. None: no parent is used.
_RADICALS = {
    "methyl": ("147(1)", "9.84(1)", "-74.87(50)"),
    "ethyl": ("119(2)", "8.117(8)", "-84.0(4)"),
    "isopropyl": ("90(2)", "7.37(2)", "-104.7(5)"),
    "tert-butyl": ("48(3)", "6.70(3)", "-134.2(6)"),
    "allyl": ("171(3)", "8.13(2)", "20.4(5)"),
    "benzyl": ("207(4)", "7.242(6)", "50.1(11)"),
    "n-propyl": ("100(2)", "8.09(1)", None),
    "isobutyl": ("70(2)", "7.93(3)", None),
}

# How many carbons stand next to the charged one, and whether a double bond or ring is there too.
_CROWD = {
    "methyl": (0, False),
    "ethyl": (1, False),
    "isopropyl": (2, False),
    "tert-butyl": (3, False),
}

# Allyl and benzyl have one carbon beside the
# charge, and a double bond or a ring as well.
_CROWD |= {"allyl": (1, True), "benzyl": (1, True)}

# The ions that the mechanisms below take: H+, Br-, and OH-.
_PROTON, _BROMIDE, _HYDROXIDE = ion(H, 1), ion(Br, -1), ion(O(H, charge=-1))
_CH3 = C(H * 3)

# Cations drawn bond by bond, so that arrows can find
# them. The charge sits on the carbon that lost its pair.
_CATIONS = {
    "isopropyl": ion(_CH3 - C(H, charge=1) - _CH3),
    "n-propyl": ion(_CH3 - C(H * 2) - C(H * 2, charge=1)),
    "tert-butyl": ion(_CH3 - C(_CH3, _CH3, charge=1)),
    "isobutyl": ion(C(H * 2, charge=1) - C(H, _CH3, _CH3)),
    "n-butyl": read_smiles("[CH2+]CCC"),
    "sec-butyl": read_smiles("C[CH+]CC"),
}

# Gas-phase enthalpies of formation at 298.15 K, transcribed with the printed uncertainties.
# ATcT labels each entry by the corresponding drawn ion. Its thermochemical network combines
# experimental and calculated inputs. The n-butyl entry is used as tabulated, without claiming
# the open primary drawing is an independently observed minimum.
_CATION_ENTHALPIES = {
    # https://atct.anl.gov/Thermochemical%20Data/version%201.228/species/?species_number=1062
    "n-butyl": ("803.4(11) kJ/mol", "atct-1-228"),
    # https://atct.anl.gov/Thermochemical%20Data/version%201.228/species/?species_number=2060
    "sec-butyl": ("769.2(15) kJ/mol", "atct-1-228"),
}


def _pairs(items):
    """Each item with the next."""
    return [(items[i], items[i + 1]) for i in range(len(items) - 1)]


def _first(found):
    """The first thing that a reaction makes."""
    return next(iter(found.products.amounts))


def cation_energy(name):
    """The gas-phase heat of formation, tabulated or from the radical plus its ionisation."""
    if name in _CATION_ENTHALPIES:
        return measured(*_CATION_ENTHALPIES[name], temperature=quantity("298.15 K"))
    if name not in _RADICALS:
        raise ChemError(f"no radical is listed for {name}: choose from {sorted(_RADICALS)}")
    formation, ionisation, _ = _RADICALS[name]

    # An energy per ion, in eV, times Avogadro's number is one per mole.
    ionise = measured(ionisation + " eV", "nist-webbook") * _constants.avogadro
    return measured(formation + " kJ/mol", "nist-webbook") + ionise


def hydride_affinity(name):
    """The energy given off when the cation takes a hydride ion H-: the cation's own hunger."""
    parent = _RADICALS.get(name, (0, 0, None))[2]
    if parent is None:
        raise ChemError(f"{name} has no parent molecule listed, so no hydride affinity")

    # Cation + H- -> parent. H- is an H atom that gained an electron:
    # the atom's heat of formation less the electron affinity. What
    # the two start with, less the parent, is given off.
    return (
        cation_energy(name) + _H_ATOM - _H_AFFINITY - measured(parent + " kJ/mol", "nist-webbook")
    )


def _a_step_of_the_ladder(fewer, more):
    """Both are plain alkyl cations (no double bond beside the charge); `more` has more carbons."""
    return (
        fewer in _CROWD
        and more in _CROWD
        and not _CROWD[fewer][1]
        and not _CROWD[more][1]
        and _CROWD[more][0] > _CROWD[fewer][0]
    )


@law(
    when=_a_step_of_the_ladder,
    source="OpenStax Organic Chemistry, §7.9, Carbocation Structure and Stability",
    source="OpenStax Organic Chemistry, §7.9, Carbocation Structure and Stability",
)
def more_carbons_steady_the_cation(fewer, more):
    """Each carbon added beside the charge lowers the hydride affinity, so it steadies the cation.

    For methyl, ethyl, isopropyl and tert-butyl, in the gas.
    """
    return hydride_affinity(more) < hydride_affinity(fewer)


@theorem
def each_carbon_steadies_by_tens_of_kilojoules():
    """From methyl to tert-butyl each step takes off over 40 kJ/mol, and the first the most."""
    ladder = ["methyl", "ethyl", "isopropyl", "tert-butyl"]

    # How much each added carbon lowers the hydride affinity.
    steps = [hydride_affinity(a) - hydride_affinity(b) for a, b in _pairs(ladder)]
    return (
        all(more_carbons_steady_the_cation(a, b) for a, b in _pairs(ladder))
        and all(step > quantity("40 kJ/mol") for step in steps)
        and steps[0] > steps[1]
    )


# Keeffe and More O'Ferrall, ARKIVOC 2008 (x) 183, Table 3 (opened): gas-phase hydride affinities
# as kcal/mol above tert-butyl, from the gas basicities of the alkenes (Hunter and Lias 1998),
# corrected for the free energies of formation of alkene and alkane. The printed digits are the
# uncertainty; their own G3 calculation gives 14.7, 33.8 and 5.0 for the same three. Their
# tert-butyl value, 235 kcal/mol (note d of the table), is calculated and has no bound printed.
# Keeffe and More O'Ferrall, ARKIVOC 2008 (x) 183-204, Table 3, arkat-usa.org/get-file/25357
_ABOVE_TERT_BUTYL = {"isopropyl": "14.5(1)", "ethyl": "34.8(1)", "benzyl": "4.5(1)"}


@theorem
def hydride_affinities_follow_those_from_the_basicity_of_alkenes_but_sit_above_them():
    """Above tert-butyl, isopropyl, ethyl and benzyl lie 14.5, 34.8 and 4.5 kcal/mol; here more.

    Another route, from gas basicities and not from radicals. The order is the same, and every
    step here is larger than theirs, by 17, 12 and 8 kJ/mol (isopropyl, ethyl, benzyl). The
    bounds here (three times the printed uncertainty, 30 to 40 kJ/mol wide) are wider than
    that, so by the bounds alone the two routes cannot be told apart, and this theorem compares
    the middles of the bounds. All three differences are one way, which points to their shared
    base, tert-butyl:
    `tert_butyl_is_lower_by_the_radical_route_than_by_proton_affinities`.

    The gaps are held between 5 and 20 kJ/mol. These limits were set around the gaps found, to
    notice a change, and test nothing about nature. They were 10 and 25 while tert-butyl had an
    ionisation energy of 6.64 eV, which nobody published. With NIST's 6.70 each gap is 5.8 smaller.
    """
    # A kilocalorie is 4.184 kJ, by definition.
    kcal = quantity("4.184 kJ/mol")
    base = hydride_affinity("tert-butyl")

    # The middles of the bounds are compared, as the bounds themselves overlap: this states the
    # size of a one-way difference, which they cannot exclude, and does not prove it.
    gaps = {
        name: middle(hydride_affinity(name) - base)
        - middle(measured(above, "keeffe-more-oferrall-2008") * kcal)
        for name, above in _ABOVE_TERT_BUTYL.items()
    }

    # The steps above tert-butyl here, which
    # must come in the same order as theirs.
    steps = [middle(hydride_affinity(n) - base) for n in ("benzyl", "isopropyl", "ethyl")]
    return (
        steps[0] < steps[1] < steps[2]
        and all(gap > quantity("5 kJ/mol") for gap in gaps.values())
        and all(gap < quantity("20 kJ/mol") for gap in gaps.values())
    )


# Proton affinities and heats of formation of alkenes, NIST WebBook (opened): PA from Hunter and
# Lias 1998; for isobutene 802.3(48) kJ/mol is Bouchoux and Salpin 1999, and NIST prints no
# uncertainty for the other two, so the same 4.8 is used.
# Keyed by the cation the proton makes: ethylene gives ethyl,
# propene isopropyl, and isobutene tert-butyl. Each row is the
# alkene's heat of formation, then its proton affinity, in kJ/mol.
_PROTON_ROUTE = {
    "ethyl": ("52.4(5)", "680.5(48)"),
    "isopropyl": ("20.4(5)", "751.6(48)"),
    "tert-butyl": ("-17.9(11)", "802.3(48)"),
}


def _cation_by_proton_affinity(name):
    """The heat of formation of the cation, less that of the proton: alkene's, minus its PA."""
    formation, affinity = _PROTON_ROUTE[name]
    return measured(formation + " kJ/mol", "nist-webbook") - measured(
        affinity + " kJ/mol", "nist-webbook"
    )


# NIST WebBook, tert-butyl radical, heat of formation of the positive ion: 711 +- 4 kJ/mol, with no
# method or reference named there.
_ION = middle(measured("711(4) kJ/mol", "nist-webbook"))


@theorem
def tert_butyl_is_lower_by_the_radical_route_than_by_proton_affinities():
    """Ethyl above isopropyl agrees by two routes; tert-butyl is 18 kJ/mol lower by radicals.

    The cation's energy is made two ways: radical plus ionisation energy, and alkene minus proton
    affinity (the proton's own energy cancels in a difference). For ethyl to isopropyl they
    give 101 and 103 kJ/mol. For isopropyl to tert-butyl they give -107 and -89: the radical
    route puts tert-butyl 18 kJ/mol lower, which is the size of the excess in the hydride
    affinities above. The inputs cannot say which of the radical's heat of formation (48(3)) and
    its ionisation energy (6.70(3) eV) is off. NIST prints 711(4) kJ/mol for the ion itself, without
    saying how it was found. That is 17 above the 694 here, and so on the side of the proton route.

    The limits on both gaps, 10 to 25 kJ/mol, were set around what was found, to notice a change.
    The first was 15 to 35 while 6.64 eV, a value that nobody published, stood in for 6.70.
    """
    radical = {n: middle(cation_energy(n)) for n in _PROTON_ROUTE}
    proton = {n: middle(_cation_by_proton_affinity(n)) for n in _PROTON_ROUTE}

    # Middles again: the bounds of the two routes (about 60 kJ/mol together) hide a gap of 18.
    ethyl = (radical["ethyl"] - radical["isopropyl"]) - (proton["ethyl"] - proton["isopropyl"])
    butyl = (radical["tert-butyl"] - radical["isopropyl"]) - (
        proton["tert-butyl"] - proton["isopropyl"]
    )

    # Ethyl agrees within 5 kJ/mol; tert-butyl lies 10 to 25 lower by
    # radicals, and NIST's own ion lies 10 to 25 above the radical route.
    return (
        ethyl < quantity("5 kJ/mol")
        and ethyl > quantity("-5 kJ/mol")
        and butyl < quantity("-10 kJ/mol")
        and butyl > quantity("-25 kJ/mol")
        and quantity("10 kJ/mol") < _ION - radical["tert-butyl"] < quantity("25 kJ/mol")
    )


@theorem
def a_double_bond_beside_the_charge_breaks_the_count():
    """Benzyl has one carbon beside the charge, isopropyl two, yet benzyl is steadier by about 50.

    The gap is 50 kJ/mol with a bound of 30, and the test asks only for over 10.
    """
    gain = hydride_affinity("isopropyl") - hydride_affinity("benzyl")

    # Allyl beside ethyl, and methyl beside itself, are outside the ladder.
    return (
        not more_carbons_steady_the_cation.applies("ethyl", "allyl")
        and not more_carbons_steady_the_cation.applies("methyl", "methyl")
        and gain > quantity("10 kJ/mol")
    )


# Hydrogen halide adds to a double bond in two steps: a proton, then the halide.
_proton, _near, _far = site(H, charge=1), site(C), site(C)

# The second pair of the double bond goes to the proton, which joins the
# near carbon. The far carbon is left without that pair: it is the cation.
_add_proton = mechanism((_proton, _near - double - _far), arrow(_near - _far, _near - _proton))

# Then the halide gives one of its pairs to the cation.
_halide, _cation = site(Cl, Br, I, charge=-1), site(C, charge=1)
_add_halide = mechanism((_halide, _cation), arrow(_halide, _halide - _cation))


def cations(alkene):
    """Distinct formal protonation products of the drawn C=C bonds, including ring drawings."""
    return list(dict.fromkeys(_first(found) for found in _add_proton(_PROTON, alkene)))


def energy_of(cation):
    """The sourced gas-phase heat of formation of a drawn cation, or None if unavailable."""
    for name, drawn in _CATIONS.items():
        if drawn == cation:
            return cation_energy(name)
    return None


def _ionic_with_sourced_energies(alkene, cation, conditions="ionic"):
    """The case is ionic HX addition without peroxides or other radical initiation, to a drawn
    hydrocarbon alkene with a sourced gas-phase energy for every candidate cation.
    """
    if conditions != "ionic":
        return False
    try:
        candidates = cations(alkene)
    except ChemError:
        return False
    # Require a hydrocarbon to keep strongly withdrawing groups such as CF3 out of this model.
    return (
        bool(candidates)
        and all(element.number in (1, 6) for element in candidates[0].atoms)
        and all(energy_of(candidate) is not None for candidate in candidates)
    )


@law(
    when=_ionic_with_sourced_energies,
    source=(
        "OpenStax Organic Chemistry, §7.8, Orientation of Electrophilic Additions: "
        "Markovnikov's Rule"
    ),
    source=(
        "OpenStax Organic Chemistry, §7.8, Orientation of Electrophilic Additions: "
        "Markovnikov's Rule"
    ),
)
def markovnikov(alkene, cation, conditions="ionic"):
    """H+ goes to the end of the double bond that leaves the lower-energy cation.

    Use a drawn hydrocarbon alkene with a sourced gas-phase energy for every candidate.
    The third argument describes the reaction conditions. The default "ionic" assumes HX
    addition without peroxides or other radical initiation. A peroxide case is outside the
    range. The hydrocarbon restriction also excludes strongly withdrawing groups such as CF3.
    Some primary cation entries are radical ionisation thresholds. Equivalent ends give one
    candidate, so there is no regioselectivity to rank.
    """
    candidates = cations(alkene)
    return cation in candidates and all(
        energy_of(cation) < energy_of(other) for other in candidates if other != cation
    )


def end_with_more_hydrogens(here, there):
    """The shortcut: 0 if the proton goes to the first end, 1 to the second, None if a tie."""
    for count in (here, there):
        if not isinstance(count, int) or isinstance(count, bool) or count < 0:
            raise ChemError(f"count hydrogens as whole numbers from 0 up, not {count!r}")
    return None if here == there else (0 if here > there else 1)


# Propene, isobutene, 2-pentene, and 3,3,3-trifluoropropene, drawn bond by bond.
_PROPENE = molecule(C(H * 2) - double - C(H) - _CH3)
_ISOBUTENE = molecule(C(H * 2) - double - C(_CH3, _CH3))
_PENTENE = molecule(_CH3 - C(H) - double - C(H) - C(H * 2) - _CH3)
_TRIFLUOROPROPENE = molecule(C(F * 3) - C(H) - double - C(H * 2))


@theorem
def a_proton_adds_to_make_the_steadier_cation_in_propene_and_isobutene():
    """Propene gives isopropyl, 80 kJ/mol below the n-propyl ion; isobutene tert-butyl, 140 below.

    The primary energies are those at the ionisation thresholds of the radicals, not of minima.
    """
    # How far the cation the law refuses lies
    # above the one it picks, in each alkene.
    gaps = [
        energy_of(_CATIONS[wrong]) - energy_of(_CATIONS[right])
        for right, wrong in (("isopropyl", "n-propyl"), ("tert-butyl", "isobutyl"))
    ]

    # The last line is the counting rule: the CH2
    # end of propene, with two H, takes the proton.
    return (
        len(cations(_PROPENE)) == len(cations(_ISOBUTENE)) == 2
        and markovnikov(_PROPENE, _CATIONS["isopropyl"])
        and not markovnikov(_PROPENE, _CATIONS["n-propyl"])
        and markovnikov(_ISOBUTENE, _CATIONS["tert-butyl"])
        and gaps[0] > quantity("50 kJ/mol")
        and gaps[1] > quantity("100 kJ/mol")
        and end_with_more_hydrogens(2, 1) == 0
    )


@theorem
def ionic_hbr_addition_to_one_butene_gives_the_observed_major_bromide():
    """1-Butene gives 2-bromobutane as the major product under ionic conditions.

    Lucas, Dillon and Young, JACS 52, 1949-1953 (1930), p. 1952, found at most 3% 1-bromobutane
    in the bromide product, using refractive index and density against reference samples.
    The product assignment is independent of the rule.
    [Read the paper](https://electronicsandbooks.com/edt/manual/Magazine/J/Journal%20of%20the%20American%20Chemical%20Society%20US/1930%20%20%28vol%20052%29/05%20%20%281733-2158%29/1949-1953.pdf#page=4).
    Kharasch and Hinckley, JACS 56, 1212-1214 (1934), Table I, runs 3 and 7, report a
    2-bromobutane to 1-bromobutane split of 100:0 with antioxidant and 0:100 with peroxide.
    These are reported product shares. The authors interpreted the change of orientation
    as a peroxide effect and identified the products by physical properties and derivatives.
    [Read Table I](https://electronicsandbooks.com/edt/manual/Magazine/J/Journal%20of%20the%20American%20Chemical%20Society%20US/1934%20%20%28vol%20056%29/05%20%20%281005-1256%29/1212-1214.pdf#page=2).
    """
    alkene = read_smiles("C=CCC")
    observed_major = read_smiles("CC(Br)CC")
    (chosen,) = [candidate for candidate in cations(alkene) if markovnikov(alkene, candidate)]
    products = [_first(found) for found in _add_halide(_BROMIDE, chosen)]
    return products == [observed_major] and not markovnikov.applies(alkene, chosen, "peroxide")


@theorem
def both_ends_of_two_butene_give_the_same_cation():
    """Both cis- and trans-2-butene lead to the same sec-butyl cation and 2-bromobutane.

    Lucas, Dillon and Young (1930), p. 1952, report the same bromide from 1- and 2-butene.
    Their paper gives a numerical product limit for 1-butene only.
    """
    secondary = _CATIONS["sec-butyl"]
    return all(
        cations(alkene) == [secondary] and markovnikov(alkene, secondary)
        for alkene in (read_smiles("C/C=C/C"), read_smiles("C/C=C\\C"))
    ) and [_first(found) for found in _add_halide(_BROMIDE, secondary)] == [read_smiles("CC(Br)CC")]


@theorem
def two_cations_of_the_same_kind_leave_pentene_without_a_choice():
    """2-pentene gives 2-pentyl and 3-pentyl, both secondary: counting hydrogens (1 and 1) ties.

    This program has no energy for either cation, so the law keeps out of it. No measured split
    of 2- and 3-bromopentane is claimed: the figures that were once quoted here could not be
    opened at a source, and were removed.
    """
    # Each end of the double bond of 2-pentene has one hydrogen.
    both = cations(_PENTENE)
    return (
        len(both) == 2
        and end_with_more_hydrogens(1, 1) is None
        and not markovnikov.applies(_PENTENE, both[0])
    )


@theorem
def trifluoropropene_adds_bromide_against_the_hydrogen_rule():
    """The rule puts H+ on the end with more hydrogens; CF3CH=CH2 gives CF3CH2CH2Br instead.

    The CF3 group pulls electrons from the carbon next to it, so the cation there is the worse one.
    Reported: HBr with 3,3,3-trifluoropropene and AlBr3 at 100 C gave CF3CH2CH2Br in 35 percent
    yield (Henne and Kaye 1950; known to this program only from a patent that describes it, since
    the paper itself was not opened). [Read the patent](https://patents.justia.com/patent/5962754).
    Ultraviolet light also gives it, but that is a radical
    road. The claim is one product against the rule, not that the cation is the cause. No energy
    of either cation is listed here, so only the outcome is held against the rule, and the law
    keeps out of it.
    """
    # The cation that the counting rule leads to,
    # the one at the far end, and the product seen.
    next_to_cf3 = ion(C(F * 3) - C(H, charge=1) - _CH3)
    away = ion(C(F * 3) - C(H * 2) - C(H * 2, charge=1))
    seen = molecule(C(F * 3) - C(H * 2) - C(H * 2) - Br)

    # Bromide on the rule's cation gives CF3CHBrCH3;
    # on the other, the CF3CH2CH2Br that was seen.
    rule_makes = [_first(f) for f in _add_halide(_BROMIDE, next_to_cf3)]
    both = cations(_TRIFLUOROPROPENE)
    made = [_first(f) for f in _add_halide(_BROMIDE, away)]
    return (both == [next_to_cf3, away] or both == [away, next_to_cf3]) and (
        end_with_more_hydrogens(1, 2) == 1
        and rule_makes != made
        and made == [seen]
        and not markovnikov.applies(_TRIFLUOROPROPENE, away)
    )


# Substitution: one step, or through a cation.
# One step: O- gives a pair to the carbon from behind
# while the halide leaves with its own, so the carbon's
# other three groups turn inside out, and its hand flips.
_coming, _carbon, _leaving = site(O, charge=-1), site(C, joined=4), site(Cl, Br, I)
one_step = mechanism(
    (_coming, _carbon - _leaving),
    arrow(_coming, _coming - _carbon),
    arrow(_carbon - _leaving, _leaving),
    flips=_carbon,
)

# Through a cation, first: the halide leaves alone, taking the pair of its bond.
_split_carbon, _split_leaving = site(C, joined=4), site(Cl, Br, I)
_ionise = mechanism(
    (_split_carbon - _split_leaving,), arrow(_split_carbon - _split_leaving, _split_leaving)
)


def _joined(nucleophile, cation):
    """The nucleophile gives a pair to the cation."""
    giver, taker = site(O, charge=-1), site(C, charge=1)
    return mechanism((giver, taker), arrow(giver, giver - taker))(nucleophile, cation)


def through_a_cation(halide):
    """The other road: the halide leaves with its pair, then hydroxide joins the cation."""
    (split,) = _ionise(halide)

    # The piece with a charge of +1 is the cation;
    # the flat cation can be joined from either face.
    cation = next(s for s in split.products.amounts if charge(s) == 1)
    return [_first(found) for found in _joined(_HYDROXIDE, cation)]


# The one-step road has to meet both molecules, so its rate should double with either. No theorem
# here says so: the only table of rates that could be opened is a teaching one, whose four rates
# are exactly 1 : 2 : 2 : 4, and fitting that proves nothing. The papers with measured rates could
# not be opened (one is Moelwyn-Hughes, Proc. R. Soc. A 196, 540, 1949, on methyl halides).


def _butanol(turn):
    """2-butanol with its hand, if any."""
    return molecule(C(H, _CH3, C(H * 2) - _CH3, O - H, turn=turn))


@theorem
def the_two_roads_treat_a_hand_differently():
    """One step flips the hand on the carbon; through a cation it is lost."""
    # 2-bromobutane, with its hand.
    start = molecule(C(H, _CH3, C(H * 2) - _CH3, Br, turn=clockwise))
    (flipped,) = one_step(_HYDROXIDE, start)
    (lost,) = through_a_cation(start)

    # The one step gives the other hand of 2-butanol;
    # the cation, 2-butanol with no hand given.
    return _first(flipped) == _butanol(anticlockwise) and lost == _butanol(None)


# Relative rates, ethyl bromide = 1. March, Advanced Organic Chemistry, 7th ed., section 10.G.i:
# one step, "methyl halide reacts 30 times faster than ethyl, whereas isopropyl halides react
# 40 times slower"; through a cation, "isopropyl bromide reacts 11.6 times faster than
# bromoethane in water at 50 degrees Celsius, and tert-butyl bromide 1.2e6 times faster". The
# one-step numbers name no solvent and no halide there, and the others are for bromides in water
# at 50 C, so the two columns are not from one solvent and are compared only in direction.
# The source gives no uncertainty: each number is given one unit in its last digit (for "30
# times" and "40 times slower", that is 30(1) and 1/40 = 0.025(1)). Ethyl is the reference, so it
# is exactly 1. March also says that primary substrates, ethyl bromide in water among them, go
# by the one-step road, so the second column is the rate of solvolysis relative to ethyl, and
# the isopropyl figure may include some one-step reaction (in 60 percent ethanol, March gives
# a ratio under 2 for isopropyl against ethyl).

# None marks ethyl, the reference, which is exactly 1.
_ONE_STEP = {"methyl": "30(1)", "ethyl": None, "isopropyl": "0.025(1)"}
_THROUGH_CATION = {"ethyl": None, "isopropyl": "11.6(1)", "tert-butyl": "1.2(1)e6"}


def relative_rate(road, name):
    """The speed of a halide of this alkyl group, ethyl being exactly 1.

    One step: March names no halide or solvent. Cation: bromides in water at 50 degrees Celsius.
    """
    table = {"one step": _ONE_STEP, "cation": _THROUGH_CATION}.get(road)
    if table is None or name not in table:
        listed = f"one step: {sorted(_ONE_STEP)}, cation: {sorted(_THROUGH_CATION)}"
        raise ChemError(f"no rate for {name} by '{road}' ({listed})")
    return exact(1) if table[name] is None else measured(table[name], "march-7e")


def _measured_on_both_roads(fewer, more):
    """Both alkyl groups have a rate on both roads, and `more` has more carbons by the carbon."""
    return (
        fewer in _ONE_STEP
        and more in _ONE_STEP
        and fewer in _THROUGH_CATION
        and more in _THROUGH_CATION
        and _a_step_of_the_ladder(fewer, more)
    )


@law(
    when=_measured_on_both_roads,
    source=(
        "OpenStax Organic Chemistry, §11.3, Characteristics of the SN2 Reaction; OpenStax "
        "Organic Chemistry, §11.5, Characteristics of the SN1 Reaction"
    ),
    source=(
        "OpenStax Organic Chemistry, §11.3, Characteristics of the SN2 Reaction; OpenStax "
        "Organic Chemistry, §11.5, Characteristics of the SN1 Reaction"
    ),
)
def the_roads_run_in_opposite_orders(fewer, more):
    """More carbons beside the carbon slow the one-step road and speed the road through a cation.

    Direction only: the two columns come from different solvents (one-step, none named; cation,
    bromides in water at 50 degrees Celsius), so their sizes are not compared.
    """
    return relative_rate("one step", more) < relative_rate("one step", fewer) and relative_rate(
        "cation", more
    ) > relative_rate("cation", fewer)


@theorem
def ethyl_and_isopropyl_run_opposite_and_the_cation_road_follows_the_cation():
    """Ethyl to isopropyl: 40 times slower in one step, 11 times faster by a cation.

    The rate through a cation rises in the order of the cations' steadiness (ethyl, isopropyl,
    tert-butyl), while the one-step rate falls from methyl to isopropyl. The two columns come from
    different solvents (the one-step has none named; the cation road is in water at 50 degrees
    Celsius), so only their directions are set side by side, not their sizes. Tert-butyl has no
    one-step rate: it does not go that way.
    """
    # A lower hydride affinity is a steadier cation;
    # set beside the rates by the cation road.
    steadier = [hydride_affinity(n) for n in ("ethyl", "isopropyl", "tert-butyl")]
    faster = [relative_rate("cation", n) for n in ("ethyl", "isopropyl", "tert-butyl")]

    # The law holds for ethyl and isopropyl;
    # tert-butyl and methyl each lack a road's rate.
    return (
        the_roads_run_in_opposite_orders("ethyl", "isopropyl")
        and not the_roads_run_in_opposite_orders.applies("isopropyl", "tert-butyl")
        and not the_roads_run_in_opposite_orders.applies("methyl", "ethyl")
        and steadier[0] > steadier[1] > steadier[2]
        and faster[0] < faster[1] < faster[2]
        and relative_rate("one step", "methyl") > relative_rate("one step", "ethyl")
    )


def _refused(call, *words):
    """Whether the call raises a ChemError that says all of the words."""
    try:
        call()
    except ChemError as error:
        return all(word in str(error) for word in words)
    return False


@theorem
def things_that_make_no_sense_are_refused():
    """tert-butyl has no one-step rate, an unlisted radical has no energy, and counts are whole."""
    return (
        _refused(lambda: relative_rate("one step", "tert-butyl"), "no rate for tert-butyl")
        and _refused(lambda: cation_energy("phenyl"), "no radical is listed for phenyl")
        and _refused(lambda: hydride_affinity("n-propyl"), "no parent molecule")
        and _refused(lambda: end_with_more_hydrogens(-1, 2), "whole numbers from 0 up")
        and _refused(lambda: end_with_more_hydrogens("two", 1), "whole numbers from 0 up")
    )


def _land_on_a_face(reach):
    """Count the expected face reached by a random walk, to a bounded remainder.

    The carbon sits at the middle of a cubic lattice, with its groups on the four sites beside it
    in the plane. Each of six steps has probability 1/6; a step into the carbon, a group, or out of
    a box `reach` sites each way leaves the nucleophile where it is. The finite distribution is
    propagated exactly until the unabsorbed share is below 1e-8. That remainder bounds the answer:
    it could all end on either face. Unlike the former 5000-walker sample, this computes the
    expectation of the walk from its transition rule, without using the half-share formula. Four
    groups stand for three, so this says how access works, not how a real cation is built.
    """
    if not isinstance(reach, int) or isinstance(reach, bool) or reach < 1:
        raise ChemError("the box reach must be a whole number from 1 up")

    # The carbon and its four groups, in the plane
    # z = 0; and the six steps to a neighbour.
    blocked = {(0, 0, 0), (1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0)}
    moves = ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1))
    starts = [
        (x, y, z)
        for x in range(-reach, reach + 1)
        for y in range(-reach, reach + 1)
        for z in range(-reach, reach + 1)
        if max(abs(x), abs(y), abs(z)) == reach
    ]
    # Store counts with one common denominator, so exact propagation does not
    # repeatedly reduce thousands of large fractions.
    top, bottom = (0, 0, 1), (0, 0, -1)
    live = {start: 1 for start in starts if start not in (top, bottom)}
    below, denominator = sum(start == bottom for start in starts), len(starts)
    remaining = sum(live.values())

    while remaining * 10**8 >= denominator:
        next_live = {}
        next_below = below * 6
        for (x, y, z), count in live.items():
            for dx, dy, dz in moves:
                now = (x + dx, y + dy, z + dz)
                if max(abs(now[0]), abs(now[1]), abs(now[2])) > reach or now in blocked:
                    now = (x, y, z)
                if now == bottom:
                    next_below += count
                elif now != top:
                    next_live[now] = next_live.get(now, 0) + count
        live = next_live
        below, remaining = next_below, sum(live.values())
        denominator *= 6

    # Until the remaining walks finish, their whole share may land on either face.
    unresolved = exact(remaining) / denominator
    return Quantity.bounded(exact(below) / denominator + unresolved / 2, (0,) * 7, unresolved / 2)


def _open_on_both_faces(reach):
    """The box is two or three sites each way, the sizes that were run."""
    return isinstance(reach, int) and not isinstance(reach, bool) and 2 <= reach <= 3


# The unresolved mass is below 1e-8. Its half-width relative to a share near 1/2 is below
# 1.00000002e-8, so 1.1e-8 leaves a 10% margin for the relative comparison in `Reduction.gap`.
@reduction(of=_land_on_a_face, tried=[2, 3], within=exact("1.1e-8"), when=_open_on_both_faces)
def inverted_share(reach):
    """A flat cation open on both faces is taken from each side as often: the share is a half.

    The exact finite-state walk is followed until less than 1e-8 of its paths remain. The result
    carries that whole unresolved share as an error bound. Comparing the two checks the program and
    not nature. What nature does is in the next theorem, and it is not quite a half.
    """
    return exact(1) / 2


# Mauger, M.Phil. thesis, Bedford College, London, 1967 (opened; an OCR text): (-)-1-phenylethyl
# chloride in aqueous dioxan gave 1-phenylethanol with this much net inversion. For 70 and 60
# percent dioxan the results table gives 6.0 and 6.5 (the summary text 6.59 for the second). For
# 50 percent the results table and the summary text give 10.5, and the table of polarimetric rates
# gives 10.3. Recomputing from its rotations (+1.95 degrees for the alcohol, -55.14 for the
# chloride, 154 for the chloride's own, so 5.45 degrees at its purity; the other two rows give
# a rotation of about 52.6 for the pure alcohol) makes 10.4, between the two. So 10.4 is used, with
# a bound that holds both printed values, and the three are one unit in the last digit or more.

# Net inversion as a share, by percent of dioxan.
_NET_INVERSION = {70: "0.060(5)", 60: "0.065(5)", 50: "0.104(2)"}


def inverted_share_seen(dioxan_percent):
    """The share of 1-phenylethanol made with inverted hands: (1 + net inversion) / 2."""
    if dioxan_percent not in _NET_INVERSION:
        raise ChemError(
            f"measured at {sorted(_NET_INVERSION)} percent dioxan, not {dioxan_percent}"
        )

    # Net inversion is the inverted share less
    # the kept one, and the two add up to 1.
    return (1 + measured(_NET_INVERSION[dioxan_percent], "mauger-1967")) / 2


@theorem
def a_cation_that_waits_in_a_pair_gives_a_little_more_inversion_than_half():
    """1-phenylethyl chloride gives 53 to 55 percent inverted, not 50.

    Measured in 70, 60 and 50 percent aqueous dioxan: 6.0, 6.5 and 10.4 percent net inversion
    (Mauger 1967, M.Phil. thesis; it prints 10.5 in its results table and 10.3 in its table of
    rates for the last, and 10.4 is what the rotations give). A free cation would give 50. The
    usual reading is an ion pair that still shields one face (Winstein); this does not test it.
    """
    shares = [inverted_share_seen(p) for p in (70, 60, 50)]

    # All over a half and under 0.56. The walk's half misses the first
    # by over 0.01, and the walk is in range only for a box of 2 or 3.
    return (
        all(share > exact("1/2") for share in shares)
        and all(share < exact("0.56") for share in shares)
        and not agrees(shares[0], inverted_share(2), within=exact("0.01"))
        and inverted_share.applies(2)
        and not any(inverted_share.applies(r) for r in (0, 1, -2, 4, exact("5/2")))
    )


# A hydride shifts to the next carbon when the cation there is steadier.
# The pair of the H-C bond carries the H over to the charged carbon. The
# carbon it came from is left without that pair, and takes the charge.
_hydrogen, _beside, _charged = site(H), site(C), site(C, charge=1)
_shift = mechanism(
    (_hydrogen - _beside - _charged,), arrow(_hydrogen - _beside, _hydrogen - _charged)
)


def shifted(cation):
    """Every cation that one hydride shift can make from this one."""
    return [_first(found) for found in _shift(cation)]


def _both_energies_known(before, after):
    """A measured energy is listed for both cations."""
    return energy_of(before) is not None and energy_of(after) is not None


@law(
    when=_both_energies_known,
    source=(
        "OpenStax Organic Chemistry, §7.11, Evidence for the Mechanism of Electrophilic "
        "Additions: Carbocation Rearrangements"
    ),
    source=(
        "OpenStax Organic Chemistry, §7.11, Evidence for the Mechanism of Electrophilic "
        "Additions: Carbocation Rearrangements"
    ),
)
def a_hydride_shift_goes_to_the_steadier_cation(before, after):
    """A hydrogen moves to the cation next to it if that leaves a cation of lower energy.

    The shift is possible if the arrows allow it; the law says which of two possible shifts goes.
    It says the direction of the drop, not that the first cation lives long enough to shift: a
    primary cation is not a minimum, and may reach the steadier one with no barrier at all.
    """
    return after in shifted(before) and energy_of(after) < energy_of(before)


@theorem
def the_primary_ion_of_the_threshold_drops_to_secondary_or_tertiary_and_not_back():
    """A hydride shift from the threshold primary ions drops 80 and 141 kJ/mol, not back.

    n-propyl to isopropyl gives off about 80 kJ/mol, isobutyl to tert-butyl 141. These primary
    ions are not minima. In Sandbeck, Markewich and East (J. Org. Chem. 2016, 81, 1410, opened;
    hexyl ions, computed) the closed primary structures are transition states. A study of C3H7+
    (J. Chem. Soc. Perkin 2, 2002, b107756b) is reported to find no minimum for 1-propyl; that
    was seen only in a search summary. Nothing is computed or checked here for isobutyl. The
    energies here are those at the ionisation threshold of the radical, which is at or above the
    lowest ion the radical can make, so each gap is an upper bound for that ion, and what this
    shows is the direction of the drop, not a step with a barrier.
    """
    nprop, iprop = _CATIONS["n-propyl"], _CATIONS["isopropyl"]
    isobutyl, tbutyl = _CATIONS["isobutyl"], _CATIONS["tert-butyl"]

    # Down, not back up, by over 50 and 100 kJ/mol;
    # and a cation with no energy is out of range.
    return (
        a_hydride_shift_goes_to_the_steadier_cation(nprop, iprop)
        and a_hydride_shift_goes_to_the_steadier_cation(isobutyl, tbutyl)
        and not a_hydride_shift_goes_to_the_steadier_cation(iprop, nprop)
        and not a_hydride_shift_goes_to_the_steadier_cation(tbutyl, isobutyl)
        and energy_of(nprop) - energy_of(iprop) > quantity("50 kJ/mol")
        and energy_of(isobutyl) - energy_of(tbutyl) > quantity("100 kJ/mol")
        and not a_hydride_shift_goes_to_the_steadier_cation.applies(
            nprop, ion(C(F * 3) - C(H, charge=1) - _CH3)
        )
    )
