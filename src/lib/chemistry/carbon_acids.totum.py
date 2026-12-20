"""Acids and bases among carbon compounds: which way a proton goes, which one leaves, and Hammett.

A proton moves from an acid to a base along a curly arrow, and the difference of two measured pKa
values says how far the transfer goes, in one solvent. A molecule with several hydrogens can lose
any of them: the mechanism lists them, and the law takes the one with the lowest measured pKa.
Hammett's relation says that a group on a benzene ring acts alike on benzoic acids and on phenols,
up to a factor that belongs to the reaction. It is held where the group acts only through the ring.
"""

use("sources")

# The constants of acids and of water from
# OpenStax, and the general law of mass action.
_acids = use("acids")
_equilibrium = use("equilibrium")

# The two tables of pKa that the measured values
# below come from, and one mole per litre.
_MOLAR = quantity("1 mol/L")

# The sources give each pKa to its last digit and no uncertainty. One unit of that digit is taken
# as the standard uncertainty, so a bound is three units.


def _log10(x):
    """The logarithm of x in base 10, the base that pKa is written in."""
    return log(x) / log(10)


class Acid:
    """An acid and its measured pKa. The scale belongs to the solvent it was measured in."""

    def __init__(self, species, pka, solvent):
        """Give the molecule, its pKa made with `measured`, and the name of the solvent."""
        self.species, self.pka, self.solvent = species, pka, solvent


def _ring(group):
    """A benzene ring, six carbons with three
    double bonds, with `group` on one of them.
    """
    return ring(C(H) - double - C(H) - C(H) - double - C(H) - C(H) - double - C(group))


# The acids and bases of the theorems, drawn bond by bond. A charge
# of -1 marks the atom that holds the extra pair of electrons.
phenol = molecule(_ring(O - H))
ethoxide = ion(C(H * 3) - C(H * 2) - O(charge=-1))
hydroxide = ion(O(H, charge=-1))
phenoxide = ion(_ring(O(charge=-1)))
acetate = ion(C(H * 3) - C(double - O) - O(charge=-1))
ammonium = ion(N(H * 4, charge=1))
phenylacetylene = molecule(_ring(C(triple - C(H))))
hydroxamic = molecule(_ring(C(double - O) - N(H) - O - H))
hydrofluoric = molecule(F - H)

# Acids in DMSO (Bordwell's scale) and in water, from Reich's tables.
in_dmso = {
    "ethanol": Acid(ethanol, measured("29.8(1)", "reich-pka-tables"), "DMSO"),
    "water": Acid(water, measured("31.4(1)", "reich-pka-tables"), "DMSO"),
    "phenol": Acid(phenol, measured("18.0(1)", "reich-pka-tables"), "DMSO"),
    "acetic acid": Acid(acetic_acid, measured("12.6(1)", "reich-pka-tables"), "DMSO"),
    "ammonium": Acid(ammonium, measured("10.5(1)", "reich-pka-tables"), "DMSO"),
    "acetone": Acid(acetone, measured("26.5(1)", "reich-pka-tables"), "DMSO"),
    "phenylacetylene": Acid(phenylacetylene, measured("28.8(1)", "reich-pka-tables"), "DMSO"),
}

# Water as an acid is 14.0 here: the constant of H+ times OH-, as the table says. 15.7 is the same
# acid on the scale that counts water as a solute.
in_water = {
    "acetic acid": Acid(acetic_acid, measured("4.8(1)", "reich-pka-tables"), "water"),
    "ammonium": Acid(ammonium, measured("9.2(1)", "reich-pka-tables"), "water"),
    "phenol": Acid(phenol, measured("10.0(1)", "reich-pka-tables"), "water"),
    "hydrofluoric acid": Acid(hydrofluoric, measured("3.2(1)", "reich-pka-tables"), "water"),
    "water": Acid(water, measured("14.0(1)", "reich-pka-tables"), "water"),
}


def _transfer(giver, acid_charge, base_charge):
    """A mechanism: a base of O or N with this charge takes the H on `giver`."""
    acid, proton, base = giver, site(H), site(O, N, charge=base_charge)

    # One arrow: the base's lone pair makes the new bond to H.
    # The other: the old bond's pair stays on the giver.
    return mechanism((acid - proton, base), arrow(base, base - proton), arrow(acid - proton, acid))


# Givers: a neutral or a positive O or N, and
# an alkyne C, which has only two neighbours.
_heteroatom = [site(O, N, charge=0), site(O, N, charge=1)]
_alkyne = site(C, joined=2)

# Each gives to a negative base, and a positive O
# or N, such as ammonium, to a neutral one too.
_by_atom = [_transfer(giver, 0, -1) for giver in (_heteroatom[0], _heteroatom[1], _alkyne)]
_by_atom += [_transfer(_heteroatom[1], 1, 0)]

# A base takes an H from the carbon next to a C=O, the alpha carbon. Its
# bond becomes a C=C, and the C=O pair moves onto the oxygen: an enolate.
_base, _hydrogen, _alpha, _carbonyl, _oxygen = (
    site(O, N, charge=-1),
    site(H),
    site(C),
    site(C),
    site(O),
)
_enolize = mechanism(
    (_base, _hydrogen - _alpha - _carbonyl - double - _oxygen),
    arrow(_base, _base - _hydrogen),
    arrow(_hydrogen - _alpha, _alpha - _carbonyl),
    arrow(_carbonyl - _oxygen, _oxygen),
)


def transfers(acid, base):
    """Every way one proton can go from a molecule to a base, with O or N, or an alkyne C, as giver.

    This says what is possible on paper. The laws below say which way it goes.
    """
    found = [r for step in [*_by_atom, _enolize] for r in step(acid, base)]

    # Two mechanisms, or two like hydrogens, can give
    # the same reaction: keep each once, in order.
    different = []
    for r in found:
        if r not in different:
            different.append(r)
    return tuple(different)


def _only_acids(*given):
    """Refuse anything but an `Acid`, as a bare pKa does not say its solvent."""
    for acid in given:
        if not isinstance(acid, Acid):
            raise ChemError(f"give an Acid(species, pKa, solvent), not {acid!r}")


def transfer_log(used, formed):
    """The log of the constant of acid + base -> their conjugates: a difference of two pKa."""
    _only_acids(used, formed)
    return formed.pka - used.pka


def _one_solvent(log_constant, used, formed):
    """Both acids were measured in one solvent, water or DMSO, where their pKa share a scale."""
    _only_acids(used, formed)
    return used.solvent == formed.solvent and used.solvent in ("water", "DMSO")


@law(
    when=_one_solvent,
    source="OpenStax Organic Chemistry, §2.9, Predicting Acid-Base Reactions from pKa Values",
    source="OpenStax Organic Chemistry, §2.9, Predicting Acid-Base Reactions from pKa Values",
)
def proton_transfer(log_constant, used, formed):
    """The log of the constant of a proton transfer is the pKa of the acid formed less that used.

    Approximate: it uses concentrations in place of activities, so it suits dilute solutions.
    The sum of the two bounds, up to two units, is the most it can be off. It is tested against an
    independent constant only in water (the two theorems with OpenStax); in DMSO it is the reading
    of Bordwell's table, and a theorem that feeds it a difference of those same pKa tests nothing.
    """
    return agrees(log_constant, formed.pka - used.pka, within=exact(2))


def _clear(gap, least):
    """The gap is settled as above the least, which a gap with overlapping bounds is not."""
    try:
        return gap > least
    except ChemError:
        return False


def _apart(candidates, chosen):
    """All were measured in one solvent, and one has a pKa at least two units below every other."""
    _only_acids(chosen, *candidates)
    if len({c.solvent for c in candidates}) != 1 or chosen not in candidates:
        return False

    # Some candidate is clearly lowest, by more than
    # two units even at the ends of the bounds.
    return any(
        all(_clear(o.pka - c.pka, exact(2)) for o in candidates if o is not c) for c in candidates
    )


@law(
    when=_apart,
    source=(
        "OpenStax Organic Chemistry, §2.9, Predicting Acid-Base Reactions from pKa "
        "Values; OpenStax Organic Chemistry, §2.8, Acid and Base Strength"
    ),
    source=(
        "OpenStax Organic Chemistry, §2.9, Predicting Acid-Base Reactions from pKa "
        "Values; OpenStax Organic Chemistry, §2.8, Acid and Base Strength"
    ),
)
def lowest_pka_leaves(candidates, chosen):
    """Of the hydrogens a base could take, the one with the lowest pKa is the one that leaves.

    It speaks of equilibrium, not of speed: the hydrogen that comes off fastest can be another.
    It reads the table, and nothing here measures which hydrogen leaves; the pKa are of model
    compounds with the other hydrogen blocked, which are not the molecule.
    """
    return all(chosen.pka < c.pka for c in candidates if c is not chosen)


# Benzohydroxamic acid has an N-H and an O-H. Each pKa is of a model compound with the other
# hydrogen replaced, in DMSO, from Reich's table (page 7).
_N_H = Acid(None, measured("14.4(1)", "reich-pka-tables"), "DMSO")  # PhC(O)NHOBn
_O_H = Acid(None, measured("18.0(1)", "reich-pka-tables"), "DMSO")  # PhC(O)NMeOH
_WHOLE = measured("13.7(1)", "reich-pka-tables")  # PhC(O)NHOH itself

# The two anions that benzohydroxamic acid can
# make: without its N-H, or without its O-H.
_N_ANION = ion(_ring(C(double - O) - N(O - H, charge=-1)))
_O_ANION = ion(_ring(C(double - O) - N(H) - O(charge=-1)))

# Benzoic acids and phenols in water, from Williams's tables (pages 7 and 9). The first column of
# each pair is the benzoic acid. Most values are marked thermodynamic there; unmarked are the
# para-nitro benzoic acid, and the phenols with m-CH3, m-OCH3, p-OCH3 and p-OH, and the table
# takes the m-CN phenol from another paper. Amino groups are left out: the table's values for
# aminobenzoic acids (4.8 to 5.0) are of the NH3+ group in the zwitterion, and not of COOH.
_CASES = {  # substituent, position: (benzoic acid pKa, phenol pKa)
    ("NO2", "meta"): ("3.45", "8.35"),
    ("CN", "meta"): ("3.60", "8.61"),
    ("Cl", "meta"): ("3.83", "9.02"),
    ("Br", "meta"): ("3.81", "9.11"),
    ("F", "meta"): ("3.87", "9.28"),
    ("I", "meta"): ("3.86", "9.17"),
    ("CH3", "meta"): ("4.24", "10.08"),
    ("OCH3", "meta"): ("4.09", "9.65"),
    ("Cl", "para"): ("3.99", "9.38"),
    ("Br", "para"): ("4.00", "9.34"),
    ("F", "para"): ("4.14", "9.95"),
    ("CH3", "para"): ("4.34", "10.19"),
    ("OCH3", "para"): ("4.47", "10.20"),
    ("OH", "para"): ("4.58", "9.96"),
    ("NO2", "para"): ("3.44", "7.14"),
    ("CN", "para"): ("3.55", "7.95"),
    ("CH3", "ortho"): ("3.91", "10.28"),
    ("Cl", "ortho"): ("2.94", "8.48"),
    ("NO2", "ortho"): ("2.17", "7.23"),
}

# Benzoic acid and phenol themselves, with H
# in place of any group, from the same tables.
_BENZOIC_H = measured("4.20(1)", "williams-pka-tables")
_PHENOL_H = measured("9.95(1)", "williams-pka-tables")


def sigma(substituent, position):
    """The constant of a group, by definition: pKa of benzoic acid less that with the group."""
    if (substituent, position) not in _CASES:
        raise ChemError(f"no benzoic acid with {position}-{substituent} is listed: see _CASES")
    return _BENZOIC_H - measured(_CASES[substituent, position][0] + "(1)", "williams-pka-tables")


def phenol_shift(substituent, position):
    """How far a group lowers the pKa of phenol, the log of K over K0, measured."""
    if (substituent, position) not in _CASES:
        raise ChemError(f"no phenol with {position}-{substituent} is listed: see _CASES")
    return _PHENOL_H - measured(_CASES[substituent, position][1] + "(1)", "williams-pka-tables")


def hammett_miss(log_ratio, sigma_, anchor_log_ratio, anchor_sigma):
    """How far the log of K over K0 is from rho times sigma, where rho is the anchor's own ratio."""
    return abs(log_ratio * anchor_sigma - anchor_log_ratio * sigma_) / anchor_sigma


def _through_the_ring(log_ratio, sigma_, anchor_log_ratio, anchor_sigma, position, solvent="water"):
    """A meta group, or para with sigma from -0.25 to 0.3, in water, with an anchor above 0.3."""
    # Every number must be exact or a plain Quantity
    # without a unit; anything else is refused.
    for value in (log_ratio, sigma_, anchor_log_ratio, anchor_sigma):
        if not isinstance(value, Quantity):
            exact(value)  # which refuses a float
        elif value.dimension != Quantity(1).dimension:
            raise ChemError(f"a log of K and a sigma are plain numbers without a unit, not {value}")
    if (
        solvent != "water"
        or position not in ("meta", "para")
        or not _clear(anchor_sigma, exact("0.3"))
    ):
        return False
    if position == "meta":
        return True

    # A para group must be settled inside -0.25 to 0.3, bounds and all.
    return _clear(sigma_ + exact("0.25"), 0) and _clear(exact("0.3") - sigma_, 0)


@law(
    when=_through_the_ring,
    source=(
        "Hammett, J. Am. Chem. Soc. 59:96 (1937), doi:10.1021/ja01280a022; Wikipedia, "
        "Hammett equation, https://en.wikipedia.org/wiki/Hammett_equation, read on "
        "2026-12-20"
    ),
    source=(
        "Hammett, J. Am. Chem. Soc. 59:96 (1937), doi:10.1021/ja01280a022; Wikipedia, "
        "Hammett equation, https://en.wikipedia.org/wiki/Hammett_equation, read on "
        "2026-12-20"
    ),
)
def hammett(log_ratio, sigma_, anchor_log_ratio, anchor_sigma, position, solvent="water"):
    """The log of K over K0 is rho times sigma, with sigma from benzoic acids in water at 25 C.

    Rho is the reaction's own number, found from one group, the anchor: the anchor's log of K over
    K0 divided by its sigma. Approximate: to half a unit in the log. The groups inside the range
    miss by 0.19 at most, but their bounds are up to 0.35, so 0.5 is those two added and rounded
    up: it is not a measure of how well the rule holds. Para-methoxy, at the edge of the range,
    misses by 0.33 with a bound of 0.29, so it is settled neither as holding nor as failing. A
    para group that gives or takes a pair of electrons straight through the ring to the oxygen
    (nitro, cyano, hydroxy) breaks it, and so does any ortho group. The edges of sigma for para
    groups lie in gaps of the data: no group lies between 0.21 and 0.65, and 0.3 is the least
    round number that keeps para-chloro (0.21, bound 0.06) clear of its edge, and not a measured
    limit. The anchor must be above 0.3 so that the bound of rho, which is that of the anchor's
    sigma divided by it, stays below a fifth.
    """
    return hammett_miss(log_ratio, sigma_, anchor_log_ratio, anchor_sigma) < exact("0.5")


# The one group that fixes rho for phenols: meta-nitro,
# the largest sigma of the meta groups here.
_ANCHOR = ("NO2", "meta")


def _case(group):
    """The arguments of `hammett` for a group: its
    phenol shift and sigma, the anchor's, where.
    """
    return (phenol_shift(*group), sigma(*group), phenol_shift(*_ANCHOR), sigma(*_ANCHOR), group[1])


@theorem
def phenol_gives_its_proton_to_ethoxide_in_dmso():
    """Arrows make the transfer, and the table puts it far forward: 10^11.8, bound 0.6 in the log.

    This reads the table. It is not a test of the law, which has no second measurement in DMSO.
    """
    used, formed = in_dmso["phenol"], in_dmso["ethanol"]
    constant = transfer_log(used, formed)

    # Of the ways the mechanisms find, exactly one makes phenoxide.
    (found,) = [r for r in transfers(phenol, ethoxide) if phenoxide in r.products.amounts]
    return found == phenol + ethoxide >> phenoxide + ethanol and _clear(constant, 10)


@theorem
def ethoxide_takes_a_hydrogen_of_acetone_and_makes_an_enolate():
    """The mechanism moves three pairs. The table gives 10^3.3, bound 0.6 in the log: 2 to 4."""
    used, formed = in_dmso["acetone"], in_dmso["ethanol"]

    # Acetone has only C-H hydrogens, so the one way found is the enolate's.
    (found,) = transfers(acetone, ethoxide)
    enolate = ion(C(H * 2) - double - C(C(H * 3)) - O(charge=-1))

    # The log of the constant lies between 2 and 4, bounds and all.
    return (
        found == acetone + ethoxide >> enolate + ethanol
        and _clear(transfer_log(used, formed), 2)
        and not _clear(transfer_log(used, formed), 4)
    )


@theorem
def a_terminal_alkyne_goes_to_ethoxide_only_about_tenfold():
    """The table puts phenylacetylene 1.0 from ethanol in the log, bound 0.6: over 0, not over 2."""
    used, formed = in_dmso["phenylacetylene"], in_dmso["ethanol"]
    constant = transfer_log(used, formed)
    (found,) = transfers(phenylacetylene, ethoxide)

    # The end carbon of the triple bond keeps the pair, as the acetylide anion.
    anion = ion(_ring(C(triple - C(charge=-1))))
    return anion in found.products.amounts and _clear(constant, 0) and not _clear(constant, 2)


@theorem
def acetic_acid_is_the_stronger_acid_in_water_and_ammonium_in_dmso():
    """Neither scale is the other's: the order of two acids can turn over when the solvent does."""
    water_order = in_water["acetic acid"].pka < in_water["ammonium"].pka
    dmso_order = in_dmso["ammonium"].pka < in_dmso["acetic acid"].pka

    # A pKa from water against one from DMSO
    # means nothing, so the law refuses the pair.
    mixed = transfer_log(in_water["acetic acid"], in_dmso["ammonium"])
    return (
        water_order
        and dmso_order
        and not proton_transfer.applies(mixed, in_water["acetic acid"], in_dmso["ammonium"])
    )


@theorem
def acetic_acid_and_hydroxide_in_water_agree_with_the_constants_of_acids():
    """Two sources: the pKa table gives 10^9.2, and Ka over Kw from OpenStax gives 1.8e9."""
    used, formed = in_water["acetic acid"], in_water["water"]

    # The constant of the transfer is Ka of
    # acetic acid over the constant of water.
    constant = _acids.acetic_constant / _acids.water_constant()
    r = reaction(acetic_acid + hydroxide >> acetate + water)
    one = _MOLAR

    # 0.1 M acetate with 1e-3 M of acid and of hydroxide left
    # still goes forward. With 1e-6 M of each it has gone past
    # the balance, and goes back.
    at_rest = {acetic_acid: one / 1000, hydroxide: one / 1000, acetate: one / 10, water: one}
    past = {acetic_acid: one / 10**6, hydroxide: one / 10**6, acetate: one / 10, water: one}

    # At the balance, acid and hydroxide are equal
    # and their product is 0.1 M over the constant.
    equilibrium_mix = {
        acetic_acid: sqrt(one**2 / 10 / constant),
        hydroxide: sqrt(one**2 / 10 / constant),
        acetate: one / 10,
        water: one,
    }
    return (
        proton_transfer(_log10(constant), used, formed)
        and _equilibrium.mass_action(r, equilibrium_mix, constant)
        and _equilibrium.moves_forward(r, at_rest, constant)
        and not _equilibrium.moves_forward(r, past, constant)
    )


@theorem
def hydrofluoric_acid_gives_a_proton_to_acetate_by_about_36():
    """Ka of HF over Ka of acetic acid (OpenStax) against the two pKa values (Reich)."""
    used, formed = in_water["hydrofluoric acid"], in_water["acetic acid"]
    constant = _acids.hydrofluoric_constant / _acids.acetic_constant

    # It holds this way round and fails the other
    # way, where the sign of the log is wrong.
    return proton_transfer(_log10(constant), used, formed) and not proton_transfer(
        _log10(constant), formed, used
    )


@theorem
def the_mechanism_lists_two_hydrogens_of_hydroxamic_acid_and_the_lower_pka_wins():
    """The N-H and the O-H are the only ones that O or N can give, and the N-H model is 3.6 lower.

    This reads the models' table; the law that picks the lowest is not tested by it.
    """
    # The products of every way found, but for the ethanol that each makes.
    ones = transfers(hydroxamic, ethoxide)
    bases = {p for r in ones for p in r.products.amounts if p not in (ethanol,)}
    candidates = [_N_H, _O_H]

    # Two anions, and the law picks the N-H and refuses the O-H.
    return (
        bases == {_N_ANION, _O_ANION}
        and lowest_pka_leaves(candidates, _N_H)
        and not lowest_pka_leaves(candidates, _O_H)
    )


@theorem
def the_whole_molecule_sits_near_its_nitrogen_model_and_far_from_its_oxygen_model():
    """The parent, 13.7, is 0.7 below the N-H model (bound 0.6) and 4.3 below the O-H model.

    If the models were exact, the parent would sit at the lower of the two, as the Ka of two
    hydrogens add. It is 0.7 lower than that, which is what replacing the other hydrogen by a
    benzyl or a methyl changes; how much of it is that is not known here.
    """
    # Settled below the N-H model, and further
    # below the O-H model than below the N-H one.
    return _clear(_N_H.pka - _WHOLE, 0) and _clear(_O_H.pka - _WHOLE, _N_H.pka - _WHOLE)


@theorem
def two_hydrogens_two_and_a_half_units_apart_are_outside_the_rule():
    """In acetohydroxamic acid the models give 17.1 and 19.6: a gap of 2.5, too near 2 to settle."""
    # The N-H and O-H models of acetohydroxamic acid, in DMSO.
    nitrogen = Acid(None, measured("17.1(1)", "reich-pka-tables"), "DMSO")
    oxygen = Acid(None, measured("19.6(1)", "reich-pka-tables"), "DMSO")

    # The second case mixes an acid of pKa 5.0 in
    # water with the O-H model in DMSO: no one scale.
    return not lowest_pka_leaves.applies(
        [nitrogen, oxygen], nitrogen
    ) and not lowest_pka_leaves.applies(
        [Acid(None, measured("5.0(1)", "reich-pka-tables"), "water"), _O_H], _O_H
    )


@theorem
def sigma_is_the_shift_in_benzoic_acid_and_matches_hammetts_table_roughly():
    """Hammett's 1937 table (via Wikipedia) has 0.710 for m-nitro and 0.227 for p-chloro.

    Here they are 0.75 and 0.21, each with a bound of 0.06; their differences, 0.04 and 0.017,
    lie inside it.
    """
    # Hammett's values against sigma read off
    # the benzoic acids of Williams's table.
    return agrees(sigma("NO2", "meta"), exact("0.710"), within=exact("0.07")) and agrees(
        sigma("Cl", "para"), exact("0.227"), within=exact("0.07")
    )


@theorem
def rho_of_phenols_from_one_group_is_within_its_bound_of_hammetts_2_008():
    """Hammett's value for phenols in water is 2.008 (listed on Wikipedia). One group gives 2.13.

    The difference, 0.13, is under the bound of 0.28 that rho has from one group.
    """
    # Rho is how much more a group moves phenol than it moves benzoic acid.
    rho = phenol_shift(*_ANCHOR) / sigma(*_ANCHOR)
    return agrees(rho, exact("2.008"), within=exact("0.3"))


@theorem
def sigma_from_benzoic_acids_predicts_phenols_for_groups_it_was_not_fitted_on():
    """Eleven groups other than the anchor, meta and para, each within half a unit in the log.

    This says less than it seems to. With half a unit allowed, four of the eleven would pass even if
    groups did nothing at all (meta and para methyl, meta methoxy, para fluoro), as their own shifts
    are smaller than that. The other seven would not, and they carry the test.
    """
    # Every group in the range but the anchor,
    # which made rho and so cannot test it.
    tested = [g for g in _CASES if g != _ANCHOR and hammett.applies(*_case(g))]
    return len(tested) == 11 and all(hammett(*_case(g)) for g in tested)


@theorem
def a_wrong_sigma_is_false():
    """The sigma of m-chloro with the phenol shift of m-methyl misses by 0.9."""
    _, _, anchor_log, anchor_sigma, _ = _case(_ANCHOR)

    # Two groups crossed: the shift of one against the sigma of the other.
    return not hammett(
        phenol_shift("CH3", "meta"), sigma("Cl", "meta"), anchor_log, anchor_sigma, "meta"
    )


@theorem
def strong_pi_groups_and_ortho_groups_are_outside_and_do_miss():
    """Para nitro, and ortho methyl, chloro, and nitro, miss by 0.9 to 1.6.

    Para methoxy breaks the rule as well, at the other end: it raises the pKa of phenol by 0.25,
    where the rule says 0.58. That is a miss of 0.33, which half a unit would let through.
    Para cyano (0.61, bound 0.5) and hydroxy (0.80, bound 0.32) are outside too, but their bounds
    do not settle a miss above 0.5.
    """
    out = [("NO2", "para")]
    out += [("CH3", "ortho"), ("Cl", "ortho"), ("NO2", "ortho")]

    # Each is out of range, and its miss is
    # settled above half a unit, bounds and all.
    return all(
        not hammett.applies(*_case(g)) and _clear(hammett_miss(*_case(g)[:4]), exact("0.5"))
        for g in out
    )


@theorem
def hammett_is_refused_in_dmso_for_ortho_and_for_a_weak_anchor():
    """Even an ortho group with a mild sigma is outside, as is an anchor with sigma near zero."""
    log_ratio, sigma_, anchor_log, anchor_sigma, position = _case(("Cl", "meta"))

    # Meta-methyl, whose sigma is near zero, as an anchor.
    weak = _case(("CH3", "meta"))

    # The same meta-chloro case in DMSO, at ortho,
    # and with the weak anchor: each is refused.
    return (
        not hammett.applies(log_ratio, sigma_, anchor_log, anchor_sigma, position, "DMSO")
        and not hammett.applies(log_ratio, exact("0.1"), anchor_log, anchor_sigma, "ortho")
        and not hammett.applies(log_ratio, sigma_, weak[0], weak[1], position)
    )
