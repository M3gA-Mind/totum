"""Reactions in which electrons go round a ring all at once: Diels and Alder, and rings that
open and close.

Three arrows in a ring turn butadiene and ethylene into cyclohexene, and the same arrows run
backwards take it apart. A `mechanism` lists such ways; here the orbitals say which of them go in
the dark (Woodward and Hoffmann). On the way to a ring, the p orbitals that overlap make a ring of
their own. With no sign change round it (Huckel) it is steady with 4n+2 electrons, and with one
(Mobius) with 4n. Steady is worked out from the levels of `conjugation`, not stated, and light
swaps the rule. Last come the heat and the rates of the Diels-Alder reaction, and where entropy
turns it round.

Approximate: the rule says which way a ring closes, and whether a ring of overlaps is steady. It
never says that a reaction does not happen: a forbidden one has a higher barrier, and the
measured one below goes by another route. It says nothing of a yield, or of what any flask does.
"""

from totum.units import Quantity

use("sources")

_conjugation = use("conjugation")
_constants = use("constants")
_thermodynamics = use("thermodynamics")
_barriers = use("barriers")
_counting = use("counting")
_simulation = use("simulation")

_R = _constants.gas_constant


# Kinds of reactions, as arrows. Each atom is a site; the arrows say where the pairs go.


def _chain(atoms, doubles):
    """Sites in a row, joined by single bonds except at the places (counted from 0) in `doubles`."""
    chain = atoms[0]
    for i, atom in enumerate(atoms[1:]):
        chain = chain - double - atom if i in doubles else chain - atom
    return chain


def _sites(count):
    """A new carbon site for each of `count` atoms, for the arrows to name."""
    return [site(C) for _ in range(count)]


def _diels_alder():
    """A diene and an alkene: the pair of the alkene reaches the diene, which moves along."""
    # The diene is c0=c1-c2=c3, and the alkene e0=e1.
    c = _sites(4)
    e = _sites(2)

    # The pair of e0=e1 joins e0 to c0, the pair of c0=c1 moves to c1-c2,
    # and the pair of c2=c3 joins c3 to e1. That closes a ring of six.
    return mechanism(
        (_chain(c, {0, 2}), _chain(e, {0})),
        arrow(e[0] - e[1], e[0] - c[0]),
        arrow(c[0] - c[1], c[1] - c[2]),
        arrow(c[2] - c[3], c[3] - e[1]),
    )


def _retro_diels_alder():
    """The same arrows backwards: the ring comes apart into a diene and an alkene."""
    # Cyclohexene: a0 to a5 round a ring, with its double bond a3=a4.
    a = _sites(6)
    return mechanism(
        (_chain(a, {3}), a[5] - a[0]),
        arrow(a[3] - a[4], a[2] - a[3]),
        arrow(a[1] - a[2], a[0] - a[1]),
        arrow(a[5] - a[0], a[4] - a[5]),
    )


def _two_plus_two():
    """Two alkenes close a ring of four."""
    # The pair of each double bond makes one of the two new bonds.
    a, b = _sites(2), _sites(2)
    return mechanism(
        (_chain(a, {0}), _chain(b, {0})),
        arrow(a[0] - a[1], a[0] - b[0]),
        arrow(b[0] - b[1], a[1] - b[1]),
    )


def closing(count):
    """A chain of alternate double bonds joins its ends: butadiene to cyclobutene."""
    if count < 4 or count % 2:
        raise ChemError(f"a chain that closes has an even number of atoms, at least 4: {count}")

    # Each double bond but the last moves one place along. The pair of the
    # last one joins the two ends.
    c = _sites(count)
    steps = [arrow(c[i] - c[i + 1], c[i + 1] - c[(i + 2) % count]) for i in range(0, count - 2, 2)]
    return mechanism(_chain(c, set(range(0, count, 2))), *steps, arrow(c[-2] - c[-1], c[-1] - c[0]))


def opening(count):
    """The reverse: the single bond between the ends of a ring of `count` atoms breaks."""
    if count < 4 or count % 2:
        raise ChemError(f"a ring that opens has an even number of atoms, at least 4: {count}")

    # The ring has double bonds a1=a2, a3=a4, ..., and its ends are a0 and
    # the last atom. Their bond becomes a double bond a0=a1, and each double
    # bond of the ring moves one place along.
    a = _sites(count)
    steps = [arrow(a[j] - a[j + 1], a[j + 1] - a[j + 2]) for j in range(1, count - 2, 2)]
    return mechanism(
        (_chain(a, set(range(1, count - 2, 2))), a[-1] - a[0]),
        arrow(a[-1] - a[0], a[0] - a[1]),
        *steps,
    )


diels_alder, retro_diels_alder, two_plus_two = _diels_alder(), _retro_diels_alder(), _two_plus_two()

# The molecules here, read from SMILES, which writes a molecule as one line:
# C for a carbon, = for a double bond, and a digit where a ring closes.
_butadiene, _cyclobutene = read_smiles("C=CC=C"), read_smiles("C1C=CC1")
_hexatriene, _cyclohexadiene = read_smiles("C=CC=CC=C"), read_smiles("C1=CC=CCC1")
_cyclohexene, _cyclopentadiene = read_smiles("C1CCC=CC1"), read_smiles("C1C=CC=C1")
_dicyclopentadiene = read_smiles("C1C=CC2C1C3CC2C=C3")


@theorem
def three_arrows_make_cyclohexene_and_the_same_arrows_backwards_unmake_it():
    """Butadiene and ethylene give cyclohexene, with nothing else; cyclohexene gives them back."""
    forward = diels_alder(_butadiene, ethylene)
    back = retro_diels_alder(_cyclohexene)
    return (
        forward == (_butadiene + ethylene >> _cyclohexene,)
        and back == (_cyclohexene >> _butadiene + ethylene,)
        and len(diels_alder.arrows) == 3
    )


@theorem
def cyclopentadiene_adds_to_itself_and_ethylene_alone_does_not():
    """Two cyclopentadienes give dicyclopentadiene (its bonds, not endo or exo)."""
    (found,) = diels_alder(_cyclopentadiene, _cyclopentadiene)
    return list(found.products.amounts) == [_dicyclopentadiene] and diels_alder(ethylene) == ()


@theorem
def two_ethylenes_make_cyclobutane_by_two_arrows():
    """The mechanism lists it; the orbitals below say what it costs."""
    return two_plus_two(ethylene, ethylene) == (2 * ethylene >> read_smiles("C1CCC1"),)


@theorem
def chains_close_and_rings_open_by_the_same_arrows():
    """Butadiene and cyclobutene, hexatriene and cyclohexadiene, each turned into the other."""
    return (
        closing(4)(_butadiene) == (_butadiene >> _cyclobutene,)
        and opening(4)(_cyclobutene) == (_cyclobutene >> _butadiene,)
        and closing(6)(_hexatriene) == (_hexatriene >> _cyclohexadiene,)
        and opening(6)(_cyclohexadiene) == (_cyclohexadiene >> _hexatriene,)
    )


# A ring of overlaps. `twists` is the number of sign changes: 0 for Huckel, 1 for Mobius.


def _twisted_rows(count, twists):
    """The table of steps of a ring of `count` atoms, with one twist or none.

    The twist flips the sign of the link between the last atom and the first.
    """
    rows = _conjugation.ring(count)
    if twists == 1:
        rows[0][count - 1] = rows[count - 1][0] = exact(1)
    return rows


def twisted_levels(count, twists):
    """The energies of a ring of overlaps, lowest first, with no sign change or one.

    Without a change the waves close on themselves: -2 cos(2 pi k / n), the levels of
    `conjugation`. With one, a wave comes back upside down and must go round twice: the angles are
    odd multiples of pi / n. Every level comes twice, except the highest of a ring of an odd
    number of atoms (a flat ring has only its lowest single, and its highest if the number is even).
    """
    if not (
        isinstance(count, int) and count >= 3 and not isinstance(twists, bool) and twists in (0, 1)
    ):
        raise ChemError(
            f"a ring has 3 or more atoms and 0 or 1 sign changes, not {count} and {twists}"
        )
    if twists == 0:
        return _conjugation.ring_levels(count)

    # With a twist, the angles are pi / n, pi / n, 3 pi / n, 3 pi / n, ...
    return [-2 * cos(pi * (2 * (k // 2) + 1) / count) for k in range(count)]


def _closed(levels, filled):
    """Whether `filled` electrons of one spin end between two levels that are not equal."""
    return filled in (0, len(levels)) or not agrees(levels[filled] - levels[filled - 1], 0)


def steady(count, electrons, twists=0, lit=False):
    """Whether the electrons fill every level that they reach, so that no level is left half full.

    Each level holds one electron of each spin, and the two spins fill levels on their own. In the
    dark they are equal in number. In light one electron has moved up and its spin is free, so one
    spin has one more than half, and the other one fewer (a triplet). Each must close its levels.
    The light rule of Woodward and Hoffmann is stated for the first excited state, usually a
    singlet; the triplet is the simplest state that this table of levels can fill, and it gives the
    same answer for every ring here. Whether a given reaction goes by a singlet or a triplet is
    not decided.
    """
    for name, value in (("atoms", count), ("electrons", electrons)):
        if not isinstance(value, int) or isinstance(value, bool):
            raise ChemError(f"count the {name} as a whole number, not {value!r}")
    if not (2 <= electrons <= count and electrons % 2 == 0):
        raise ChemError(
            f"an even number of electrons, at least 2 and at most the {count} atoms: {electrons}"
        )
    levels = twisted_levels(count, twists)

    # Half the electrons have each spin; in light, one has moved from one
    # spin to the other.
    up, down = electrons // 2 + lit, electrons // 2 - lit
    return _closed(levels, up) and _closed(levels, down)


def counted(electrons, twists):
    """The rule of Huckel and Mobius: 4n+2 electrons for no sign change, 4n for one."""
    _counting.no_truth_values(electrons=electrons, twists=twists)
    return electrons % 4 == (2 if twists == 0 else 0)


def _ring_of_overlaps(count, electrons, twists):
    """The ring has 3 or more atoms, and an even number of electrons, no more than the atoms."""
    return (
        all(isinstance(x, int) and not isinstance(x, bool) for x in (count, electrons, twists))
        and count >= 3
        and 2 <= electrons <= count
        and electrons % 2 == 0
        and twists in (0, 1)
    )


@law(
    when=_ring_of_overlaps,
    source=(
        "Hückel, Z. Phys. 70:204 (1931), doi:10.1007/BF01339530; Woodward and Hoffmann, "
        "Angew. Chem. Int. Ed. 8:781 (1969), doi:10.1002/anie.196907811; Wikipedia, "
        "Hückel's rule, https://en.wikipedia.org/wiki/H%C3%BCckel%27s_rule, read on "
        "2026-12-20"
    ),
    source=(
        "Hückel, Z. Phys. 70:204 (1931), doi:10.1007/BF01339530; Woodward and Hoffmann, "
        "Angew. Chem. Int. Ed. 8:781 (1969), doi:10.1002/anie.196907811; Wikipedia, "
        "Hückel's rule, https://en.wikipedia.org/wiki/H%C3%BCckel%27s_rule, read on "
        "2026-12-20"
    ),
)
def huckel_and_mobius(count, electrons, twists):
    """A ring of p orbitals is steady with 4n+2 electrons if its sign holds, 4n if it flips once.

    Steady means that the levels the electrons reach are full. The ring here is the one that p
    orbitals make on the way to a new ring, so the levels are those of a flat ring, with every
    overlap alike. Only for electrons that are in pairs.
    """
    return steady(count, electrons, twists) == counted(electrons, twists)


@law(
    when=_ring_of_overlaps,
    source=(
        "Woodward and Hoffmann, Angew. Chem. Int. Ed. 8:781 (1969), "
        "doi:10.1002/anie.196907811; Wikipedia, Woodward–Hoffmann rules, "
        "https://en.wikipedia.org/wiki/Woodward%E2%80%93Hoffmann_rules, read on "
        "2026-12-20"
    ),
    source=(
        "Woodward and Hoffmann, Angew. Chem. Int. Ed. 8:781 (1969), "
        "doi:10.1002/anie.196907811; Wikipedia, Woodward-Hoffmann rules, "
        "https://en.wikipedia.org/wiki/Woodward%E2%80%93Hoffmann_rules, read on "
        "2026-12-20"
    ),
)
def light_swaps_the_rule(count, electrons, twists):
    """In light the ring is steady exactly where it was not in the dark.

    The electron that light lifts leaves its partner, and the triplet fills the levels of each
    spin on its own.
    """
    return steady(count, electrons, twists, lit=True) == (not steady(count, electrons, twists))


def _two_systems(first, second):
    """Two flat chains of pi electrons, each with a pair or more, in a ring of up to 16 atoms."""
    return (
        isinstance(first, int)
        and isinstance(second, int)
        and first >= 2
        and second >= 2
        and first % 2 == 0
        and second % 2 == 0
        and first + second <= 16
    )


@law(
    when=_two_systems,
    source=(
        "Woodward and Hoffmann, Angew. Chem. Int. Ed. 8:781 (1969), "
        "doi:10.1002/anie.196907811; Wikipedia, Woodward–Hoffmann rules, "
        "https://en.wikipedia.org/wiki/Woodward%E2%80%93Hoffmann_rules, read on "
        "2026-12-20"
    ),
    source=(
        "Woodward and Hoffmann, Angew. Chem. Int. Ed. 8:781 (1969), "
        "doi:10.1002/anie.196907811; Wikipedia, Woodward-Hoffmann rules, "
        "https://en.wikipedia.org/wiki/Woodward%E2%80%93Hoffmann_rules, read on "
        "2026-12-20"
    ),
)
def suprafacial_cycloaddition(first, second):
    """Two pi systems that meet face to face close a ring in the dark if their electrons are 4n+2.

    4 and 2 go (Diels-Alder), and 2 and 2 do not. Each system has one electron for each atom.
    """
    # Face to face, the ring of overlaps has no twist, and has an atom and
    # an electron for each of both systems.
    return steady(first + second, first + second, 0) == ((first + second) % 4 == 2)


def thermal_motion(count, lit=False):
    """How the ends of a chain turn to join: `disrotatory` has no sign change, `conrotatory` one.

    Whichever of the two makes a steady ring is the one that goes. If both or neither do, this
    is an error.
    """
    # Ends that turn opposite ways keep the sign round the ring; ends that
    # turn the same way flip it once.
    flat, twisted = (steady(count, count, twists, lit) for twists in (0, 1))
    if flat == twisted:
        raise ChemError(f"neither or both turns are steady for {count} atoms")
    return "disrotatory" if flat else "conrotatory"


def _chain_that_closes(count, lit=False):
    """The chain has an even number of atoms, from 4 to 16."""
    return isinstance(count, int) and 4 <= count <= 16 and count % 2 == 0


@law(
    when=_chain_that_closes,
    source=(
        "Woodward and Hoffmann, Angew. Chem. Int. Ed. 8:781 (1969), "
        "doi:10.1002/anie.196907811; Wikipedia, Woodward–Hoffmann rules, "
        "https://en.wikipedia.org/wiki/Woodward%E2%80%93Hoffmann_rules, read on "
        "2026-12-20"
    ),
    source=(
        "Woodward and Hoffmann, Angew. Chem. Int. Ed. 8:781 (1969), "
        "doi:10.1002/anie.196907811; Wikipedia, Woodward-Hoffmann rules, "
        "https://en.wikipedia.org/wiki/Woodward%E2%80%93Hoffmann_rules, read on "
        "2026-12-20"
    ),
)
def electrocyclic_closing(count, lit=False):
    """A chain with an even number of pairs closes conrotatory, and with an odd number disrotatory.

    In light it is the other way. Conrotatory is when both ends turn the same way, and
    disrotatory when they turn opposite ways.
    """
    # An even number of pairs is 4n electrons. Light swaps the answer.
    pairs_even = (count // 2) % 2 == 0
    expected = "conrotatory" if pairs_even != lit else "disrotatory"
    return thermal_motion(count, lit) == expected


def ring_of(m):
    """The number of atoms a mechanism joins in a ring, and the electrons that its arrows move."""
    if not isinstance(m, Mechanism):
        raise ChemError(f"give the `mechanism` whose arrows make the ring, not {m!r}")

    # A ring needs one electron for each site, and an arrow at every site.
    atoms, electrons = len(m.sites), sum(move.electrons for move in m.arrows)
    if electrons != atoms or any(all(s not in _ends(move) for move in m.arrows) for s in m.sites):
        raise ChemError(f"these arrows do not take one electron round each of {atoms} sites")
    return atoms, electrons


def _ends(move):
    """The sites that an arrow touches."""
    return {
        s
        for place in (move.start, move.end)
        for s in (place if isinstance(place, tuple) else (place,))
    }


def allowed_in_the_dark(m, twists=0, lit=False):
    """Whether the ring that the arrows of a mechanism make is steady."""
    atoms, electrons = ring_of(m)
    return steady(atoms, electrons, twists, lit)


@theorem
def the_levels_with_and_without_a_sign_change_are_those_of_the_table():
    """For rings of 3 to 10 atoms, each list is checked against the table of steps itself."""
    return all(
        _conjugation.are_levels(_twisted_rows(n, t), twisted_levels(n, t))
        for n in range(3, 11)
        for t in (0, 1)
    )


@theorem
def benzene_is_steady_flat_and_cyclobutadiene_with_a_twist():
    """Six electrons are steady without a sign change and not with one; four are the other way."""
    return (
        steady(6, 6, 0)
        and not steady(6, 6, 1)
        and steady(4, 4, 1)
        and not steady(4, 4, 0)
        and steady(10, 10, 0)
        and steady(8, 8, 1)
    )


@theorem
def the_rule_holds_for_every_ring_of_up_to_14_atoms_and_is_refused_outside_its_range():
    """Every even number of electrons up to the atoms, flat or twisted; odd or too many refused."""
    return (
        all(
            huckel_and_mobius(n, e, t) and light_swaps_the_rule(n, e, t)
            for n in range(3, 15)
            for e in range(2, n + 1, 2)
            for t in (0, 1)
        )
        and not huckel_and_mobius.applies(5, 5, 0)
        and not huckel_and_mobius.applies(4, 6, 0)
        and not huckel_and_mobius.applies(2, 2, 0)
        and not huckel_and_mobius.applies(6, 6, 2)
        and not light_swaps_the_rule.applies(6, 0, 0)
        and huckel_and_mobius.applies(3, 2, 1)
        and huckel_and_mobius.applies(14, 14, 1)
    )


@theorem
def a_rule_with_the_parity_swapped_fails_on_benzene():
    """Taking 4n for a flat ring is false: benzene has six, and its levels are full."""
    return steady(6, 6, 0) and 6 % 4 != 0 and steady(4, 4, 0) == (4 % 4 == 2)


@theorem
def cycloadditions_of_two_and_four_go_and_two_and_two_do_not():
    """The rule for each pair of pi systems up to 16 atoms, with ranges tried on both sides."""
    return (
        suprafacial_cycloaddition(4, 2)
        and suprafacial_cycloaddition(2, 2)
        and suprafacial_cycloaddition(6, 4)
        and steady(6, 6)
        and not steady(4, 4)
        and not steady(8, 8)
        and all(
            suprafacial_cycloaddition(a, b)
            for a in (2, 4, 6, 8)
            for b in (2, 4, 6, 8)
            if a + b <= 16
        )
        and suprafacial_cycloaddition.applies(8, 8)
        and not suprafacial_cycloaddition.applies(9, 2)
        and not suprafacial_cycloaddition.applies(10, 8)
        and not suprafacial_cycloaddition.applies(0, 2)
        and not suprafacial_cycloaddition.applies(-4, 2)
    )


@theorem
def each_mechanism_here_is_held_to_the_rule_by_its_own_arrows():
    """Diels-Alder is steady; two and two is not, except in light or with a twist."""
    return (
        allowed_in_the_dark(diels_alder)
        and allowed_in_the_dark(retro_diels_alder)
        and not allowed_in_the_dark(two_plus_two)
        and allowed_in_the_dark(two_plus_two, lit=True)
        and allowed_in_the_dark(two_plus_two, twists=1)
        and not allowed_in_the_dark(closing(4))
        and allowed_in_the_dark(closing(4), twists=1)
        and allowed_in_the_dark(closing(6))
        and not allowed_in_the_dark(closing(6), twists=1)
        and allowed_in_the_dark(opening(4), twists=1)
    )


@theorem
def arrows_that_do_not_go_round_a_ring_are_refused():
    """A substitution moves four electrons round three atoms, so there is no ring to count."""
    # An oxygen with a negative charge pushes bromine off a carbon, and
    # bromine leaves with the pair of its bond.
    base, carbon, leaving = site(O, charge=-1), site(C), site(Br)
    substitution = mechanism(
        (base, carbon - leaving),
        arrow(base, base - carbon),
        arrow(carbon - leaving, leaving),
    )
    try:
        ring_of(substitution)
    except ChemError as problem:
        return "do not take one electron round each" in str(problem)
    return False


# Documented facts. OpenStax, Organic Chemistry, sections 30.3 to 30.5, opened:
# https://openstax.org/books/organic-chemistry/pages/30-3-stereochemistry-of-thermal-electrocyclic-reactions
# .../30-4-photochemical-electrocyclic-reactions and .../30-5-cycloaddition-reactions


def opened_dienes(arrangement, motion):
    """The shapes of hexa-2,4-diene that 3,4-dimethylcyclobutene can open to, by one motion.

    Each end turns its methyl `out` (E) or `in` (Z). Both ends turning the same way (conrotatory)
    send one methyl out and one in if the methyls started on the same face (`cis`), and both the
    same way if on opposite faces (`trans`). Opposite turns (disrotatory) do the reverse.
    """
    if arrangement not in ("cis", "trans") or motion not in ("conrotatory", "disrotatory"):
        raise ChemError("say cis or trans, and conrotatory or disrotatory")

    # One methyl out and one in is (2E,4Z); both out (2E,4E); both in (2Z,4Z).
    mixed = (arrangement == "cis") == (motion == "conrotatory")
    return {"EZ"} if mixed else {"EE", "ZZ"}


# Seen (OpenStax 30.3 and 30.4): thermal openings of 3,4-dimethylcyclobutene give (2E,4Z)-hexadiene
# from the cis ring and (2E,4E) from the trans. Ring closings by chains of 4 atoms (hexadiene), and
# of 6 (octatriene), in the dark and in light, by the number of atoms and whether light fell.
_seen_opening = {"cis": {"EZ"}, "trans": {"EE"}}
_seen_motion = {
    (4, False): "conrotatory",
    (4, True): "disrotatory",
    (6, False): "disrotatory",
    (6, True): "conrotatory",
}


@theorem
def cis_dimethylcyclobutene_opens_to_the_cis_trans_diene_so_the_turn_is_conrotatory():
    """The turn that four electrons make gives what was seen, from the cis ring and the trans.

    The trans ring could also give (2Z,4Z) by the same turn; the book finds only (2E,4E), a matter
    of crowding and not of orbitals. A disrotatory opening of the cis ring would give both methyls
    out or both in, never one of each, so the one seen is not what it gives.
    """
    # The ring of 3,4-dimethylcyclobutene opens through a chain of 4 atoms.
    motion = thermal_motion(4)
    return all(
        seen <= opened_dienes(arrangement, motion) for arrangement, seen in _seen_opening.items()
    ) and not _seen_opening["cis"] <= opened_dienes("cis", "disrotatory")


@theorem
def chains_of_four_and_six_close_one_way_in_the_dark_and_the_other_in_light():
    """The turn that the levels give is the one seen for all four cases, dark and light, 4 and 6.

    The rule holds for the chains up to 16 atoms in the same way, and is refused for odd chains
    and ones past the range.
    """
    return (
        all(thermal_motion(n, lit) == seen for (n, lit), seen in _seen_motion.items())
        and electrocyclic_closing(8)
        and electrocyclic_closing(8, True)
        and all(electrocyclic_closing(n) for n in range(4, 17, 2))
        and not electrocyclic_closing.applies(5)
        and not electrocyclic_closing.applies(18)
        and not electrocyclic_closing.applies(0)
    )


# Energy. NIST Chemistry WebBook, opened: butadiene .../cbook.cgi?ID=C106990, ethylene ID=C74851,
# cyclohexene ID=C110838 (gas, Units=SI). Rates, and the entropy of butadiene: S. W. Benson, Kinetic
# Data on Gas Phase Unimolecular Reactions, NSRDS-NBS 21 (1970), pages 269 and 307 (opened).

_formed = {
    # The first of two values for butadiene; the other, 111.9(10), is 3 kJ/mol higher.
    _butadiene: measured("108.8(8) kJ/mol", "nist-webbook"),
    ethylene: measured("52.4(5) kJ/mol", "nist-webbook"),
    _cyclohexene: measured("-4.32(98) kJ/mol", "nist-webbook"),
}

# The Diels-Alder reaction measured here, and the entropy of each gas at
# 298 K. Entropy grows with the ways the molecules can move and be placed.
_ADDITION = _butadiene + ethylene >> _cyclohexene
_s_cyclohexene = measured("310.45(1) J/mol/K", "nist-webbook")
_s_ethylene = measured("219.32(1) J/mol/K", "nist-webbook")
_s_butadiene = measured("66.6(1) cal/mol/K", "benson-1970")

# How much less heat the ring takes up than its parts, per degree. It
# changes the heat and the entropy as the temperature moves from 298 K.
_cooling = measured("-4.3(1) cal/mol/K", "benson-1970")

# The temperature of the tables, 25 degrees Celsius.
_ROOM = quantity("298.15 K")


def addition_enthalpy():
    """The heat of butadiene + ethylene -> cyclohexene as gases at 298 K, from formation heats."""
    return _thermodynamics.reaction_enthalpy(_ADDITION, _formed)


def addition_entropy():
    """The entropy change of the same, at 1 bar: three moles of freedom become one."""
    return _s_cyclohexene - _s_ethylene - _s_butadiene


def gibbs_change_at(temperature, enthalpy, entropy, heat_capacity):
    """The Gibbs energy change at a temperature, with the heat capacity change held at 298 K."""
    _above_zero("temperature", temperature)

    # G = H - T S. Away from 298 K, the heat grows by C (T - 298 K), and the
    # entropy by C ln(T / 298 K), with C the heat capacity change.
    return (
        enthalpy
        + heat_capacity * (temperature - _ROOM)
        - temperature * (entropy + heat_capacity * log(temperature / _ROOM))
    )


def _above_zero(name, value):
    """Refuse a temperature, rate, or barrier that is not above zero."""
    if not value > 0 * value:
        raise ChemError(f"the {name} must be above zero: it is {value}")


def _find(above, low="300 K", high="3000 K"):
    """The temperature between two where `above` turns from false to true, by halving 30 times."""
    cold, hot = quantity(low), quantity(high)
    if above(cold) or not above(hot):
        raise ChemError(f"the answer is not between {low} and {high}")

    # Keep the half that is still false at its cold end and true at its hot
    # end. 2700 K halved 30 times leaves about 3 millionths of a kelvin.
    for _ in range(30):
        middle_ = (cold + hot) / 2
        cold, hot = (cold, middle_) if above(middle_) else (middle_, hot)
    return (cold + hot) / 2


def turnover(enthalpy, entropy, heat_capacity):
    """The temperature at which K is 1 (at 1 bar), so that the ring falls apart above it.

    Only the middle of each number is used, so no bound is carried through the halving. Ask again
    with the enthalpy at either end of its bound to see how far the answer can move.
    """
    h, s, c = (
        _simulation.middle(enthalpy),
        _simulation.middle(entropy),
        _simulation.middle(heat_capacity),
    )

    # Above zero, the ring is worth less than its parts, so it falls apart.
    return _find(lambda t: gibbs_change_at(t, h, s, c) > quantity("0 J/mol"))


def arrhenius_rate(log_a, energy, temperature, unit):
    """A rate constant of the form A exp(-E / RT), with A given as a power of ten."""
    _above_zero("temperature", temperature)
    _above_zero("barrier energy", energy)

    # 10^log_a e^(-E / RT), written as one exponential.
    return unit * exp(log(10) * log_a - energy / (_R * temperature))


# Rates. Forward is the addition (litres per mole per second), from Rowley and Steiner, Discussions
# of the Faraday Society 10, 198 (1951), as quoted by Benson on page 307; back is the ring breaking
# (per second), the preferred line there, which is Uchiyama, Tomioka, and Amano (1964), flow, 858 K.
# Each is given to the last digit printed, and nothing is said of its scatter.
_forward = (
    measured("7.19(1)", "benson-1970"),
    measured("27.5(1) kcal/mol", "benson-1970"),
)
_backward = (
    measured("15.18(1)", "benson-1970"),
    measured("66.2(1) kcal/mol", "benson-1970"),
)

# The units of the two rates: one molecule breaking, and two meeting.
_PER_SECOND, _LITRE = quantity("1 s^-1"), quantity("1 L/mol/s")


def standard_constant(temperature, backward=_backward):
    """K at 1 bar from the two measured rates: the addition's over the ring's (`backward` is the
    log A and the energy of the ring breaking; the preferred line unless another is given)."""
    forward = arrhenius_rate(_forward[0], _forward[1], temperature, _LITRE)
    breaking = arrhenius_rate(backward[0], backward[1], temperature, _PER_SECOND)

    # Their ratio is in litres per mole. A mole of gas at 1 bar takes up
    # RT / (1 bar), and that turns it into a pure number.
    return forward / breaking * quantity("1 bar") / (_R * temperature)


def turnover_from_rates(backward=_backward):
    """The temperature at which the measured rates give K = 1 at 1 bar."""
    return _find(lambda t: _simulation.middle(standard_constant(t, backward)) < 1)


@theorem
def the_addition_gives_off_about_165_kilojoules_and_loses_187_of_entropy():
    """From NIST: -4.32 less 108.8 less 52.4. Benson's own table gives -169.5 (-40.5 kcal).

    The gap to Benson is 4 kJ/mol, inside the bound of 7 that three measured heats leave.
    The other value for butadiene in NIST (111.9) gives -168.6, so they cannot decide between
    the two. The entropy is -187.5 J/mol/K, and Benson's table gives -187.4.
    """
    heat, entropy = addition_enthalpy(), addition_entropy()

    # Benson's numbers, -169.5 kJ/mol and -44.8 cal/mol/K, against the NIST
    # ones and their bounds.
    return (
        agrees(heat, quantity("-169.5 kJ/mol"))
        and abs(_simulation.middle(heat) + quantity("165.5 kJ/mol")) < quantity("0.1 kJ/mol")
        and abs(_simulation.middle(entropy) + quantity("187.5 J/mol/K")) < quantity("0.1 J/mol/K")
        and agrees(entropy, quantity("-44.8 cal/mol/K"), within=quantity("2 J/mol/K"))
    )


@theorem
def the_ring_forms_when_cool_and_falls_apart_when_hot():
    """Gibbs energy goes from about -90 kJ/mol at 400 K to +31 at 1000 K: entropy turns it round."""
    heat, entropy = addition_enthalpy(), addition_entropy()
    cool = gibbs_change_at(quantity("400 K"), heat, entropy, _cooling)
    hot = gibbs_change_at(quantity("1000 K"), heat, entropy, _cooling)

    # Below zero the ring forms, and above zero it falls apart.
    return cool < quantity("-70 kJ/mol") and hot > quantity("20 kJ/mol")


@theorem
def the_turnover_from_heats_is_within_its_bound_of_the_one_from_rates_which_is_not_independent():
    """K = 1 at 1 bar at 850 K from NIST data, and at 859 K from the two measured rates.

    Both sit inside the bound that the heats leave on the first (817 to 883 K), so they agree to
    that bound and no better. They are not independent. Benson chose this reverse rate partly
    because it agreed with his own thermodynamics (his page says only the last two of its five
    studies do), and the entropy of butadiene is his. The heat capacity is held at its value at
    298 K up to 850 K, which is a guess; leaving it out gives 883 K, also inside the bound, so the
    heat capacity is not tested here. `the_turnover_does_not_hang_on_the_study_chosen` takes the
    other studies.
    """
    heat, entropy = addition_enthalpy(), addition_entropy()

    # The heat at each end of its bound. The more heat the ring gives off,
    # the hotter it must be before it falls apart.
    one = quantity("1 J/mol")
    least, most = (_simulation.middle(heat) + sign * heat.error * one for sign in (-1, 1))
    hot, cold = (turnover(h, entropy, _cooling) for h in (least, most))

    # The middle, the same with no heat capacity change, and the rates.
    meant, flat = turnover(heat, entropy, _cooling), turnover(heat, entropy, 0 * _cooling)
    seen = turnover_from_rates()
    return (
        cold < seen < hot
        and cold < flat < hot
        and quantity("840 K") < meant < quantity("860 K")
        and quantity("855 K") < seen < quantity("865 K")
    )


# Which way each temperature carries a rate. Studies of the ring breaking (page 307), as the
# Arrhenius line each one reports and the middle of the temperatures it covered.
_studies = {
    "Kuchler 1939, static": (
        measured("12.95(1)", "benson-1970"),
        measured("57.5(1) kcal/mol", "benson-1970"),
        quantity("798 K"),
    ),
    "Smith and Gordon 1961, static": (
        measured("17.15(1)", "benson-1970"),
        measured("72.7(1) kcal/mol", "benson-1970"),
        quantity("753 K"),
    ),
    "Kraus et al. 1957, flow": (
        measured("12.13(1)", "benson-1970"),
        measured("55.1(1) kcal/mol", "benson-1970"),
        quantity("978 K"),
    ),
    "Tsang 1965, shock tube": (
        measured("15.02(1)", "benson-1970"),
        measured("66.7(1) kcal/mol", "benson-1970"),
        quantity("1025 K"),
    ),
}


# The five lines of the ring breaking: the four studies, and Uchiyama's.
_lines = {name: (a, e) for name, (a, e, _) in _studies.items()} | {"Uchiyama 1964, flow": _backward}


def carried_rate(known_temperature, known_rate, energy, temperature):
    """The rate of a one-molecule step at another temperature, from a rate and its energy (Eyring).

    The enthalpy of the barrier is the energy less RT, and the entropy of it is what the known rate
    leaves, so the Eyring form of `barriers` runs through the known point.
    """
    for name, value in (
        ("known temperature", known_temperature),
        ("temperature", temperature),
        ("known rate", known_rate),
        ("barrier energy", energy),
    ):
        _above_zero(name, value)
    known_rate, energy = _simulation.middle(known_rate), _simulation.middle(energy)

    # Eyring: k = (kB T / h) e^(-G / RT), with G the free energy of the
    # barrier. Solve it for G at the known point.
    free = (
        -_R
        * known_temperature
        * log(known_rate * _constants.planck / (_constants.boltzmann * known_temperature))
    )

    # Split G into enthalpy and entropy, and rebuild it at the new
    # temperature.
    enthalpy = energy - _R * known_temperature
    entropy = (enthalpy - free) / known_temperature
    return _barriers.eyring_constant(enthalpy - temperature * entropy, temperature, 1)


def _near_the_known_temperature(observed, known_temperature, known_rate, energy, temperature):
    """The rates, the barrier and the temperatures are above zero, and the new temperature is
    within a fifth of the known one."""
    values = (observed, known_temperature, known_rate, energy, temperature)
    if not all(isinstance(v, Quantity) and v > 0 * v for v in values):
        return False
    return abs(temperature - known_temperature) <= known_temperature / 5


@law(
    when=_near_the_known_temperature,
    source=(
        "Eyring, J. Chem. Phys. 3:107 (1935), doi:10.1063/1.1749604, the activated "
        "complex; Wikipedia, Eyring equation, "
        "https://en.wikipedia.org/wiki/Eyring_equation, read on 2026-12-20"
    ),
    source=(
        "Eyring, J. Chem. Phys. 3:107 (1935), doi:10.1063/1.1749604, the activated "
        "complex; Wikipedia, Eyring equation, "
        "https://en.wikipedia.org/wiki/Eyring_equation, read on 2026-12-20"
    ),
)
def a_rate_carries_to_another_temperature(
    observed, known_temperature, known_rate, energy, temperature
):
    """One rate and a barrier give the rate at another temperature to a factor of two (Eyring).

    Approximate: to a factor of two, for a step that does not change its route. Why two: the five
    studies of this ring breaking in Benson's table (page 307) differ by a factor of 4.0 among
    themselves at 860 K (log k from -1.33 to -1.93), so no prediction from one of them can be
    surer than 2 each way. It was not derived from more than that. What one study predicts for the
    other four, at the middle of their ranges, is 0.7, 0.8, 1.9, and 3.7 times what they report:
    three pass, with the third only just, and the fourth (Kraus, 978 K) fails. A factor of two
    cannot always tell a barrier that is 10 percent off (1.4 to 1.9 times at these temperatures).
    Half the barrier is out by 4 to 20 times, and is refused. Bounds of the inputs are not
    carried. The range is the span of the studies (a fifth either side of the known temperature);
    further out, nothing here was compared with a measurement.
    """
    expected = _simulation.middle(carried_rate(known_temperature, known_rate, energy, temperature))
    seen = _simulation.middle(observed)

    # Within a factor of two either way.
    return expected / 2 < seen < expected * 2


@theorem
def one_flow_study_of_cyclohexene_predicts_two_others_and_misses_a_third_by_nearly_four():
    """From 860 K (Uchiyama) to 798 K (Kuchler), 753 K (Smith), 1025 K (Tsang); not 978 K (Kraus).

    Nature disagrees here with a single Arrhenius line. The prediction is 3.7 times Kraus's rate at
    978 K, and 1.9 times Tsang's. Benson says the parameters of these studies differ widely
    because of large systematic errors, and that their rates at the middle of each range agree; at
    860 K his own column of log k runs from -1.33 to -1.93, a factor of 4. Half the barrier fails
    at each temperature. The ranges are tried on both sides: 753 K and 1025 K are inside, 300 K,
    1100 K and zero are outside.
    """
    # Uchiyama's rate at 860 K, and what each study's own line gives at the
    # middle of its range.
    start = quantity("860 K")
    known = arrhenius_rate(_backward[0], _backward[1], start, _PER_SECOND)
    seen = {name: arrhenius_rate(a, e, t, _PER_SECOND) for name, (a, e, t) in _studies.items()}

    # Carry the first to each of those temperatures, with Uchiyama's barrier.
    carry = a_rate_carries_to_another_temperature
    fits = {
        name: carry(seen[name], start, known, _backward[1], t)
        for name, (_, _, t) in _studies.items()
    }

    # Half the barrier, which must fail everywhere, and temperatures outside
    # the range. A bare 1025 is no temperature, so it is outside too.
    wrong = _backward[1] / 2
    outside = (quantity("300 K"), quantity("1100 K"), quantity("0 K"), quantity("-5 K"))
    return (
        fits["Kuchler 1939, static"]
        and fits["Smith and Gordon 1961, static"]
        and fits["Tsang 1965, shock tube"]
        and not fits["Kraus et al. 1957, flow"]
        and not any(
            carry(seen[name], start, known, wrong, t) for name, (_, _, t) in _studies.items()
        )
        and not any(carry.applies(known, start, known, _backward[1], t) for t in outside)
        and carry.applies(known, start, known, _backward[1], quantity("753 K"))
        and not carry.applies(known, start, known, _backward[1], 1025)
    )


@theorem
def the_turnover_does_not_hang_on_the_study_chosen():
    """K = 1 at 1 bar from Rowley and Steiner's addition and each of the five studies of the ring.

    Uchiyama gives 859 K, the one that Benson prefers partly for its thermodynamics. The other four
    (Kuchler, Kraus, Smith, Tsang) give 861, 886, 837, and 884 K: a spread of 837 to 886 K, which
    holds the 850 K of the heats. The four are not picked for the thermodynamics, though they all
    lie close to 860 K, where the lines cross and little is carried from one temperature to another.
    """
    found = [turnover_from_rates(line) for line in _lines.values()]

    # Every line between 830 and 890 K, and the one from heats among them.
    return all(quantity("830 K") < t < quantity("890 K") for t in found) and (
        min(found)
        < _simulation.middle(turnover(addition_enthalpy(), addition_entropy(), _cooling))
        < max(found)
    )


# Forbidden in one step is not never: another route. Benson, page 269, Cyclobutane -> 2 C2H4:
# log A = 15.6, E = 62.5 kcal/mol, static, 717 K, Genaux, Kern, and Walters, J. Am. Chem. Soc. 75,
# 6196 (1953); log k = -3.45 there.
_cyclobutane = (
    measured("15.6(1)", "benson-1970"),
    measured("62.5(1) kcal/mol", "benson-1970"),
)

# The heat taken up by the splitting at 298 K, and how it grows per degree.
_splitting_heat = measured("18.7(1) kcal/mol", "benson-1970")
_splitting_cooling = measured("3.4(1) cal/mol/K", "benson-1970")


@theorem
def the_ring_of_four_splits_by_a_biradical_and_that_route_costs_sixteen_more_than_diels_alder():
    """The ring of four splits at 717 K at the measured speed; the joining by that route costs 44.

    The barrier of the splitting less its internal energy change (the enthalpy at 717 K less RT,
    for one molecule making two) is the barrier of the joining by the same route, 43.8 kcal/mol,
    against 27.5 for butadiene and ethylene (Rowley and Steiner), 16 kcal/mol less. This is not a
    measure of a one-step 2 + 2: Benson puts the splitting down to a biradical (an estimate of
    63.2 against 62.5 measured), so the route is two steps and does not make one ring of
    overlaps, and this program does not claim a barrier for a forbidden one-step reaction. What it
    shows is that where the one-step route is forbidden, the reaction that is seen goes another
    way, at a higher cost than the allowed one. The two barriers are of different pairs of
    molecules, one pair of numbers each.
    """
    # The rate of the splitting at 717 K, from its measured line.
    t = quantity("717 K")
    seen = arrhenius_rate(_cyclobutane[0], _cyclobutane[1], t, _PER_SECOND)

    # The heat of the splitting at 717 K, then the barrier back: that of the
    # splitting less the heat, and plus RT, as one molecule makes two.
    heat = _splitting_heat + _splitting_cooling * (t - _ROOM)
    joining = _cyclobutane[1] - (heat - _R * t)
    allowed = _forward[1]

    # log k = -3.45 at 717 K, as Benson gives it, and a gap of 14 to 19
    # kcal/mol between the two barriers.
    return (
        abs(log(_simulation.middle(seen) / _PER_SECOND) / log(10) + exact("3.45")) < exact("0.05")
        and agrees(joining, quantity("43.8 kcal/mol"), within=quantity("1 kcal/mol"))
        and joining - allowed > quantity("14 kcal/mol")
        and joining - allowed < quantity("19 kcal/mol")
    )


def _refuses(call, words):
    """Whether `call()` raises a ChemError that says `words`."""
    try:
        call()
    except ChemError as problem:
        return words in str(problem)
    return False


@theorem
def a_temperature_of_zero_an_odd_ring_and_a_lone_electron_are_refused():
    """Each says what to change: the temperature, the sign changes, the electrons."""
    heat, entropy = addition_enthalpy(), addition_entropy()
    zero, known = quantity("0 K"), quantity("860 K")

    # Each case, and the words its message must hold.
    return (
        _refuses(
            lambda: gibbs_change_at(zero, heat, entropy, _cooling), "temperature must be above"
        )
        and _refuses(lambda: steady(6, 5), "an even number of electrons")
        and _refuses(lambda: steady(6, 8), "at most the 6 atoms")
        and _refuses(lambda: twisted_levels(6, 2), "0 or 1 sign changes")
        and _refuses(lambda: closing(5), "even number of atoms")
        and _refuses(
            lambda: carried_rate(known, quantity("0.02 s^-1"), 0 * _forward[1], zero + known),
            "barrier energy must be above",
        )
    )
