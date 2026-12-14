"""The heat of a reaction, worked out from nuclei and electrons.

`molecules` adds up average bond energies, which fails where a bond is not average. Here each
molecule is solved on its own: its electrons dodge each other, as in `coupled_clusters`, around
nuclei that stand still. Then `dodging_pairs` says what many more orbitals add. What a reaction
gives off is what its products have less. No energy of any molecule goes in. Two other measured
things do: where the nuclei are, and how fast they swing, as even the coldest molecule swings a
little.

Heats are at absolute zero, for gases. At room temperature they differ by a few kJ/mol.

Approximate. Five reactions among the molecules listed here were compared with measured heats, in
kJ/mol. With `wide=False`, electrons have fewer orbitals to choose from (Pople's 6-31G** instead of
6-31+G(2df,p)), and that was most of the error:

                                  few orbitals   many
    CO + H2O -> CO2 + H2                    15      4
    2 CO + 2 H2 -> CH4 + CO2                22      6
    CO + 3 H2 -> CH4 + H2O                  36     10
    N2 + 3 H2 -> 2 NH3                      50      7
    CO2 + 4 H2 -> CH4 + 2 H2O               51     14

All directions are right, but trust that only of a heat that is larger than about 15. The three with
methane are compared less surely: NIST states no error for its measured heat, and the 5 assumed here
gives these differences a bound of 16 to 17.

This set was picked among 13 that were tried, for being small and close on these five. So another
program (PySCF) took five more reactions that had no say in that, by the same steps, with shapes,
swings, and heats from CCCBDB too. They make ethylene from acetylene, methane from ethylene,
formaldehyde, methane from formaldehyde, and methane and ammonia from hydrogen cyanide. They were 5,
0, 1, 10, and 6 off with many orbitals, and up to 28 with few.

The bound printed after a heat, as in -71.3 ± 0.5, does not include any of this. It covers rounding
and the measured swings only. So `<` and `agrees` settle what this model says, and not what nature
does. The energies of the electrons are estimates without any bound.

Some theorems below say how far off a heat is. Their limits were set after the results were seen. So
they keep the results from changing unnoticed, and do not predict anything.
"""

from functools import cache as _cache

from totum import *

_clusters = use("coupled_clusters")
_constants = use("constants")
_molecules = use("molecules")
_orbitals = use("molecular_orbitals")
_pairs = use("dodging_pairs")
_PER_MOLE = _orbitals.hartree * _constants.avogadro


def _along(*places):
    """Nuclei on a line, as pairs of an atom and how many angstroms along it."""
    return [(atom, (0, 0, _steps(exact(z)))) for atom, z in places]


def _steps(angstroms):
    return _orbitals.steps(angstroms * _orbitals.angstrom)


def _bent(length, degrees):
    """Water: two hydrogens at an angle."""
    half = exact(degrees) * pi / 360
    side, up = (_steps(exact(length) * f(half)) for f in (sin, cos))
    return [(O, (0, 0, 0)), (H, (side, 0, up)), (H, (-side, 0, up))]


def _pyramid(length, degrees):
    """Ammonia: three hydrogens, with the same angle between any two of them."""
    out = exact(length) * 2 * sin(exact(degrees) * pi / 360) / sqrt(3)
    up = _steps(sqrt(exact(length) ** 2 - out**2))
    far, near, side = _steps(out), _steps(out / 2), _steps(out * sqrt(3) / 2)
    hydrogens = [(far, 0, up), (-near, side, up), (-near, -side, up)]
    return [(N, (0, 0, 0)), *((H, place) for place in hydrogens)]


def _tetrahedron(length):
    """Methane: four hydrogens at every other corner of a cube."""
    side = _steps(exact(length) / sqrt(3))
    corners = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
    return [(C, (0, 0, 0)), *((H, tuple(side * x for x in corner)) for corner in corners)]


# Measured shapes, in angstroms and degrees: NIST CCCBDB, release 22, https://cccbdb.nist.gov.
_SHAPES = {
    hydrogen: _along((H, "0"), (H, "0.741")),
    nitrogen: _along((N, "0"), (N, "1.098")),
    carbon_monoxide: _along((C, "0"), (O, "1.128")),
    carbon_dioxide: _along((O, "-1.162"), (C, "0"), (O, "1.162")),
    water: _bent("0.958", "104.4776"),
    ammonia: _pyramid("1.012", "106.67"),
    methane: _tetrahedron("1.087"),
}

# How molecules swing, in waves per centimetre: NIST Chemistry WebBook, https://webbook.nist.gov.
# For two atoms, the speed of a small swing and how much wide ones lag (Huber and Herzberg, 1979).
# No error is stated for these, so 1 is assumed for the first.
_TWO_ATOMS = {
    hydrogen: ("4401.213(1000)", "121.336"),
    nitrogen: ("2358.57(100)", "14.324"),
    carbon_monoxide: ("2169.81358(100000)", "13.28831"),
}
# For more atoms, each way to swing with how many there are of it (Shimanouchi, 1972). His ratings
# A and C stand for errors of up to 1 and 6.
#
# For carbon dioxide, 1333 is not a line that anyone saw. That swing is about as fast as two bends
# at once, so the two mix (Fermi resonance) and show up at 1285 and 1388. This is a value between.
_MORE_ATOMS = {
    water: [("3657(1)", 1), ("1595(1)", 1), ("3756(1)", 1)],
    carbon_dioxide: [("1333(6)", 1), ("667(1)", 2), ("2349(1)", 1)],
    ammonia: [("3337(1)", 1), ("950(6)", 1), ("3444(1)", 2), ("1627(1)", 2)],
    methane: [("2917(1)", 1), ("1534(1)", 2), ("3019(1)", 3), ("1306(6)", 3)],
}
_WEBBOOK = "NIST Chemistry WebBook"

# Heats of formation at absolute zero, from CCCBDB too. Nothing above uses them. No error is
# stated for methane, so 5 is assumed, as in `molecules`.
_FORMATION = {
    hydrogen: quantity("0 kJ/mol"),
    nitrogen: quantity("0 kJ/mol"),
    carbon_monoxide: measured("-113.811(170) kJ/mol", "NIST CCCBDB"),
    carbon_dioxide: measured("-393.145(130) kJ/mol", "NIST CCCBDB"),
    water: measured("-238.902(29) kJ/mol", "NIST CCCBDB"),
    ammonia: measured("-38.946(350) kJ/mol", "NIST CCCBDB"),
    methane: measured("-66.6(50) kJ/mol", "NIST CCCBDB"),
}


def _known(species):
    """The same species, if its shape is listed. This comes before any work on electrons."""
    if species not in _SHAPES:
        known = ", ".join(map(str, _SHAPES))
        raise ChemError(f"the shape of {species} is not listed here, only those of {known}")
    return species


@_cache
def _solved(species, wide, /):
    shape = _SHAPES[_known(species)]
    if wide:
        return _orbitals.Molecule(shape, wide=True)
    return _orbitals.Molecule(shape, rich=True, leaning=True)


def still(species, dodging=True, wide=True):
    """The energy of a molecule whose nuclei stand still, in hartrees.

    Without `dodging`, electrons feel each other only on average. Without `wide`, they have few
    orbitals. With both, how they dodge is worked out with care in the few orbitals, and what the
    many add to that for one pair of electrons at a time.
    """
    return _still(species, dodging, wide)


@_cache
def _still(species, dodging, wide, /):
    if not dodging:
        return _solved(species, wide).energy
    few = _solved(species, False)
    careful = _clusters.Clusters(few, close=exact("1e-4"))
    if not wide:
        return _clusters.estimate(careful)
    return _pairs.with_more_orbitals(careful, few, _solved(species, True))


def swinging(species):
    """What the swings of the coldest molecule add, per mole: half a quantum for each.

    For more than two atoms the measured speeds are of whole jumps, which are a little slower. For
    H2 that would leave out 4%. If it were as much for the others, ammonia would lack 3 to 4 kJ/mol,
    and the heat of making two of it 7. The bound does not include this.
    """
    if _known(species) in _TWO_ATOMS:
        small, lag = _TWO_ATOMS[species]
        waves = measured(small, _WEBBOOK) / 2 - exact(lag) / 4
    else:
        waves = sum(n * measured(speed, _WEBBOOK) for speed, n in _MORE_ATOMS[species]) / 2
    quantum = _constants.planck * _constants.speed_of_light * quantity("100 m^-1")
    return waves * quantum * _constants.avogadro


def _change(r, worth):
    """The worth of all products less that of all reactants."""
    sides = reaction(r)
    for species in [*sides.reactants.amounts, *sides.products.amounts]:
        _known(species)
    return sum(n * worth(s) for s, n in sides.products.amounts.items()) - sum(
        n * worth(s) for s, n in sides.reactants.amounts.items()
    )


def heat_for_still_nuclei(r, dodging=True, wide=True):
    """The heat of a reaction if nuclei did not swing: electrons alone, with no measured energy.

    Its bound covers rounding only. The true heat was 4 to 14 kJ/mol away in five reactions.
    """
    return _change(r, lambda species: still(species, dodging, wide)) * _PER_MOLE


def heat(r, dodging=True, wide=True):
    """The heat of a reaction between gases at absolute zero. It is negative if given off.

    Its bound covers rounding and the measured swings only. The true heat was 4 to 14 kJ/mol away
    in five reactions, so do not trust the direction of a smaller heat.

    A large molecule takes long: carbon dioxide about two minutes, and the others up to half of one.
    """
    return heat_for_still_nuclei(r, dodging, wide) + _change(r, swinging)


def measured_heat(r):
    """The same from measured heats of formation, to compare with."""
    return _change(r, lambda species: _FORMATION[_known(species)])


_make_ammonia = nitrogen + 3 * hydrogen >> 2 * ammonia


@theorem
def few_orbitals_miss_most_of_the_heat_of_ammonia():
    """Measured, it is 78 kJ/mol. With few orbitals, between 45 and 55 of them are missing.

    Ammonia has a lone pair that reaches far out, where those orbitals do not. Electrons that do not
    even dodge come closer there. They leave out more physics, so that is luck.
    """
    seen = measured_heat(_make_ammonia)
    missing = heat(_make_ammonia, wide=False) - seen
    rough = heat(_make_ammonia, dodging=False, wide=False) - seen
    return quantity("45 kJ/mol") < missing < quantity("55 kJ/mol") and abs(rough) < missing / 2


@theorem
def many_orbitals_find_it():
    """Then 6.8 kJ/mol are missing, with a bound of 2.6, so it is less than 10.

    The bound is three times the stated errors of the measured heat and swings. The limit of 10 was
    set after this was seen.
    """
    missing = heat(_make_ammonia) - measured_heat(_make_ammonia)
    return abs(missing) < quantity("10 kJ/mol")


@theorem
def swings_hold_ammonia_back():
    """Ammonia has more bonds that swing. That takes back 81 of the 152 kJ/mol that the
    electrons give, and 71 are left. The swings may be up to about 7 too low (see `swinging`).
    """
    lost = heat(_make_ammonia) - heat_for_still_nuclei(_make_ammonia)
    return quantity("79 kJ/mol") < lost < quantity("82 kJ/mol")


@theorem
def hydrogen_must_lean():
    """Without p functions on hydrogen, H2 is 35 kJ/mol higher, and reactions with it are off."""
    plain = _orbitals.Molecule(_SHAPES[hydrogen], rich=True)
    raised = (_clusters.Clusters(plain, inner=0).energy - still(hydrogen, wide=False)) * _PER_MOLE
    return abs(raised - quantity("35 kJ/mol")) < quantity("1 kJ/mol")


@theorem
def only_balanced_reactions_of_known_shapes():
    """Benzene is not listed, and hydrogen alone does not make ammonia."""
    for wrong in (3 * acetylene >> 1 * benzene, nitrogen + hydrogen >> 1 * ammonia):
        try:
            heat(wrong)
        except ChemError:
            continue
        return False
    return True
