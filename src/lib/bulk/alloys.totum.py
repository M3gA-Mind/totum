"""Two metals melted together: why some mix in every proportion, why some do not, and what the
melting
lines look like.

Three models, from the simplest up, each held against numbers that were read from a source:

- The regular solution. Mixing two kinds of atoms gains the entropy of the ideal mix, R T [x ln x +
  (1 - x) ln(1 - x)] per mole, and costs (or gains) a heat of mixing Omega x (1 - x), where Omega is
  one number. If Omega is above zero, unlike atoms are not liked, and below T_c = Omega / 2 R the
  mix
  splits in two. The gap opens as a theorem for every Omega and T, the spinodal and the binodal
  (the common tangent) follow from it, and the lever rule is proved from the balance of mass.
- The ideal lens. If both liquid and solid are ideal solutions and two metals mix in every
  proportion (copper and nickel), the melting lines follow from the two melting points and heats of
  fusion alone. If the solids do not mix at all (bismuth and cadmium), each metal's freezing point
  falls as the other is added, and the two lines meet at a eutectic.
- Hume-Rothery's rule of size: metals mix in every proportion in the solid only if their atoms
  differ in radius by at most 15%. It is an empirical rule, necessary and not sufficient.

Where the program disagrees with nature, it says so in a theorem: the ideal lens is narrower than
the melting ranges of copper-nickel alloys, the ideal eutectic of bismuth and cadmium is 11 K colder
than the assessed one, and the same model puts the eutectic of lead and tin 100 K too low, because
tin dissolves in solid lead. Mean field puts the critical temperature of the gap 1.76 times too high
for a square lattice, which `lined_up_spins` holds against Onsager's exact value.

Everything is in `x`, the share of the second kind of atom, which is an exact fraction, and in
`tau = R T / Omega`, which is a number without a unit.
"""

# `comb(n, k)` counts the ways to choose k places out of n.
from math import comb as _comb

from totum.numbers.units import middle

use("sources")

_constants = use("constants")
_errors = use("errors")
_phases = use("phases")
_spins = use("lined_up_spins")
_thermodynamics = use("thermodynamics")

_R = _constants.gas_constant

# Where the numbers below come from.
_WIKI = "the infobox of the element's page on en.wikipedia.org"
_ASSESSED = "Chakrabarti, Laughlin, Chen and Chang (1991), as given by himikatus.ru, Cu-Ni"


def _metal(melts, heat):
    """A metal's melting point at one atmosphere and its heat of fusion per mole."""
    return thing("metal", melts=quantity(melts), fusion_heat=heat)


# Melting points: Cu and Ni are 1084.87 and 1455 degrees Celsius of the assessed copper-nickel
# diagram
# (_ASSESSED), Ni agreeing with the 1728 K of _WIKI; Bi, Cd, and Sn are of _WIKI; Pb is the one of
# `phases`. They are taken as exact: no source says how far they are off, and a tenth of a kelvin
# changes no answer below by a tenth of a kelvin.
#
# The heat of fusion is the middle of three handbook values, with a bound that reaches both ends
# (the
# bracket is a third of the bound): that is the spread of the sources, and no measurement's own
# error. Copper is 12.93, 13.26, 13.1; nickel 17.04, 17.48, 17.2; lead 4.782, 4.77, 4.77; tin 7.173,
# 7.03, 7.0; bismuth 11.145, 11.30, 10.9; cadmium 6.21, 6.19, 6.3 kJ/mol.
METALS = {
    "Cu": _metal("1358.02 K", measured("13.10(6) kJ/mol", "wikipedia-heats-of-fusion")),
    "Ni": _metal("1728.15 K", measured("17.26(8) kJ/mol", "wikipedia-heats-of-fusion")),
    "Pb": thing(
        "metal",
        melts=_phases.points(molecule(Pb)).melts,
        fusion_heat=measured("4.776(4) kJ/mol", "wikipedia-heats-of-fusion"),
    ),
    "Sn": _metal("505.08 K", measured("7.09(3) kJ/mol", "wikipedia-heats-of-fusion")),
    "Bi": _metal("544.7 K", measured("11.10(7) kJ/mol", "wikipedia-heats-of-fusion")),
    "Cd": _metal("594.22 K", measured("6.25(4) kJ/mol", "wikipedia-heats-of-fusion")),
}

# Molar masses in g/mol, for turning a share of mass into a share of atoms.
_ATOMS = {
    "Cu": molecule(Cu),
    "Ni": molecule(Ni),
    "Pb": molecule(Pb),
    "Sn": molecule(Sn),
    "Bi": molecule(Bi),
    "Cd": molecule(Cd),
}


def _metal_of(symbol):
    """The listed metal with this symbol, or an error that says which are listed."""
    if symbol not in METALS:
        raise ChemError(f"{symbol} is not listed: use one of {', '.join(METALS)}")
    return METALS[symbol]


def atoms_per_mass(mass_share, first, second):
    """The share of atoms of the second metal in an alloy that is this share of it by mass."""
    if not 0 <= mass_share <= 1:
        raise ChemError(f"the share by mass must be from 0 to 1: it is {mass_share}")
    _metal_of(first), _metal_of(second)
    moles = mass_share / mass(_ATOMS[second])
    return moles / (moles + (1 - mass_share) / mass(_ATOMS[first]))


# --- The regular solution ---------------------------------------------------------------------


def _share_in_range(x):
    """Refuse a share of atoms that is not from 0 to 1."""
    if not 0 <= x <= 1:
        raise ChemError(f"the share x of the second kind of atom must be from 0 to 1: it is {x}")


def _above_zero(**numbers):
    """Refuse a number that is not above zero, and say which."""
    for name, number in numbers.items():
        if not number > 0 * number:
            raise ChemError(f"{name} must be above zero: it is {number}")


def _x_ln_x(x):
    """x ln x, which is 0 at x = 0."""
    return 0 if x == 0 else x * log(x)


def mixing_energy(x, omega, temperature):
    """The Gibbs energy of mixing per mole of atoms of a regular solution.

    It is Omega x (1 - x) + R T [x ln x + (1 - x) ln(1 - x)]: the heat of mixing, less T times the
    entropy of the ideal mix. `x` is from 0 to 1, and T is above zero. Omega may have either sign.
    """
    _share_in_range(x)
    _above_zero(temperature=temperature)
    return omega * x * (1 - x) + _R * temperature * (_x_ln_x(x) + _x_ln_x(1 - x))


def critical_temperature(omega):
    """The temperature below which a regular solution splits in two: Omega / (2 R).

    It needs Omega above zero, since for Omega at most zero unlike atoms are liked, or no worse
    than like ones, and nothing splits.
    """
    _above_zero(omega=omega)
    return omega / (2 * _R)


def _tau(omega, temperature):
    """R T / Omega, the temperature in units of the heat of mixing, for Omega above zero."""
    _above_zero(omega=omega, temperature=temperature)
    return _R * temperature / omega


def has_a_gap(omega, temperature):
    """Whether the regular solution splits in two somewhere: it does if T is below Omega / 2 R."""
    return 2 * _tau(omega, temperature) < 1


def spinodal(omega, temperature):
    """The two compositions between which a regular solution is unstable: x (1 - x) = tau / 2.

    These are (1 - sqrt(1 - 2 tau)) / 2 and (1 + sqrt(1 - 2 tau)) / 2, where the curvature of the
    mixing energy is zero. A mix between them falls apart at once. It is an error at or above
    the critical temperature, where the curvature is above zero everywhere.
    """
    tau = _tau(omega, temperature)
    if not 2 * tau < 1:
        raise ChemError(
            f"there is no spinodal at or above the critical temperature "
            f"{critical_temperature(omega)}: "
            f"the temperature is {temperature}"
        )
    root = sqrt(1 - 2 * tau)
    return (1 - root) / 2, (1 + root) / 2


def _binodal_tau(x):
    """R T / Omega on the binodal at a share x below one half: (1 - 2 x) / ln((1 - x) / x)."""
    return (1 - 2 * x) / log((1 - x) / x)


def binodal(omega, temperature):
    """The two compositions that the mix splits into: the common tangent of the mixing energy.

    The mixing energy is the same for x and 1 - x, so the tangent that touches both is flat, and
    its places are where the slope Omega (1 - 2 x) + R T ln(x / (1 - x)) is zero. That is
    R T / Omega = (1 - 2 x) / ln((1 - x) / x), which rises from 0 to 1/2 as x goes from 0 to 1/2, so
    the lower edge is found by halving an interval 40 times. It is returned as the two ends of an
    interval that holds the edge, `(low, high)`, a width of 2^-40 or less; the other phase is 1
    less that. The ends are checked against the equation before they are returned. It needs the
    temperature below the critical one, and above Omega / (2 R * 14), where the edge is so near an
    end that 40 halvings do not resolve it.
    """
    tau = _tau(omega, temperature)
    if not 2 * tau < 1:
        raise ChemError(
            f"there is no binodal at or above the critical temperature "
            f"{critical_temperature(omega)}: "
            f"the temperature is {temperature}"
        )
    if not 28 * tau > 1:
        raise ChemError(
            f"the temperature {temperature} is below 1/14 of the critical one: the edge is too "
            "near an end to find in 40 halvings"
        )
    low, high = exact(0), exact(1) / 2
    for _ in range(40):
        halfway = (low + high) / 2
        if _binodal_tau(halfway) < tau:
            low = halfway
        else:
            high = halfway

    # Do not trust the search: the two ends must be on each side of the answer.
    if not (low > 0 and _binodal_tau(low) < tau < _binodal_tau(high)):
        raise ChemError("the interval that was found does not hold the edge of the gap")
    return low, high


def lever_fraction(overall, first, second):
    """The share of the first phase, from the mass balance: (x2 - x0) / (x2 - x1).

    The overall composition `overall` lies between the compositions of the two phases, `first`
    below `second`, since an alloy cannot hold more of a metal than its richest phase does.
    """
    if not first < overall < second:
        raise ChemError(
            f"the overall composition {overall} must lie between those of the phases: "
            f"{first} and {second}"
        )
    return (second - overall) / (second - first)


def _between_the_phases(fraction, overall, first, second):
    """The overall composition lies strictly between those of the two phases, the first below."""
    return first < overall < second


@law(
    when=_between_the_phases,
    source="Wikipedia, Lever rule, https://en.wikipedia.org/wiki/Lever_rule",
)
def lever_rule(fraction, overall, first, second):
    """The share of the first phase is the far arm of the lever over the whole: (x2 - x0) / (x2 -
    x1).

    It is a consequence of mass balance, proved in `the_lever_rule_is_the_balance_of_mass`.
    """
    return agrees(fraction, lever_fraction(overall, first, second))


def _has_energy_and_temperature(opens, omega, temperature):
    """The heat of mixing and the temperature are above zero."""
    return omega > 0 * omega and temperature > 0 * temperature


@law(when=_has_energy_and_temperature)
def miscibility_gap(opens: bool, omega, temperature):
    """A regular solution splits in two exactly when T is below Omega / (2 R).

    The curvature of the mixing energy is R T / (x (1 - x)) - 2 Omega, and x (1 - x) is at most 1/4.
    """
    return opens == (temperature < critical_temperature(omega))


# --- Counting atoms on a lattice, which the regular solution replaces -------------------------


def _counts_on_a_square_sheet():
    """For each number of B atoms on a 4 by 4 sheet that wraps around, how many arrangements have
    each number of unlike neighbours: `counts[n][m]`.
    """
    width, height = 4, 4
    spins = width * height
    full = (1 << spins) - 1
    last = sum(1 << (row * width + width - 1) for row in range(height))
    counts = [{} for _ in range(spins + 1)]
    for state in range(1 << spins):
        # Line each atom up with the one below it and the one to its right, wrapping around,
        # and count the unlike pairs. Each atom has two such pairs: 32 in all.
        down = ((state >> width) | (state << (spins - width))) & full
        right = ((state >> 1) & ~last) | ((state << (width - 1)) & last)
        unlike = (state ^ down).bit_count() + (state ^ right).bit_count()
        mine = counts[state.bit_count()]
        mine[unlike] = mine.get(unlike, 0) + 1
    return counts


_SHEET = _counts_on_a_square_sheet()


def _counted_excess(x, u):
    """Go through all 65,536 ways to place A and B atoms on a 4 by 4 sheet that wraps around.

    An unlike pair of neighbours costs w, and u = e^(-w/kT). With n B atoms, the free energy of
    the sheet, over kT per atom, less that of placing them with no energy at all (ln of the
    count of places), is minus the log of the average of u to the number of unlike pairs, over
    16. The share x is n / 16, and each atom has 4 neighbours.
    """
    n = int(x * 16)
    total = sum(count * u**unlike for unlike, count in _SHEET[n].items())
    return -log(total / _comb(16, n)) / 16


def _on_the_sheet_above_its_own_critical_point(x, u):
    """The share is a multiple of 1/16 above 0 and below 1, and u is from 61/100 to 99/100: kT
    is at least 1.01 times zw/2, the critical temperature that the formula itself gives.
    """
    return 0 < x < 1 and 16 * x == int(16 * x) and exact("61/100") <= u <= exact("99/100")


@reduction(
    of=_counted_excess,
    tried=[
        (exact("1/2"), exact("7/10")),
        (exact("1/2"), exact("61/100")),
        (exact("1/4"), exact("4/5")),
        (exact("1/16"), exact("61/100")),
        (exact("3/8"), exact("99/100")),
        (exact("15/16"), exact("9/10")),
    ],
    within=exact("1/10"),
    when=_on_the_sheet_above_its_own_critical_point,
)
def lattice_excess(x, u):
    """The energy of mixing per atom, over kT, of a regular solution with 4 neighbours: Omega x (1 -
    x) / R T.

    With z = 4 neighbours and w the cost of an unlike pair, Omega is z times w a mole of pairs,
    so Omega / R T = -4 ln u, and the formula is -4 x (1 - x) ln u.

    Approximate: at most 1/16 off, in the cases tried and in a scan of 15 shares and 39 values of
    u, and always on the side of too little. That is the size of a sheet of 16 atoms: one B atom
    among 15 has 4 unlike pairs, 15/16 of what the formula says, and no other share does worse.
    Below
    the range the formula goes on falling short: 11% at x = 1/2 and u = 0.4, and mean field
    finds a gap at kT = zw/2 where the sheet orders at 1.13 w (see the theorems).
    """
    _share_in_range(x)
    return -4 * x * (1 - x) * log(u)


# --- The ideal lens: two metals that mix in every proportion ----------------------------------


def _gibbs_of_melting(heat, melts, temperature):
    """The Gibbs energy of melting a mole: the heat of fusion less T times the heat over the melting
    point.

    This is `thermodynamics.gibbs_change(heat, T, heat / melts)`, written as heat (1 - T / melts) so
    that a bound on the heat is counted once, and not once for each time it appears.
    """
    return heat * (1 - temperature / melts)


def _lens_at(low_melts, low_heat, high_melts, high_heat, temperature):
    """The compositions of liquid and solid, as shares of the higher melting metal, at T.

    The Gibbs energy of melting a metal is its heat of fusion less T times the entropy of fusion
    (`thermodynamics`), which is zero at the melting point. A metal is in balance between the two
    phases when the Gibbs energy of melting it equals R T times the log of the ratio of its shares
    in liquid and solid. That gives (1 - x_liquid) / (1 - x_solid) = k_low and x_liquid / x_solid =
    k_high,
    with k = e^(-Gibbs energy of melting / R T), and solving the two: the solid is
    (k_low - 1) / (k_low - k_high) and the liquid is k_high times that.
    """
    low_melting = _gibbs_of_melting(low_heat, low_melts, temperature)
    high_melting = _gibbs_of_melting(high_heat, high_melts, temperature)
    k_low = exp(-low_melting / (_R * temperature))
    k_high = exp(-high_melting / (_R * temperature))
    solid = (k_low - 1) / (k_low - k_high)
    return k_high * solid, solid


def _pair_in_order(low, high):
    """Look up two metals and refuse them unless the first melts at a lower temperature."""
    one, other = _metal_of(low), _metal_of(high)
    if not one.melts < other.melts:
        raise ChemError(f"{low} must melt at a lower temperature than {high}")
    return one, other


def ideal_lens(low, high, temperature):
    """The shares of the second metal in the liquid and in the solid, `(liquid, solid)`, at T.

    Both phases are ideal solutions, and the two metals mix in every proportion. `low` melts at a
    lower temperature than `high`, and T is between their melting points: above the lower the
    liquid is the richer in the first, and below the higher the solid holds more of the second.
    The solid is always the richer in the higher-melting metal. Outside the melting points there
    is no lens, and it is an error.
    """
    one, other = _pair_in_order(low, high)
    if not one.melts < temperature < other.melts:
        raise ChemError(
            f"the lens is between the melting points {one.melts} and {other.melts}: "
            f"the temperature is {temperature}"
        )
    return _lens_at(one.melts, one.fusion_heat, other.melts, other.fusion_heat, temperature)


def _between_the_melting_points(liquid, solid, low, high, temperature):
    """The metals are listed, the first melts lower, and T is between their melting points."""
    if low not in METALS or high not in METALS:
        return False
    one, other = METALS[low], METALS[high]
    return one.melts < other.melts and one.melts < temperature < other.melts


@law(when=_between_the_melting_points)
def on_the_ideal_lens(liquid, solid, low, high, temperature):
    """A liquid and a solid of these shares are in balance at T, if both are ideal solutions."""
    found = ideal_lens(low, high, temperature)
    return agrees(liquid, found[0]) and agrees(solid, found[1])


def _bracket_of_temperature(low, high, which, share):
    """The temperature at which the liquid (which = 0) or the solid (which = 1) has this share.

    Each rises with temperature, so the temperature is found by halving the interval between the
    two melting points 40 times, with the heats of fusion at the middle of their bounds. The
    ends of the bracket are returned. The bounds of the heats are not carried through.
    """
    one, other = _pair_in_order(low, high)
    if not 0 < share < 1:
        raise ChemError(f"the share must be above 0 and below 1: it is {share}")
    heats = middle(one.fusion_heat), middle(other.fusion_heat)
    bottom, top = one.melts, other.melts
    for _ in range(40):
        halfway = (bottom + top) / 2
        found = _lens_at(one.melts, heats[0], other.melts, heats[1], halfway)[which]
        if found < share:
            bottom = halfway
        else:
            top = halfway
    return bottom, top


def liquidus_temperature(low, high, share):
    """The temperature below which an alloy with this share of the second metal begins to freeze.

    Returned as `(low, high)`, the ends of a bracket 2^-40 of the gap between the melting points
    wide.
    """
    return _bracket_of_temperature(low, high, 0, share)


def solidus_temperature(low, high, share):
    """The temperature below which an alloy with this share of the second metal is all solid.

    Returned as `(low, high)`, the ends of a bracket 2^-40 of the gap between the melting points
    wide.
    """
    return _bracket_of_temperature(low, high, 1, share)


# --- The simple eutectic: two metals whose solids do not mix -----------------------------------


def _eutectic_at(a_melts, a_heat, b_melts, b_heat):
    """The share of B and the temperature where the two freezing lines meet, for heats that are
    exact.

    Pure A freezes out of an ideal liquid where its share is 1 - x and
    1 / T = 1 / T_A - (R / heat_A) ln(1 - x), and pure B where 1 / T = 1 / T_B - (R / heat_B) ln x.
    The first is lower as x grows and the second higher. The two meet where their difference in
    1 / T is zero, found by halving 40 times. The ends of the bracket of x, and the temperature of
    the first line at each, are returned.
    """
    low, high = exact(0), exact(1)
    for _ in range(40):
        halfway = (low + high) / 2
        apart = (1 / a_melts - _R * log(1 - halfway) / a_heat) - (
            1 / b_melts - _R * log(halfway) / b_heat
        )
        if apart > 0 * apart:
            high = halfway
        else:
            low = halfway

    def freezing_of_a(x):
        return 1 / (1 / a_melts - _R * log(1 - x) / a_heat)

    return (low, high), (freezing_of_a(high), freezing_of_a(low))


def eutectic(first, second):
    """The share of the second metal and the temperature of the eutectic, `(share, temperature)`.

    The liquid is an ideal solution and the two solids are pure. Each freezing line is the lowering
    of a freezing point, ln(1 - x) = -(heat / R) (1/T - 1/T_melt) for the first metal and ln x for
    the second. The answer rests on the two heats of fusion, each of which can be at either end of
    its bound, and the answer moves one way for each, so it is found for the four ends and the
    bound reaches them all. The melting points are taken as exact, and the 40 halvings add less than
    1e-6 K.
    """
    one, other = _metal_of(first), _metal_of(second)
    shares, temperatures = [], []
    for first_end in (-1, 1):
        for second_end in (-1, 1):
            heats = [
                middle(one.fusion_heat) * (1 + end * one.fusion_heat.error / one.fusion_heat.value)
                for end in (first_end,)
            ] + [
                middle(other.fusion_heat)
                * (1 + end * other.fusion_heat.error / other.fusion_heat.value)
                for end in (second_end,)
            ]
            bracket, temperature = _eutectic_at(one.melts, heats[0], other.melts, heats[1])
            shares += list(bracket)
            temperatures += list(temperature)
    return _within(shares), _within(temperatures)


def _within(numbers):
    """A number whose bound reaches from the least to the greatest of these."""
    least, greatest = min(numbers), max(numbers)
    return _errors.bound((least + greatest) / 2, (greatest - least) / 6)


# --- Hume-Rothery's rule of size -----------------------------------------------------------------

# Metallic radii of 12-coordinate atoms in picometres, from Greenwood and Earnshaw, Chemistry of the
# Elements (1997), as printed in "Atomic radii of the elements (data page)", en.wikipedia.org. They
# are whole picometres as the page gives them. The empirical radii of Slater (1964) on the same page
# are not used: they put silver and gold 18% apart (160 and 135 pm), though the two mix in every
# proportion, so they are too coarse for a rule with a margin of 15%.
RADII = {
    "Cu": quantity("128 pm"),
    "Ni": quantity("124 pm"),
    "Ag": quantity("144 pm"),
    "Au": quantity("144 pm"),
    "Cd": quantity("151 pm"),
}

# Which pairs form a solid solution in every proportion at some temperature, from the assessed
# phase diagrams of himikatus.ru (Bull. Alloy Phase Diagrams, 1983-1988, as quoted there), and the
# largest solubilities of the others. The two ends of Ag-Cu are from NIST's calculated eutectic,
# https://www.metallurgy.nist.gov/phase/solder/agcu.html, in mass percent and here in atoms.
SOLID_SOLUTIONS = {
    ("Cu", "Ni"): (
        True,
        "the (Cu,Ni) phase is one solid solution above 354.5 C (Chakrabarti and others 1991)",
    ),
    ("Ag", "Au"): (True, "a continuous fcc solid solution (Okamoto and Massalski 1983)"),
    ("Au", "Cu"): (
        True,
        "a continuous solid solution below the solidus (Okamoto and others 1987)",
    ),
    ("Ag", "Cu"): (
        False,
        "a eutectic at 779.1 C: (Ag) holds 8.27% Cu by mass and (Cu) 7.47% Ag (NIST, calculated)",
    ),
    ("Ag", "Ni"): (
        False,
        "Ni in (Ag) up to about 15 at.% and Ag in (Ni) about 1 at.% "
        "(Ricci-Bitti and Dixmier 1969, Hansen)",
    ),
    ("Cd", "Cu"): (
        False,
        "Cd in (Cu) 2.56 at.% at 650 C and Cu in (Cd) 0.12 at.% at 300 C "
        "(Subramanian and Laughlin 1988)",
    ),
}


def size_difference(solvent, solute):
    """How far the solute's radius is from the solvent's, as a share of the solvent's."""
    if solvent not in RADII or solute not in RADII:
        raise ChemError(f"radii are listed for {', '.join(RADII)}: not for {solvent} and {solute}")
    return abs(RADII[solute] - RADII[solvent]) / RADII[solvent]


def fits_the_size_rule(first, second):
    """Whether each could take the other's place: the radii differ by at most 15% of the smaller.

    That is the larger share, with the smaller atom as the solvent, so each metal may be the
    solvent.
    """
    return max(size_difference(first, second), size_difference(second, first)) <= exact("3/20")


def _both_have_radii(first, second, mix_completely):
    """Radii are listed for both metals."""
    return first in RADII and second in RADII


@law(
    when=_both_have_radii,
    source="Wikipedia, Hume-Rothery rules, https://en.wikipedia.org/wiki/Hume-Rothery_rules",
)
def hume_rothery_size(first, second, mix_completely: bool):
    """Metals that mix in every proportion in the solid have radii within 15% of each other.

    Empirical, and one way: it says nothing of metals that fit, since they may still form
    compounds or hold only a little of each other. The 15% is of the smaller radius.
    """
    return fits_the_size_rule(first, second) or not mix_completely


def raises_chem_error(call):
    """Whether `call()` is refused with a `ChemError`."""
    try:
        call()
    except ChemError:
        return True
    return False


# --- Theorems --------------------------------------------------------------------------------


@theorem
def the_mixing_energy_has_the_slope_and_curvature_the_model_gives():
    """Its slope is Omega (1 - 2 x) + R T ln(x / (1 - x)), and its curvature R T / (x (1 - x)) - 2
    Omega.

    The entropy of mixing is the logs, and x ln x has slope ln x + 1, which cancels in the sum.
    Shown for every Omega, T and x between 0 and 1.
    """
    x = unknown("x", above=0)
    omega, t = unknown("omega", "J/mol"), unknown("t", "K", above=0)
    with given(x < 1):
        g = omega * x * (1 - x) + _R * t * (x * log(x) + (1 - x) * log(1 - x))
        slope = omega * (1 - 2 * x) + _R * t * (log(x) - log(1 - x))

        # The curvature times x (1 - x), which is above zero, so that no division is needed.
        return show(change(g, [(x, 1)]) == slope) and show(
            change(slope, [(x, 1)]) * (x * (1 - x)) == _R * t - 2 * omega * x * (1 - x)
        )


@theorem
def above_the_critical_temperature_no_mix_falls_apart():
    """If 2 R T is above Omega, the curvature is above zero for every x: the mix is stable.

    Since x (1 - x) is at most 1/4, 2 Omega x (1 - x) is at most Omega / 2, which is under R T.
    """
    x = unknown("x", above=0)
    omega, t = unknown("omega", "J/mol", above=0), unknown("t", "K", above=0)
    with given(x < 1, 2 * _R * t > omega):
        return show(_R * t - 2 * omega * x * (1 - x) > 0, using=[omega * (2 * x - 1) ** 2 >= 0])


@theorem
def below_the_critical_temperature_the_middle_is_unstable():
    """If 2 R T is below Omega, the curvature at x = 1/2 is below zero, so the mix splits.

    At x = 1/2 the curvature times x (1 - x) is R T - Omega / 2. This is the other half of the
    gap: with the theorem above, the critical temperature is exactly Omega / 2 R.
    """
    omega, t = unknown("omega", "J/mol", above=0), unknown("t", "K", above=0)
    half = exact("1/2")
    with given(2 * _R * t < omega):
        return show(_R * t - 2 * omega * half * (1 - half) < 0)


@theorem
def the_gap_opens_at_omega_over_two_r_and_the_law_refuses_a_wrong_answer():
    """A solution with Omega = 12 kJ/mol has T_c = 721.6 K, and splits at 700 K but not at 750 K."""
    omega = quantity("12 kJ/mol")
    critical = critical_temperature(omega)
    return (
        abs(critical - quantity("721.6 K")) < quantity("0.1 K")
        and miscibility_gap(True, omega, quantity("700 K"))
        and miscibility_gap(False, omega, quantity("750 K"))
        and not miscibility_gap(False, omega, quantity("700 K"))
        and has_a_gap(omega, quantity("700 K"))
        and not has_a_gap(omega, quantity("750 K"))
        and not miscibility_gap.applies(True, quantity("-1 kJ/mol"), quantity("300 K"))
    )


@theorem
def the_spinodal_is_where_the_curvature_vanishes():
    """It is (1 - s) / 2 with s = sqrt(1 - 2 tau): there x (1 - x) = tau / 2, for every tau.

    Between its two ends the curvature is below zero, and it comes together at x = 1/2 as T
    reaches T_c.
    """
    tau, s = unknown("tau", above=0), unknown("s", above=0)
    with given(s * s == 1 - 2 * tau):
        proved = show(((1 - s) / 2) * (1 - (1 - s) / 2) == tau / 2)
    omega = quantity("12 kJ/mol")
    cold, nearly = quantity("600 K"), critical_temperature(omega) * exact("0.9999")
    low, high = spinodal(omega, cold)
    near_low, near_high = spinodal(omega, nearly)
    return (
        proved
        and agrees(low + high, 1)
        and agrees(low * (1 - low), _R * cold / omega / 2)
        and 0 < low < exact("1/2") < high < 1
        and exact("0.49") < near_low < near_high < exact("0.51")
        and raises_chem_error(lambda: spinodal(omega, critical_temperature(omega) * 2))
    )


@theorem
def the_binodal_is_the_flat_common_tangent_of_a_mixing_energy_that_is_symmetric():
    """The mixing energy is the same at x and at 1 - x, and its slope there is the opposite.

    So a line that touches both is flat, and the compositions that the mix splits into are the
    two where the slope is zero. Shown for every Omega, T, and x.
    """
    x = unknown("x", above=0)
    omega, t = unknown("omega", "J/mol"), unknown("t", "K", above=0)
    with given(x < 1):

        def g(y):
            return omega * y * (1 - y) + _R * t * (y * log(y) + (1 - y) * log(1 - y))

        def slope(y):
            return omega * (1 - 2 * y) + _R * t * (log(y) - log(1 - y))

        return show(g(1 - x) == g(x)) and show(slope(1 - x) == -slope(x))


@theorem
def the_binodal_lies_outside_the_spinodal_and_has_zero_slope():
    """At 0.8 of T_c the edge is 0.145, and it is a root of the slope, to the width of its bracket.

    The binodal composition is further from 1/2 than the spinodal (a mix between them can
    stand a little, but only until it is disturbed enough), the mixing energy of the split mix is
    below that of the unsplit one, and the two ends of the bracket are 2^-40 apart.
    """
    omega = quantity("12 kJ/mol")
    temperature = critical_temperature(omega) * exact("0.8")
    low, high = binodal(omega, temperature)
    edge = (low + high) / 2
    spin = spinodal(omega, temperature)[0]
    tilt = omega * (1 - 2 * edge) + _R * temperature * (log(edge) - log(1 - edge))
    return (
        high - low <= exact(1) / 2**39
        and low < spin
        and abs(tilt) < quantity("1e-6 J/mol")
        and mixing_energy(edge, omega, temperature)
        < mixing_energy(exact("1/2"), omega, temperature)
        and exact("0.14") < edge < exact("0.15")
    )


@theorem
def the_gap_closes_as_the_temperature_comes_to_tc():
    """The two compositions come together at 1/2 as T rises to T_c, and the width goes as 1 - T /
    T_c."""
    omega = quantity("12 kJ/mol")
    critical = critical_temperature(omega)
    widths = []
    for share in ("0.5", "0.9", "0.99"):
        low, high = binodal(omega, critical * exact(share))
        widths.append(1 - 2 * (low + high) / 2)
    return (
        widths[0] > widths[1] > widths[2] > 0
        and widths[2] < exact("0.2")
        and not (raises_chem_error(lambda: binodal(omega, critical * exact("0.99"))))
        and raises_chem_error(lambda: binodal(omega, critical))
    )


@theorem
def the_lever_rule_is_the_balance_of_mass():
    """If two phases have shares x1 and x2 of B, and make up f1 and f2 of the mass, f1 x1 + f2 x2 is
    x0.

    With f1 + f2 = 1, f1 is (x2 - x0) / (x2 - x1) and f2 is (x0 - x1) / (x2 - x1), for every case.
    It is the rule that an alloy of overall composition x0 holds the share that the far arm of the
    lever gives to each phase.
    """
    f1, f2, x1, x2, x0 = (unknown(name) for name in ("f1", "f2", "x1", "x2", "x0"))
    with given(f1 + f2 == 1, f1 * x1 + f2 * x2 == x0, x2 > x1):
        proved = show(f1 * (x2 - x1) == x2 - x0) and show(f2 * (x2 - x1) == x0 - x1)

    # An alloy a quarter of the way from the first phase to the second has three fourths of the
    # first.
    return (
        proved
        and lever_fraction(exact("1/4"), 0, 1) == exact("3/4")
        and lever_rule(exact("3/4"), exact("1/4"), 0, 1)
        and not lever_rule(exact("1/4"), exact("1/4"), 0, 1)
        and not lever_rule.applies(exact("1/2"), exact("2"), 0, 1)
        and raises_chem_error(lambda: lever_fraction(2, 0, 1))
    )


# Weights of nickel, as shares of the whole, in the two cupronickels: UNS C70600 holds 9 to 11% and
# C71500
# 29 to 33%, and they melt from 1100 to 1145 and from 1170 to 1240 degrees Celsius (the page of
# "Cupronickel" on en.wikipedia.org, whose table is of the Copper Development Association). The
# alloys carry iron and manganese too, which the table does not count, and the ranges are rounded
# to 5 degrees.
_CUPRONICKEL = (
    ((exact("0.09"), exact("0.11")), (quantity("1373.15 K"), quantity("1418.15 K"))),
    ((exact("0.29"), exact("0.33")), (quantity("1443.15 K"), quantity("1513.15 K"))),
)


@theorem
def the_ideal_lens_lies_inside_the_melting_ranges_of_the_cupronickels():
    """The solid on the lens at the quoted solidus is poorer in Ni than the alloy, and the liquid at
    the
    quoted liquidus richer: so the ideal solidus is above the quoted one, and the liquidus below.

    The lens rises with temperature, so a lower solid share at a temperature means a higher
    temperature for the alloy. This holds for both alloys, with the heats of fusion at both ends of
    their bounds. It is not a prediction of the quoted range, which is wider: see the next theorem.
    """
    inside = []
    for (least, most), (solidus, liquidus) in _CUPRONICKEL:
        poorest = atoms_per_mass(least, "Cu", "Ni")
        richest = atoms_per_mass(most, "Cu", "Ni")
        solid_at_solidus = ideal_lens("Cu", "Ni", solidus)[1]
        liquid_at_liquidus = ideal_lens("Cu", "Ni", liquidus)[0]
        inside.append(solid_at_solidus < poorest and liquid_at_liquidus > richest)
    return all(inside)


@theorem
def the_ideal_lens_is_much_narrower_than_the_quoted_melting_ranges():
    """Nature disagrees: for 10% Ni the lens is about 12 K wide and the range quoted is 45 K.

    At 30% Ni it is 25 K against 70 K. The quoted ranges are of commercial alloys with iron and
    manganese in them, and the liquid of copper and nickel is a little unlike an ideal one, so
    this program does not say which is the cause.
    """
    narrow = []
    for share, quoted in (("0.10", 45), ("0.30", 70)):
        x = atoms_per_mass(exact(share), "Cu", "Ni")
        liquidus = liquidus_temperature("Cu", "Ni", x)
        solidus = solidus_temperature("Cu", "Ni", x)

        # The widest that the lens can be, from the bracket's outer ends.
        width = liquidus[1] - solidus[0]
        narrow.append(2 * width < quoted * quantity("1 K") and width > quantity("5 K"))
    return all(narrow)


@theorem
def the_solid_of_the_lens_is_always_richer_in_the_higher_melting_metal():
    """At any temperature between the two melting points, the solid holds more nickel than the
    liquid.

    This is why the lens is a lens: the liquid is the richer in the metal that melts lower.
    """
    cases = ("1400 K", "1500 K", "1600 K", "1650 K")
    shares = [ideal_lens("Cu", "Ni", quantity(t)) for t in cases]

    # The bounds of the heats are correlated between temperatures, and bounds never cancel, so the
    # order of one temperature against the next is read with the heats at the middle of their
    # bounds.
    copper, nickel = METALS["Cu"], METALS["Ni"]
    centred = [
        _lens_at(
            copper.melts,
            middle(copper.fusion_heat),
            nickel.melts,
            middle(nickel.fusion_heat),
            quantity(t),
        )
        for t in cases
    ]
    return (
        all(solid > liquid > 0 for liquid, solid in centred)
        and all(
            centred[i][0] < centred[i + 1][0] and centred[i][1] < centred[i + 1][1]
            for i in range(len(centred) - 1)
        )
        and all(solid < 1 for _, solid in shares)
        and on_the_ideal_lens(shares[1][0], shares[1][1], "Cu", "Ni", quantity("1500 K"))
        and not on_the_ideal_lens(shares[1][0] * 2, shares[1][1], "Cu", "Ni", quantity("1500 K"))
        and not on_the_ideal_lens.applies(0, 0, "Cu", "Ni", quantity("1300 K"))
        and not on_the_ideal_lens.applies(0, 0, "Ni", "Cu", quantity("1500 K"))
        and raises_chem_error(lambda: ideal_lens("Cu", "Ni", quantity("1300 K")))
        and raises_chem_error(lambda: ideal_lens("Ni", "Cu", quantity("1500 K")))
    )


@theorem
def a_dilute_liquid_freezes_lower_by_r_t_squared_over_the_heat_times_the_share():
    """Near a pure metal the liquidus falls by R T^2 x / (heat of fusion), as `solutions` has it.

    This is the first term of the eutectic's freezing line, and the same lowering of a freezing
    point
    as the freezing constant, with x the share of solute atoms and not its molality. Shown for
    lead with 0.1% of tin, to 0.1% of the drop.
    """
    pure = METALS["Pb"]
    x = exact("1/1000")
    freezes = 1 / (1 / pure.melts - _R * log(1 - x) / middle(pure.fusion_heat))
    drop = pure.melts - freezes
    first_order = _R * pure.melts**2 * x / middle(pure.fusion_heat)
    return abs(drop / first_order - 1) < exact("1/1000")


# What was measured at the eutectic of bismuth and cadmium: 146 C and 55 at.% Cd, accepted by Moser,
# Dutkiewicz, Zabdyr, and Salawa (Bull. Alloy Phase Diagrams 9, 1988), from Kapp (1901), Stoffel
# (1907), and Oelsen and others (1956), as quoted by himikatus.ru, Bi-Cd. Both are given to a whole
# number,
# so each can be off by one half; three times the standard uncertainty is that half.
_BI_CD_TEMPERATURE = measured("419.15(17) K", "moser-1988")
_BI_CD_SHARE = measured("0.550(2)", "moser-1988")

# Lead and tin: NIST's calculated invariant, 182.2 C with 62.13% Sn by mass, which is an assessment
# of Fecht and others (1989) from measurements:
# https://www.metallurgy.nist.gov/phase/solder/pbsn.html.
# The textbook value of 183 C and 61.9% (Askeland) is a measurement, and 0.8 K and 0.2% away.
_PB_SN_TEMPERATURE = measured("455.35(10) K", "nist-pb-sn")


@theorem
def the_ideal_eutectic_of_bismuth_and_cadmium_is_close_but_not_inside_the_error():
    """The ideal liquid and pure solids give 408 K and 56% Cd. The assessed eutectic is 419 K and
    55%.

    Nature disagrees by 11 K, which is 2.7%: the bound that the heats of fusion give is 2.2 K, and
    the bounds do not meet. The composition does agree within error. The solids hold less than 0.03
    at.% of each other,
    so the model's pure solids are right. What is left is the liquid, which is not ideal.
    """
    share, temperature = eutectic("Bi", "Cd")
    return (
        agrees(share, _BI_CD_SHARE)
        and not agrees(temperature, _BI_CD_TEMPERATURE)
        and quantity("5 K") < _BI_CD_TEMPERATURE - temperature < quantity("15 K")
        and temperature < METALS["Bi"].melts
        and temperature < METALS["Cd"].melts
    )


@theorem
def the_ideal_eutectic_of_lead_and_tin_is_100_kelvin_too_cold():
    """Nature disagrees: the model gives 354 K and 49% Sn, and lead and tin freeze at 455 K and 74%
    Sn.

    The model has pure solids, and in solid lead 29 at.% of tin dissolves (NIST: 18.91% by mass),
    which
    lowers the freeze of the solid and so raises the line of the liquid. The program does not
    follow that solid, so this model is not for lead and tin.
    """
    share, temperature = eutectic("Pb", "Sn")
    measured_share = atoms_per_mass(exact("0.6213"), "Pb", "Sn")
    tin_in_lead = atoms_per_mass(exact("0.1891"), "Pb", "Sn")
    return (
        temperature < _PB_SN_TEMPERATURE - quantity("80 K")
        and share < measured_share - exact("0.2")
        and exact("0.28") < tin_in_lead < exact("0.30")
    )


@theorem
def mean_field_puts_the_critical_temperature_too_high_for_a_square_lattice():
    """For 4 neighbours it is 2 w / k, against Onsager's 1.13 w / k, which is 1.76 times lower.

    Atoms A and B with a cost w for an unlike pair are spins with J = w / 2 (the cost of unlike
    pairs is (1 - s s') / 2 times w), at an equal share. The regular solution is mean field, with
    Omega = z w a mole, and its T_c = Omega / 2 R is z w / 2 k. `lined_up_spins` has the exact
    value, which makes the gap close at a temperature 43% lower. A real alloy has a lattice
    of 8 or 12 neighbours in three dimensions, where the exact value is also lower than mean field,
    by less.
    """
    pair_cost = quantity("10 meV")
    mean_field = 4 * pair_cost / (2 * _constants.boltzmann)
    exact_value = _spins.critical_temperature(pair_cost / 2)
    return (
        exact("1.7") < mean_field / exact_value < exact("1.8")
        and agrees(mean_field / exact_value, 2 * log(1 + sqrt(2)))
        and exact_value < mean_field
    )


@theorem
def a_formula_that_stands_for_the_counted_sheet_holds_above_its_own_critical_point_and_not_below():
    """At x = 1/2 and u = 0.7 the two differ by under 1%; at u = 0.4 the formula is 11% off.

    The range of the formula starts just above its own critical point, where u = 0.607 and zw = 2
    kT,
    and below it the formula goes on without the order that the sheet has (short-range order
    lowers the energy). The worst of the range is 1/16, for one B atom on a sheet of 16.
    """
    return (
        lattice_excess.applies(exact("1/2"), exact("7/10"))
        and not lattice_excess.applies(exact("1/2"), exact("2/5"))
        and not lattice_excess.applies(exact("1/2"), exact("9/10") + exact("1/10"))
        and not lattice_excess.applies(exact("1/3"), exact("7/10"))
        and lattice_excess.gap(exact("1/2"), exact("7/10")) < exact("1/100")
        and lattice_excess.gap(exact("1/16"), exact("4/5")) > exact("1/20")
        and lattice_excess.gap(exact("1/2"), exact("2/5")) > exact("1/10")
    )


@theorem
def a_hot_sheet_has_no_gap_and_a_cold_one_has_order_that_mean_field_misses():
    """Counted, the unlike pairs of a half-and-half sheet are fewer than mean field says below its
    T_c.

    At u = 0.4 (w / kT = 0.92, below the critical temperature of the formula) a sheet of 16 has the
    excess of mixing 10% lower than the formula's, since like atoms gather even without a gap: this
    is the short-range order that mean field leaves out. At u = 0.7 the two agree.
    """
    cold = lattice_excess.raw(exact("1/2"), exact("2/5"))
    warm = lattice_excess.raw(exact("1/2"), exact("7/10"))
    return cold < lattice_excess.formula(exact("1/2"), exact("2/5")) * exact("0.95") and abs(
        warm / lattice_excess.formula(exact("1/2"), exact("7/10")) - 1
    ) < exact("0.01")


@theorem
def copper_and_nickel_fit_the_size_rule_and_mix_and_nickel_and_silver_do_not_fit():
    """Cu and Ni differ by 3.2%, Ag and Au by 0%, Au and Cu by 12.5%, and all three mix in every
    proportion.

    Ni and Ag differ by 16.1% of the smaller radius, and Cd and Cu by 18%, past the rule, and
    neither mixes in every proportion. Each is held with every radius moved half a picometre
    (the rounding of the table) in the worst direction: the sides stay.
    """
    inside = (("Cu", "Ni"), ("Ag", "Au"), ("Au", "Cu"), ("Ag", "Cu"))
    outside = (("Ag", "Ni"), ("Cd", "Cu"))

    half = quantity("0.5 pm")

    def worst_difference(first, second, away):
        small, big = sorted((RADII[first], RADII[second]))
        return (big - small + away * 2 * half) / (small - away * half)

    margin = exact("3/20")
    return (
        all(fits_the_size_rule(a, b) for a, b in inside)
        and not any(fits_the_size_rule(a, b) for a, b in outside)
        and all(worst_difference(a, b, 1) <= margin for a, b in inside if a != "Ag" or b != "Cu")
        and all(worst_difference(a, b, -1) > margin for a, b in outside)
        and size_difference("Ni", "Cu") < exact("0.04")
        and size_difference("Cu", "Ni") < exact("0.04")
        and size_difference("Ag", "Au") == 0
    )


@theorem
def the_size_rule_holds_for_every_pair_with_a_known_answer_and_is_not_enough():
    """No pair that mixes in every proportion is outside the rule, but silver and copper are inside
    it.

    Ag and Cu differ by 12.5%, and yet at their eutectic (Ag) holds only 13 at.% Cu and (Cu) only
    4.5 at.% Ag (NIST, from masses of 8.27% and 7.47%). The rule is a filter: it says what cannot
    mix, and not what will. The program does not say what else keeps silver and copper apart.
    """
    held = all(
        hume_rothery_size(first, second, complete)
        for (first, second), (complete, why) in SOLID_SOLUTIONS.items()
    )

    # The shares of atoms, from the NIST masses and the molar masses of the library.
    silver, copper = mass(molecule(Ag)), mass(molecule(Cu))
    copper_in_silver = (exact("0.0827") / copper) / (
        exact("0.0827") / copper + exact("0.9173") / silver
    )
    silver_in_copper = (exact("0.0747") / silver) / (
        exact("0.0747") / silver + exact("0.9253") / copper
    )
    return (
        held
        and not hume_rothery_size("Ag", "Ni", True)
        and not hume_rothery_size("Cd", "Cu", True)
        and fits_the_size_rule("Ag", "Cu")
        and not SOLID_SOLUTIONS[("Ag", "Cu")][0]
        and not hume_rothery_size.applies("Ag", "Pb", True)
        and exact("0.13") < copper_in_silver < exact("0.134")
        and exact("0.044") < silver_in_copper < exact("0.046")
    )


@theorem
def listed_metals_agree_with_phases_and_unlisted_ones_are_refused():
    """Lead is the one that `phases` lists, and the heats of fusion run Pb < Sn < Bi as listed.

    A metal that is not listed, and a share by mass over 1, are refused.
    """
    return (
        METALS["Pb"].melts == _phases.points(molecule(Pb)).melts
        and METALS["Cu"].melts < METALS["Ni"].melts
        and METALS["Pb"].fusion_heat < METALS["Sn"].fusion_heat < METALS["Bi"].fusion_heat
        and raises_chem_error(lambda: atoms_per_mass(exact("1/2"), "Cu", "Fe"))
        and raises_chem_error(lambda: atoms_per_mass(exact("3/2"), "Cu", "Ni"))
        and agrees(
            _thermodynamics.gibbs_change(
                middle(METALS["Cu"].fusion_heat),
                quantity("1300 K"),
                middle(METALS["Cu"].fusion_heat) / METALS["Cu"].melts,
            ),
            _gibbs_of_melting(
                middle(METALS["Cu"].fusion_heat), METALS["Cu"].melts, quantity("1300 K")
            ),
        )
    )
