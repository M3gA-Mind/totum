"""Acids with more than one proton, mixtures of acids, titration curves, and the activity of ions.

Real solutions keep several balances at once: water splits, each proton of an acid leaves in its
turn, the added base takes some of them, and the charges of all the ions must cancel. Here the
charge balance is written out, whole, and its root is found as an enclosure of exact fractions.
`acids` has the formulas that drop all but one balance; this is what they leave out. Several acids
in one flask share the one charge balance, each with its own total and its own constants.
"""

use("sources")

_acids = use("acids")
_counting = use("counting")
_solutions = use("solutions")

# One mole per kilogram, in which the ionic strength of a solution is counted.
_MOLAL = quantity("1 mol/kg")
_MOLAR = quantity("1 mol/L")

# Where the root is looked for: pH from -1 to 15, as concentrations in mol/L. The charge error
# is below zero at the first and above zero at the second whatever is in the flask, so a solution
# outside these is refused rather than guessed.
_FLOOR = exact("1e-15")

# How narrow the stretch is made, against the H+ in it: a millionth, which is 4e-7 of a pH.
_NARROW = exact("1e-6")
_CEILING = exact(10)

# Ionization constants at 25 degrees Celsius from the pKa in the CRC Handbook of Chemistry and
# Physics, "Dissociation Constants of Inorganic Acids and Bases" and "of Organic Acids": the
# pKa are 2.148, 7.198, and 12.375 for phosphoric acid (Bates and Pinching), 6.352 and 10.329
# for carbonic acid, and 3.128, 4.761, and 6.396 for citric acid. Each is the pKa turned into a
# constant and rounded to three digits. A pKa is good to about 0.003, which is 0.7% of a constant,
# so each carries an uncertainty of 1 in its last digit (the bound is three times that), and
# every enclosure below carries it too. Concentrations stand for activities, as in `acids`.
phosphoric_constants = (
    measured("7.11(1)e-3", "crc-handbook"),
    measured("6.34(1)e-8", "crc-handbook"),
    measured("4.22(1)e-13", "crc-handbook"),
)
carbonic_constants = (
    measured("4.45(1)e-7", "crc-handbook"),
    measured("4.69(1)e-11", "crc-handbook"),
)
citric_constants = (
    measured("7.45(1)e-4", "crc-handbook"),
    measured("1.73(1)e-5", "crc-handbook"),
    measured("4.02(1)e-7", "crc-handbook"),
)

# Acetic acid has one proton: the constant is the one `acids` has.
acetic_constants = (_acids.acetic_constant,)


def _refuse_below_zero(**values):
    """Refuse an amount that is below zero, which no solution can hold."""
    for name, value in values.items():
        if value < 0:
            raise ChemError(f"the {name} must not be below zero: it is {value}")


def _most(x):
    """The highest that a number, exact or with a bound, can be."""
    return x.most if isinstance(x, Quantity) else x


def _least(x):
    """The lowest that a number, exact or with a bound, can be."""
    return x.least if isinstance(x, Quantity) else x


def _activity(gammas, charge):
    """The activity coefficient of an ion of this charge. Neutral molecules have one."""
    if charge == 0 or gammas is None:
        return exact(1)
    if charge not in gammas:
        raise ChemError(f"no activity coefficient is given for charge {charge}: give {gammas}")
    return gammas[charge]


def charge_error(hydrogen, total, constants, base=0, strong_acid=0, gammas=None, others=()):
    """What the charges of a solution add up to, by H+ activity: zero at equilibrium.

    The acid has `total` of its every form, and `constants` are its ionization constants one by
    one. `base` is the amount of positive ions that a strong base left behind (Na+ from NaOH),
    and `strong_acid` of negative ones (Cl- from HCl). Amounts are counted in the standard of the
    constants, and `gammas` maps each charge to its activity coefficient, none meaning 1 for all.
    `others` are more acids in the same flask, each a pair of its total and its constants: a
    mixture has one charge balance, and each acid keeps its own mass balance and its own constants.

    Four balances are in it: the charge balance, the mass balance of the acid, each constant K_k
    between its forms k-1 and k, and the constant of water. The last two give the share of each
    form: form k is the one before, times K_k over the H+ activity, with the coefficients of
    the two ions. The charge error is
    H+ + base - OH- - strong_acid - total times (the mean number of protons lost).
    """
    return _balance(
        hydrogen,
        _acids_of(total, constants, others, gammas, lambda k: k),
        base,
        strong_acid,
        _activity(gammas, 1),
    )


def _acids_of(total, constants, others, gammas, pick):
    """Each acid of the flask as its total and its constants joined to the activity coefficients.

    `pick` takes one constant to the end that is wanted, as when the bounds are used.
    """
    acids = [(total, constants)] + [(t, tuple(c)) for t, c in others]
    for t, _ in acids:
        _refuse_below_zero(total=t)
    return [(t, tuple(pick(k) for k in _effective(c, gammas))) for t, c in acids]


def _effective(constants, gammas):
    """Each constant with the activity coefficients of its two forms: K_k times g(k-1) over g(k)."""
    return tuple(
        k * _activity(gammas, n - 1) / _activity(gammas, n) for n, k in enumerate(constants, 1)
    )


def _balance(hydrogen, acids, base, strong_acid, one):
    """The charge error, with the constants already joined to their activity coefficients.

    `acids` are the pairs of each acid's total and its effective constants.
    """
    hydrogen = exact(hydrogen) if isinstance(hydrogen, int) else hydrogen
    lost = exact(0)
    for total, effective in acids:
        weight, weights = exact(1), [exact(1)]
        for constant in effective:
            weight = weight * constant / hydrogen
            weights.append(weight)
        lost = lost + total * sum(k * w for k, w in enumerate(weights)) / sum(weights)
    water = _acids.water_constant()
    return hydrogen / one + base - strong_acid - water / (one * hydrogen) - lost


def hydrogen_between(
    total, constants, base=0, strong_acid=0, gammas=None, relative=_NARROW, others=()
):
    """The least and the highest that the activity of H+ can be, as two fractions.

    The charge error of `charge_error` rises with H+ everywhere, so there is one root: H+ and
    the positive ions that a base leaves behind grow with it, and OH- and the acid's lost protons
    fall. It is below zero at the bottom of the search and above at the top. Each end of the stretch
    is moved in by halving, and only where the bounds of the constants settle the sign. So the
    root is in the stretch however it was found. The stretch is at most `relative` wider than the
    roots that the bounds of the constants allow, and is as wide as they are.
    """
    _refuse_below_zero(total=total, base=base, strong_acid=strong_acid)

    # The error falls as any constant grows, as more of each acid loses its proton. So the most it
    # can be is with every constant at its least, and the least with every one at its most. Taking
    # the ends of each constant, and not carrying their bounds through the sums, keeps the
    # stretch as narrow as the bounds of the constants really leave it.
    lows = _acids_of(total, constants, others, gammas, _least)
    highs = _acids_of(total, constants, others, gammas, _most)
    one = _activity(gammas, 1)

    def highest(h):
        return _balance(h, lows, base, strong_acid, one)

    def lowest(h):
        return _balance(h, highs, base, strong_acid, one)

    # Go up by tens until the error is certainly above zero. The bottom moves up only past a
    # tenth where it is certainly below, so a root that sits on one of the tens is still held.
    low = _FLOOR
    if not _most(highest(low)) < 0:
        raise ChemError("this solution is more basic than pH 15, which is outside the search")
    high = low * 10
    while not _least(lowest(high)) > 0:
        if high >= _CEILING:
            raise ChemError("this solution is more acidic than pH -1, which is outside the search")
        if _most(highest(high)) < 0:
            low = high
        high = high * 10

    # Squeeze each end in on its own. The bottom rises while the error is certainly below zero,
    # and the top falls while it is certainly above. What stays between them is the hull of the
    # roots that the bounds of the constants allow.
    bottom, top = low, high
    while top - bottom > relative * bottom:
        middle = (bottom + top) / 2
        if _most(highest(middle)) < 0:
            bottom = middle
        else:
            top = middle
    low, bottom, top = bottom, low, high
    while top - bottom > relative * bottom:
        middle = (bottom + top) / 2
        if _least(lowest(middle)) > 0:
            top = middle
        else:
            bottom = middle
    high = top

    # Do not trust the search: check both ends of what it returns.
    if not (_most(highest(low)) < 0 < _least(lowest(high))):
        raise ChemError("the search lost the root, which is a fault of the search")
    return low, high


def acidity(low, high):
    """The pH that two fractions of activity of H+ stand for, with the bound that they leave."""
    hydrogen = Quantity((low + high) / 2, error=(high - low) / 2)
    return -log(hydrogen) / log(10)


def ph_of(total, constants, base=0, strong_acid=0, gammas=None, others=()):
    """The pH of an acid with some strong base or acid added, with its bound.

    `others` are more acids in the flask, each as its total and its constants, so that a mixture
    of acids has the one pH that its one charge balance gives.
    """
    return acidity(*hydrogen_between(total, constants, base, strong_acid, gammas, others=others))


def titration_ph(
    acid_concentration, acid_volume, constants, base_concentration, base_volume, gammas=None
):
    """The pH of a flask of acid after a strong base is poured in, as in a titration.

    The acid and the base are quantities of mol/L and of volume, and the volumes add. The base
    leaves only its positive ion, such as Na+ of NaOH.
    """
    volume = acid_volume + base_volume
    total = (acid_concentration * acid_volume / volume).to("mol/L")
    base = (base_concentration * base_volume / volume).to("mol/L")
    return ph_of(total, constants, base, 0, gammas)


def equivalence_volume(acid_concentration, acid_volume, protons, base_concentration):
    """The volume of base that takes `protons` protons from each acid molecule."""
    return protons * acid_concentration * acid_volume / base_concentration


# The acidity of Debye and Hueckel. Hueckel's limiting law is `solutions.activity_coefficient`.
# Its slope in base 10 is A, which the law gives from the permittivity of water, so it is the
# same A that every formula below uses and is not typed in again.
def _slope():
    """The A of log10(gamma) = -A z+ z- sqrt(I) for ions at 25 C, in (kg/mol)^(1/2)."""
    return -log(_solutions.activity_coefficient(_MOLAL, 1, 1)) / log(10)


def ionic_strength(molalities):
    """Half the sum of molality times charge squared, over ions given as (charge, molality)."""
    return sum(m * z * z for z, m in molalities) / 2


def davies_ions(ionic_strength_, highest):
    """The activity coefficients by Davies of ions of charge 1 up to `highest`, for `gammas`."""
    _counting.no_truth_values(highest=highest)
    return {z: davies_ion(ionic_strength_, z) for z in range(1, highest + 1)}


def _log10_ion(strength, charge_square, davies):
    """log10 of an activity coefficient from its charge product, by Guentelberg or Davies."""
    root = sqrt(strength / _MOLAL)
    shape = root / (1 + root)
    if davies:
        shape = shape - exact("0.3") * strength / _MOLAL
    return -_slope() * charge_square * shape


def _gamma(strength, charge_square, davies):
    """10 to the power of `_log10_ion`."""
    _not_below_zero(ionic_strength=strength)
    return exp(_log10_ion(strength, charge_square, davies) * log(10))


def extended_coefficient(ionic_strength_, z_plus, z_minus):
    """The mean activity coefficient by Guentelberg's form of the extended law of Debye and Hueckel.

    log10(gamma) = -A |z+ z-| sqrt(I) / (1 + sqrt(I)), where the ions are taken as 0.3 nm across
    and the shielding ion cloud is cut off there, so that at a strength of 1 mol/kg the cloud is
    no thicker than the ion is wide.
    """
    _counting.no_truth_values(z_plus=z_plus, z_minus=z_minus)
    return _gamma(ionic_strength_, abs(z_plus * z_minus), False)


def davies_coefficient(ionic_strength_, z_plus, z_minus):
    """The mean activity coefficient by Davies, 1962, 25 C.

    log10(gamma) = -A |z+ z-| (sqrt(I) / (1 + sqrt(I)) - 0.3 I): the extended law, and a term in
    I that lifts it again, which was fitted to the activity coefficients of salts.
    """
    _counting.no_truth_values(z_plus=z_plus, z_minus=z_minus)
    return _gamma(ionic_strength_, abs(z_plus * z_minus), True)


def davies_ion(ionic_strength_, charge):
    """The activity coefficient of one ion of a charge by Davies, with a charge squared for z+ z-.

    A pair's mean is the one whose log10 is the mix of its ions', so for the mean
    `davies_coefficient` and this agree: the mean of one ion's charge z+ and the other's z- has
    z+ z- in place of z squared.
    """
    _counting.no_truth_values(charge=charge)
    return _gamma(ionic_strength_, charge * charge, True)


def _not_below_zero(**values):
    """Refuse a strength that is below zero, which no solution has."""
    for name, value in values.items():
        if value < 0 * value:
            raise ChemError(f"the {name} must not be below zero: it is {value}")


def _within_a_tenth(gamma, ionic_strength_, z_plus, z_minus):
    """The ions are single charges and the strength is at most 0.1 mol/kg."""
    return abs(z_plus * z_minus) == 1 and ionic_strength_ <= quantity("0.1 mol/kg")


@law(
    when=_within_a_tenth,
    source=(
        "Wikipedia, Debye–Hückel theory, "
        "https://en.wikipedia.org/wiki/Debye%E2%80%93H%C3%BCckel_equation, read on "
        "2026-12-20"
    ),
    source=(
        "Wikipedia, Debye-Hückel theory, "
        "https://en.wikipedia.org/wiki/Debye%E2%80%93H%C3%BCckel_equation, read on "
        "2026-12-20"
    ),
)
def extended_debye_hueckel(gamma, ionic_strength_, z_plus, z_minus):
    """The cloud around an ion has a size, which the extended law keeps, to a tenth of a mole.

    Approximate: to 4% for salts of single charges up to 0.1 mol/kg, where sodium chloride is 0.4%
    off at 0.01 mol/kg and 3.2% at 0.1. Above that the law keeps falling while the measured
    coefficient levels off at 0.66 near 1 mol/kg, so it reads low: 5.2% at 0.2. Salts with a
    charge of two on an ion were left out, as their ions pair, which no cloud of ions says.
    """
    _counting.no_truth_values(z_plus=z_plus, z_minus=z_minus)
    expected = extended_coefficient(ionic_strength_, z_plus, z_minus)
    return abs(gamma - expected) < expected / 25


def _within_a_fifth(gamma, ionic_strength_, z_plus, z_minus):
    """The ions are single charges and the strength is at most 0.2 mol/kg."""
    return abs(z_plus * z_minus) == 1 and ionic_strength_ <= quantity("0.2 mol/kg")


@law(
    when=_within_a_fifth,
    source=(
        "Davies, J. Chem. Soc. 2093 (1938), doi:10.1039/JR9380002093; Wikipedia, Davies "
        "equation, https://en.wikipedia.org/wiki/Davies_equation, read on 2026-12-20"
    ),
    source=(
        "Davies, J. Chem. Soc. 2093 (1938), doi:10.1039/JR9380002093; Wikipedia, Davies "
        "equation, https://en.wikipedia.org/wiki/Davies_equation, read on 2026-12-20"
    ),
)
def davies(gamma, ionic_strength_, z_plus, z_minus):
    """Davies' formula follows the measured coefficients of salts of single charges to 0.2 mol/kg.

    Approximate: to 3% there. Sodium chloride is 0.3% off at 0.1 mol/kg, 1.7% at 0.2, 8% at 0.5,
    and 20% at 1 mol/kg, where the 0.3 I term is too weak. For salts with a charge of two or more
    on both ions, the ions meet and pair, and the formula was not made for them.
    """
    _counting.no_truth_values(z_plus=z_plus, z_minus=z_minus)
    expected = davies_coefficient(ionic_strength_, z_plus, z_minus)
    return abs(gamma - expected) < 3 * expected / 100


# 25.00 mL of 0.100 mol/L acid, titrated with 0.100 mol/L sodium hydroxide, the flask of
# Example 14.22 in OpenStax, Chemistry 2e, section 14.7.
_FLASK = quantity("25 mL")
_TENTH = quantity("0.1 mol/L")
_ML = quantity("1 mL")


def _curve(constants, millilitres):
    """The pH of the flask above after that many millilitres of base."""
    return titration_ph(_TENTH, _FLASK, constants, _TENTH, exact(millilitres) * _ML)


def _gap(a, b):
    """How far apart two pH are."""
    return abs(a - b)


def _printed(text):
    """A number as it is printed in a docstring here: half a unit of its last digit either way."""
    half = exact("0.5") / 10 ** len(text.partition(".")[2])
    return Quantity(exact(text), error=half, measured=True)


def _reads(value, text):
    """The value is the number printed in `text`, to the error of its sources and the rounding.

    The two together are what `agrees` is told to allow, so that a value with a wide error is held
    to the digits, and is not turned away for being wide. Nothing else is allowed. It checks that
    the numbers in the docstrings are those that the program works out: it is not a claim about
    nature, and the claims are stated beside it.
    """
    printed = _printed(text)
    return agrees(value, printed, within=value.error + printed.error)


def _amphiprotic_ph(lower, upper, concentration):
    """The pH of a salt whose ion can give and take a proton, from the two constants around it.

    For H2PO4- they are K1 and K2, and for HPO4-- K2 and K3. The balance of the proton, with the
    acid left as it is, gives [H+]^2 = K_lower (K_upper c + Kw) / (K_lower + c). The textbook rule,
    the mean of the two pKa, leaves out the c in the sum below it (for K_lower / c) and the Kw
    above it. `concentration` is in mol/L, as the constants are.
    """
    water = _acids.water_constant()
    return -log(sqrt(lower * (upper * concentration + water) / (lower + concentration))) / log(10)


@theorem
def water_alone_is_neutral_by_every_balance_at_once():
    """With no acid at all, the charge balance gives the neutral pH of `acids`, 7.002.

    Only water's own balance is left, so this is where the solver must agree with it.
    """
    return _gap(ph_of(exact(0), ()), _acids.neutral_ph()) < exact("1e-5")


@theorem
def a_strong_acid_at_ten_nanomolar_has_a_ph_below_7():
    """A strong acid at 1e-8 mol/L has a pH of 6.980 and not 8, for water adds its own H+.

    The formula of H+ equal to the acid, which gives 8, ignores water. The charge balance has
    H+ = acid + OH-, whose root is (c + sqrt(c^2 + 4 Kw)) / 2, and that is what the solver finds.
    """
    c = exact("1e-8")
    formula = (c + sqrt(c * c + 4 * _acids.water_constant())) / 2
    found = ph_of(exact(0), (), 0, c)
    return _gap(found, -log(formula) / log(10)) < exact("1e-5") and 7 - found > exact("0.019")


@theorem
def the_first_proton_of_phosphoric_acid_gives_the_one_step_formula_to_a_thousandth():
    """In 0.1 mol/L phosphoric acid the pH is 1.632, and one balance of `acids` gives 1.632.

    The weak acid formula keeps the first proton only. The second leaves 6e-8 of it and the
    third, water's own, almost nothing, so the whole charge balance adds under 0.001 of a pH.
    """
    # The middle of each constant, with its bound left out, so that the two sides are compared
    # at the same constants and the bound does not hide a gap of a thousandth.
    middle = tuple(k.value for k in phosphoric_constants)
    one_step = _acids.ph(_acids.weak_acid_hydrogen(_TENTH, middle[0]))
    return _gap(ph_of(exact("0.1"), middle), one_step) < exact("0.001")


@theorem
def the_root_is_held_between_two_ends_with_opposite_charges():
    """At the ends of the enclosure the charges do not cancel, and the error has the other sign.

    That is the whole proof of the root: the error rises with H+, so it is zero in between.
    This asks the charge balance again, apart from how the ends were found.
    """
    low, high = hydrogen_between(exact("0.1"), phosphoric_constants)
    least = tuple(k.least for k in phosphoric_constants)
    most = tuple(k.most for k in phosphoric_constants)
    return (
        charge_error(low, exact("0.1"), least) < 0
        and charge_error(high, exact("0.1"), most) > 0
        and (high - low) / low < exact("0.01")
    )


@theorem
def acetic_acid_has_the_titration_curve_of_the_textbook_to_a_hundredth():
    """The solver gives 2.87, 4.74, 8.72, and 12.30 for the four points of OpenStax Example 14.22.

    These are at 0, 12.5, 25, and 37.5 mL of base. The book computes each by its own shortcut:
    the weak acid formula, then Henderson-Hasselbalch, then hydrolysis of the salt, then the
    base left over. So they check one charge balance against four formulas. They are worked
    out and not measured, and the book takes the constant of water as 1e-14, where `acids` has
    0.991e-14, which moves the last two by 0.003 or 0.005.
    """
    book = {0: "2.87", "12.5": "4.74", 25: "8.72", "37.5": "12.30"}
    return all(
        _gap(_curve(acetic_constants, str(v)), exact(ph_)) < exact("0.01")
        for v, ph_ in book.items()
    )


@theorem
def half_way_to_the_equivalence_point_the_ph_is_the_pka():
    """With half of the acid taken up, the pH is 4.745, the pKa of acetic acid, to a thousandth.

    The acid and its base are then equal, and in this range H+ and OH- hardly count, so the
    Henderson-Hasselbalch pH is the pKa. This is the same pKa as in `acids`: 4.745.
    """
    pka = -log(_acids.acetic_constant) / log(10)
    return _gap(_curve(acetic_constants, "12.5"), pka) < exact("0.001")


@theorem
def the_pH_leaps_by_over_three_units_at_the_equivalence_point_of_a_weak_acid():
    """Between 24.9 and 25.1 mL of base, the pH of acetic acid climbs from 7.14 to 10.30.

    A tenth of a millilitre on each side of 25 mL is the width of a drop; the curve is
    rising everywhere, and is 3.16 units higher past the point than before it.
    """
    volumes = ["0", "5", "12.5", "20", "24.9", "25", "25.1", "30"]
    curve = [_curve(acetic_constants, v) for v in volumes]
    rises = all(curve[i + 1] - curve[i] > 0 for i in range(len(curve) - 1))
    return rises and curve[6] - curve[4] > 3


@theorem
def phosphoric_acid_has_two_leaps_and_the_third_proton_is_never_seen():
    """Phosphoric acid steps at 25 and 50 mL, at pH 4.70 and 9.67, and has no step at 75 mL.

    The pH at the first one is 4.70: the mean of pKa1 and pKa2 is 4.673, the textbook rule, which
    leaves out the term K1 / c of the exact balance of the proton (c is 1/20 mol/L there), worth
    half of log10(1 + K1 / c) = 0.029. At the second it is 9.67 and not the mean of pKa2 and pKa3,
    9.787, as the third proton's own constant is so small that water competes with it: the rule
    leaves out Kw / (K3 c), 0.7 of c there, which is worth minus 0.116. Both are held to the
    exact balance, `_amphiprotic_ph`, to the errors of the constants (three standard
    uncertainties each), and the rule is refused at the second by that. A step of 0.5 mL either
    side moves the pH by 1.6 and 1.8 units at the first two and by 0.02 at the third; what counts
    as a step is a choice, with no budget (see the checks).
    """

    def mean(a, b):
        return (-log(a) / log(10) - log(b) / log(10)) / 2

    k1, k2, k3 = phosphoric_constants
    first = _curve(phosphoric_constants, "25")
    second = _curve(phosphoric_constants, "50")

    # 25 mL of 0.1 mol/L acid, with 25 and then 50 mL of 0.1 mol/L base in 50 and 75 mL.
    at_first, at_second = (
        _amphiprotic_ph(k1, k2, exact("1/20")),
        _amphiprotic_ph(k2, k3, exact("1/30")),
    )

    def leap(v):
        return _curve(phosphoric_constants, str(v + exact("0.5"))) - _curve(
            phosphoric_constants, str(v - exact("0.5"))
        )

    return (
        agrees(first, at_first)
        and agrees(second, at_second)
        and not agrees(second, mean(k2, k3))
        and first > mean(k1, k2)
        and second < mean(k2, k3)
        and leap(25) > exact("1.5")
        and leap(50) > exact("1.5")
        and leap(75) < exact("0.05")
    )


@theorem
def citric_acid_has_no_leap_at_its_first_equivalence_point():
    """Citric acid's three pKa, 3.13, 4.76, and 6.40, lie too close, so one proton's step is lost.

    Phosphoric acid's pH moves by 1.6 units across 1 mL there, and citric acid's by 0.07: its
    protons leave together, and the curve is a slope with no step.
    """
    leap = _curve(citric_constants, "25.5") - _curve(citric_constants, "24.5")
    return leap < exact("0.1") and leap > 0


@theorem
def one_acid_split_in_two_halves_is_the_same_flask():
    """0.05 mol/L of acetic acid twice has the pH of 0.1 mol/L of it once, to a hundred-thousandth.

    The mixture code adds each acid's lost protons to the one charge balance. Splitting an acid in
    two halves must change nothing, and the sum would not, if it counted a proton twice or missed
    one.
    """
    whole = ph_of(exact("0.1"), acetic_constants)
    halves = ph_of(exact("0.05"), acetic_constants, others=[(exact("0.05"), acetic_constants)])
    return _gap(whole, halves) < exact("1e-5")


@theorem
def two_weak_acids_add_their_strengths_under_the_square_root():
    """0.1 mol/L each of acetic and carbonic acid have H+ squared equal to the sum of K c.

    The two sides agree to 0.01 of a pH.

    Weak acids that lose little of their protons have H+ = sqrt(K1 c1 + K2 c2), the one-step formula
    of `acids` with the strengths added. It leaves out what each acid has lost, which is at most H+
    over c, 1.4%, and 0.006 of a pH; the bound is twice that. Acetic acid alone has 2.875, the
    mixture 2.870, and the formula 2.867, so the carbonic acid lowers the pH by 0.005: its constant
    is 40 times smaller.
    The constants are the middles, as in the phosphoric theorem above.
    """
    c = exact("0.1")
    k1 = acetic_constants[0]
    k1 = k1.value if isinstance(k1, Quantity) else k1
    k2 = carbonic_constants[0].value
    formula = -log(sqrt(k1 * c + k2 * c)) / log(10)
    mixed = ph_of(c, (k1,), others=[(c, (k2,))])
    alone = ph_of(c, (k1,))
    return _gap(mixed, formula) < exact("0.01") and 0 < alone - mixed < exact("0.02")


@theorem
def a_strong_acid_holds_a_weak_one_back_and_a_second_acid_lowers_the_ph():
    """In 0.1 mol/L of HCl, 0.1 mol/L of acetic acid changes the pH by under a thousandth.

    With the strong acid, H+ is 0.1 and the acetic acid keeps nearly all of its protons: it has
    lost K c / H+ = 1.8e-5 of them, which adds 0.00002 to the 0.1. So the pH is 1.000, as with HCl
    alone, 0.9999. And acetic acid in a mixture with phosphoric acid has a pH, 1.631, that is 1.24
    units below its own, 2.875.
    """
    c = exact("0.1")
    with_hcl = ph_of(c, acetic_constants, 0, c)
    both = ph_of(c, acetic_constants, others=[(c, phosphoric_constants)])
    return _gap(with_hcl, ph_of(exact(0), (), 0, c)) < exact("0.001") and (
        ph_of(c, acetic_constants) - both > exact("1.2")
    )


# pH(S) of the primary standards of IUPAC at 25 C, 0.025 mol/kg of each salt: potassium
# dihydrogen phosphate with disodium hydrogen phosphate, and sodium hydrogen carbonate with
# sodium carbonate. Values read in table 2 of IUPAC Recommendations 2002, Buck et al., Pure Appl.
# Chem. 74, 2169 ("typical values of pH(PS)", derived from NBS/NIST certificates): 6.865 and
# 10.012 at 25 C. The paper says a batch differs from the typical value by at most 0.003, and that
# the Harned cell it was certified with has an expanded uncertainty U of 0.003 to 0.004 (appendix
# A-1.2), which is a standard uncertainty of 0.0015 to 0.002 at k = 2. Its worked example gives
# the phosphate a standard uncertainty of 0.002 (table A-3). The batch difference, at most 0.003,
# is taken as a rectangular spread, 0.003 over root 3, which is 0.0017. The two together are 0.0026,
# so the standard uncertainty here is 0.003, rounded up, and the error allows three times that.
# IUPAC 2002, Buck et al., table 2, phosphate 1:1 at 25 C
_PHOSPHATE_STANDARD = measured("6.865(3)", "buck-2002")
# IUPAC 2002, Buck et al., table 2, carbonate 1:1 at 25 C
_CARBONATE_STANDARD = measured("10.012(3)", "buck-2002")


def _davies_error(charge):
    """The factor that Davies' formula may be off by for an ion of this charge, as a bound.

    The law `davies` holds sodium chloride, with ions of charge 1, to 3%. log10(gamma) goes as
    the charge squared, so the same share of the exponent is off for an ion of charge z, which
    makes the factor 1.03 to the power z^2, either way. For a charge of 2 that is 12.6%.
    """
    return Quantity.bounded(exact(1), pi.dimension, exact("103/100") ** (charge * charge) - 1)


def _model_bound(ph):
    """How far the pH may be off because of the activity coefficients, as a bound."""
    return ph.error


def _buffer_ph(constants, ions, activities):
    """The pH of two salts of an acid, 0.025 mol/kg each, with or without activity coefficients.

    `ions` are the (charge, molality) of every ion that the two salts make, which give the ionic
    strength. Of the acid there is 0.05 mol/kg in all, and the positive ions that the salts leave
    behind, 0.075, are the strong base. These are in mol/kg, the standard state of the constants.
    One mixture fits both buffers: each is a salt with one proton and a salt with none.
    """
    strength = ionic_strength(ions)
    gammas = davies_ions(strength, len(constants)) if activities else None
    if activities == "with its error":
        gammas = {z: g * _davies_error(z) for z, g in gammas.items()}
    return ph_of(exact("0.05"), constants, exact("0.075"), 0, gammas), strength


@theorem
def phosphate_and_carbonate_buffers_need_activity_coefficients_to_reach_their_ph():
    """The standards of pH 6.865 and 10.012 come out 0.011 and 0.009 off with Davies, 0.3 without.

    The two salts are 0.025 mol/kg of KH2PO4 and of Na2HPO4, then of NaHCO3 and of
    Na2CO3. Their ions make an ionic strength of 0.1 mol/kg, where Davies' formula holds. Counting
    concentrations as activities gives 7.198 and 10.322, the pKa2 of each acid and not the pH. With
    each ion's activity coefficient by Davies, the pH is 6.876 and 10.003. The whole charge
    balance is solved, and water and the next proton enter it, though they matter by under 0.003.
    The two standards are table 2 of Buck et al. (IUPAC 2002), read in the paper, each with a
    standard uncertainty of 0.003, and so a bound of 0.009 (three times it, as the library bounds).

    The budget is the standard's bound and the bound of Davies' formula: 3% on each activity
    coefficient of a single charge (the range of the law `davies`), and the same share of the
    exponent for a charge of 2, 12.6%. It was fixed from those, and not from the gaps. The
    solver carries it, which makes the pH good to 0.11 either way, a wide budget. Davies' pH agrees
    with the standard inside it. The activity-free pH is off by more than the two bounds added,
    0.12, on both standards (by 0.33 and 0.31). In the first version the line was "more than 0.3"
    and after that "more than 0.2", both moved after the gap was seen: the line is now the budget.

    This is not an independent test. Bates measured the pKa2 of phosphoric acid with cells that
    used these very buffers, and the conventional pH(S) differs from -log a(H+) by about
    0.01 by its own definition. The test shows that the solver and the activities together
    keep what the activity-free pH leaves out, which is 0.3 of a unit.
    """
    phosphate = [(1, "0.025"), (-1, "0.025"), (1, "0.05"), (-2, "0.025")]
    ions = [(z, quantity(m + " mol/kg")) for z, m in phosphate]
    free, strength = _buffer_ph(phosphoric_constants, ions, False)
    held, _ = _buffer_ph(phosphoric_constants, ions, True)
    carbonate = [(1, "0.025"), (-1, "0.025"), (1, "0.05"), (-2, "0.025")]
    ions_c = [(z, quantity(m + " mol/kg")) for z, m in carbonate]
    free_c, _ = _buffer_ph(carbonic_constants, ions_c, False)
    held_c, _ = _buffer_ph(carbonic_constants, ions_c, True)
    held_wide, _ = _buffer_ph(phosphoric_constants, ions, "with its error")
    held_c_wide, _ = _buffer_ph(carbonic_constants, ions_c, "with its error")
    return (
        strength == quantity("0.1 mol/kg")
        and agrees(held_wide, _PHOSPHATE_STANDARD)
        and agrees(held_c_wide, _CARBONATE_STANDARD)
        # Without activity coefficients the gap is over the whole budget: the standard's
        # own bound, and the bound of Davies' formula, added.
        and _gap(free, _PHOSPHATE_STANDARD) > _PHOSPHATE_STANDARD.error + _model_bound(held_wide)
        and _gap(free_c, _CARBONATE_STANDARD)
        > _CARBONATE_STANDARD.error + _model_bound(held_c_wide)
        and _reads(_gap(held, _PHOSPHATE_STANDARD), "0.011")
        and _reads(_gap(held_c, _CARBONATE_STANDARD), "0.009")
    )


# Mean activity coefficients of sodium chloride in water at 25 C by molality, Hamer and Wu, J. Phys.
# Chem. Ref. Data 1, 1047 (1972), table 16, which the CRC Handbook prints. Each is given to three
# digits, so each is taken as good to one unit of the last.
# Hamer and Wu 1972, table 16, NaCl
_NACL = {
    "0.001": measured("965(1)e-3", "hamer-wu-1972"),
    "0.005": measured("928(1)e-3", "hamer-wu-1972"),
    "0.01": measured("903(1)e-3", "hamer-wu-1972"),
    "0.05": measured("822(1)e-3", "hamer-wu-1972"),
    "0.1": measured("779(1)e-3", "hamer-wu-1972"),
    "0.2": measured("734(1)e-3", "hamer-wu-1972"),
    "0.5": measured("681(1)e-3", "hamer-wu-1972"),
    "1.0": measured("657(1)e-3", "hamer-wu-1972"),
}


@theorem
def the_slope_of_the_laws_is_the_one_of_debye_and_hueckel():
    """The slope A, from the permittivity of water, is 0.5097 and not typed in.

    The books give 0.509, 0.5108 at 25 C for the older value of the permittivity. The bound
    here, 0.0012, is the one that the measured permittivity of 78.41(3) leaves, as the library
    works it out (not as a number typed in here), and the two books' values are within it. The
    slope goes as the permittivity to the power -3/2, so 0.09 on 78.41 (three standard
    uncertainties) is 0.17%, and 0.00088 on 0.5097; the rest is the other constants in it.
    """
    slope = -log(_solutions.activity_coefficient(_MOLAL, 1, 1)) / log(10)
    return (
        _reads(slope, "0.5097")
        and agrees(slope, _printed("0.509"))
        and agrees(slope, _printed("0.5108"))
    )


@theorem
def ions_make_the_ionic_strength_by_their_charge_squared():
    """The two salts of a buffer, 0.025 mol/kg of K+ and H2PO4- and of 2 Na+ and HPO4--, make 0.1.

    A charge of two counts four times: 0.025 mol/kg of HPO4-- adds as much as 0.1 of one charge.
    """
    ions = [(z, quantity(m + " mol/kg")) for z, m in [(1, "0.025"), (-1, "0.025"), (1, "0.05")]]
    ions.append((-2, quantity("0.025 mol/kg")))
    return ionic_strength(ions) == quantity("0.1 mol/kg")


@theorem
def each_formula_holds_for_sodium_chloride_to_its_range_and_the_next_one_is_off():
    """Hamer and Wu's sodium chloride, from 0.001 to 1 mol/kg, against the three laws.

    The limiting law of `solutions` keeps to 0.006 mol/kg: it is 1.5% off at 0.01 and 11%
    off at 0.1, and refused past 0.006. Guentelberg's form holds to 0.1: 0.4% off at 0.01, 3.2%
    at 0.1, and 5.2% low at 0.2, where its range ends. Davies' holds to 0.2, 0.3% off at 0.1 and
    1.7% at 0.2, then is 7.7% high at 0.5 and 20% at 1 mol/kg. No law here reads the turn of
    sodium chloride past 0.5 mol/kg, where ions of both signs come close and the coefficient rises.
    """
    near = {m: g for m, g in _NACL.items() if m in ("0.001", "0.005", "0.01", "0.1")}
    holds = all(
        extended_debye_hueckel(g, quantity(m + " mol/kg"), 1, 1) for m, g in near.items()
    ) and all(
        davies(g, quantity(f"{m} mol/kg"), 1, 1) for m, g in {**near, "0.2": _NACL["0.2"]}.items()
    )

    # Past each range the law is refused, and the gap is as the docstring says.
    two_tenths, half, one = (quantity(f"{m} mol/kg") for m in ("0.2", "0.5", "1.0"))
    extended_gap = 1 - extended_coefficient(two_tenths, 1, 1) / _NACL["0.2"]
    davies_gaps = [
        davies_coefficient(i, 1, 1) / _NACL[m] - 1 for i, m in ((half, "0.5"), (one, "1.0"))
    ]
    return (
        holds
        and not extended_debye_hueckel.applies(_NACL["0.2"], two_tenths, 1, 1)
        and not davies.applies(_NACL["0.5"], half, 1, 1)
        # Each gap is over what the law itself claims: 4% for the extended law and 3% for Davies'
        # (the limits in the laws above, fixed from the range they claim and not from these gaps).
        and extended_gap > exact("4/100")
        and davies_gaps[0] > exact("3/100")
        and davies_gaps[1] > exact("3/100")
        # The gaps of the docstring, to its digits and the errors of the table.
        and _reads(extended_gap, "0.052")
        and _reads(davies_gaps[0], "0.077")
        and _reads(davies_gaps[1], "0.20")
    )


# Mean activity coefficients of MgSO4 in water at 25 C, as (ionic strength, coefficient): that is
# 0.25 and 0.5 mol/kg of the salt, as each ion has charge two and I is four times the molality.
# Miladinovic, Ninkovic, Todorovic, and Rard, J. Solution Chem. 2007, table 6, MgSO4
magnesium_sulfate_coefficients = [
    (quantity("1 mol/kg"), measured("1073(5)e-4", "miladinovic-2007")),
    (quantity("2 mol/kg"), measured("758(5)e-4", "miladinovic-2007")),
]


@theorem
def a_salt_of_two_charges_on_both_ions_is_far_from_every_formula():
    """MgSO4 at ionic strength 1 and 2 mol/kg has 0.107 and 0.076, and Davies says 0.39 and 1.07.

    That is 0.25 and 0.5 mol/kg of the salt, as each ion has charge two and I is four times that.
    The laws refuse a charge product of 4, and are right to: the formula is 3.6 times too high at
    an ionic strength of 1 and at 2 it is above 1, as its 0.3 I term takes over, where the
    measured coefficient keeps falling. Magnesium and sulfate pair in solution, which no cloud
    of ions can say. The values are the ones that Miladinovic, Ninkovic, Todorovic and Rard
    (J. Solution Chem., 2007, table 6, pure MgSO4) read from a Pitzer fit to their isopiestic
    measurements, and not single readings.
    """
    rows = magnesium_sulfate_coefficients
    first, second = rows
    return (
        all(not davies.applies(g, i, 2, 2) for i, g in rows)
        and all(not extended_debye_hueckel.applies(g, i, 2, 2) for i, g in rows)
        and davies_coefficient(*first[:1], 2, 2) / first[1] > 3
        and davies_coefficient(*second[:1], 2, 2) > 1
        and second[1] < first[1]
    )
