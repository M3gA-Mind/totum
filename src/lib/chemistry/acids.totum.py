"""Acids, bases, and water, in dilute solutions."""

# The general law of mass action, which the theorem
# about vinegar holds this program against.
_equilibrium = use("equilibrium")

# One mole per litre, a mole being 6.022e23 of anything. Concentrations
# in pH and in the constants below are counted in this unit.
_MOLAR = quantity("1 mol/L")

# The ionization constant of water by temperature in degrees Celsius, from OpenStax,
# Chemistry 2e, appendix E.
_WATER = {
    0: exact("0.112e-14"),
    25: exact("0.991e-14"),
    60: exact("9.311e-14"),
    100: exact("56.23e-14"),
}

# Ionization constants at 25 degrees Celsius, from the same book, appendix H.
# Acetic acid, CH3COOH, the acid of vinegar.
acetic_constant = exact("1.8e-5")

# Hydrofluoric acid, HF, from the same appendix. It is a weak acid too,
# but splits more than acetic acid does.
hydrofluoric_constant = exact("6.4e-4")


def _log10(x):
    """The logarithm of x in base 10, which pH is written in."""
    return log(x) / log(10)


def water_constant(celsius=25):
    """The product of the H+ and OH- concentrations in any dilute solution."""
    if celsius not in _WATER:
        raise ChemError(f"the constant of water is listed only at {sorted(_WATER)} degrees")
    return _WATER[celsius]


def ph(hydrogen):
    """The acidity of a solution, from its concentration of H+."""
    return -_log10(hydrogen / _MOLAR)


def hydrogen_at(ph_):
    """The concentration of H+ at a pH."""
    return exp(-ph_ * log(10)) * _MOLAR


def neutral_ph(celsius=25):
    """The pH at which H+ and OH- are equally common."""
    return -_log10(water_constant(celsius)) / 2


def _a_listed_temperature(hydrogen, hydroxide, celsius=25):
    """The temperature is one of those that the table of the constant of water lists, and both
    concentrations are above zero.
    """
    return celsius in _WATER and hydrogen > 0 * hydrogen and hydroxide > 0 * hydroxide


@law(
    when=_a_listed_temperature,
    source="OpenStax Chemistry 2e, §14.2, pH and pOH (ion product of water)",
    source="OpenStax Chemistry 2e, §14.2, pH and pOH (ion product of water)",
)
def water_ionizes(hydrogen, hydroxide, celsius=25):
    """In every dilute solution, H+ times OH- stays the same at a fixed temperature."""
    return agrees(hydrogen * hydroxide, water_constant(celsius) * _MOLAR**2)


def weak_acid_hydrogen(concentration, constant):
    """The H+ in a solution of a weak acid, from mass action. It leaves out water's own H+."""
    c = concentration / _MOLAR

    # Mass action says x^2 / (c - x) = K for x of H+,
    # so x is the positive root of x^2 + K x - K c = 0.
    return (sqrt(constant**2 + 4 * constant * c) - constant) / 2 * _MOLAR


def _acid_beats_water(hydrogen, concentration, constant):
    """The acid makes at least a hundred times more H+ than water does."""
    return constant * concentration / _MOLAR > 10_000 * water_constant()


@law(
    when=_acid_beats_water,
    source="OpenStax Chemistry 2e, §14.3, Relative Strengths of Acids and Bases",
    source="OpenStax Chemistry 2e, §14.3, Relative Strengths of Acids and Bases",
)
def weak_acid(hydrogen, concentration, constant):
    """A weak acid splits only in part, until mass action is satisfied."""
    return agrees(hydrogen, weak_acid_hydrogen(concentration, constant))


def _enough_of_both(ph_, constant, acid, base):
    """Both forms are at least a hundred times more common than H+ and OH-."""
    hydrogen = hydrogen_at(ph_)

    # OH- follows from H+, since their product is the constant of water.
    hydroxide = water_constant() * _MOLAR**2 / hydrogen
    return all(x > 100 * y for x in (acid, base) for y in (hydrogen, hydroxide))


def buffer_ph(constant, acid, base):
    """The pH of a weak acid mixed with its base (Henderson-Hasselbalch)."""
    return -_log10(constant) + _log10(base / acid)


@law(
    when=_enough_of_both,
    source="OpenStax Chemistry 2e, §14.6, Buffers (Henderson-Hasselbalch equation)",
    source="OpenStax Chemistry 2e, §14.6, Buffers (Henderson-Hasselbalch equation)",
)
def buffer(ph_, constant, acid, base):
    """A mixture of a weak acid and its base fixes the pH by their ratio."""
    return agrees(ph_, buffer_ph(constant, acid, base))


# A tenth of a mole per litre, the strength most theorems below use.
_tenth = quantity("0.1 mol/L")


@theorem
def pure_water_has_a_ph_of_7_when_at_25_degrees():
    """Pure water at 25 degrees has a pH within 0.01 of 7.

    The familiar 7 follows from the measured constant of water alone.
    """
    return abs(neutral_ph() - 7) < exact("0.01")


@theorem
def hot_water_is_neutral_at_a_lower_ph():
    """At 60 degrees water splits more, so
    neutral water has a pH of 6.515, not 7.

    Neutral means equal H+ and OH-, and not pH 7, once the temperature changes.
    """
    return abs(neutral_ph(60) - exact("6.515")) < exact("0.001")


@theorem
def water_stays_balanced_in_a_strong_acid():
    """In 0.1 M strong acid, OH- falls to 0.991e-13 M,
    and H+ times OH- is still the constant.
    """
    return water_ionizes(_tenth, quantity("0.991e-13 mol/L"))


@theorem
def mass_action_holds_in_vinegar():
    """The weak acid formula agrees with `equilibrium`."""
    hydrogen = weak_acid_hydrogen(_tenth, acetic_constant)

    # Acetic acid, C2H4O2, splits into acetate, C2H3O2-, and a proton, H+.
    acid, base, proton = molecule(C * 2 + H * 4 + O * 2), ion(C * 2 + H * 3 + O * 2, -1), ion(H, 1)

    # Each molecule that splits leaves one
    # acetate and one H+, and one acid fewer.
    mixture = {acid: _tenth - hydrogen, base: hydrogen, proton: hydrogen}
    split = reaction(acid >> base + proton)

    # The formula, the general law of mass
    # action, and a pH of 2.875 must all agree.
    return (
        weak_acid(hydrogen, _tenth, acetic_constant)
        and _equilibrium.mass_action(split, mixture, acetic_constant)
        and abs(ph(hydrogen) - exact("2.875")) < exact("0.001")
    )


@theorem
def very_dilute_acid_is_outside_the_rule():
    """At 1e-8 M, acetic acid makes too little H+
    next to water's own for the rule to judge.

    The weak acid formula leaves water out,
    so its range refuses such a solution.
    """
    dilute = quantity("1e-8 mol/L")
    return not weak_acid.applies(dilute, dilute, acetic_constant)


@theorem
def a_very_dilute_buffer_is_outside_the_rule():
    """At pH 4.8 there would be more free H+ than acid to hold it."""
    dilute = quantity("1e-5 mol/L")
    return not buffer.applies(exact("4.8"), acetic_constant, dilute, dilute)


@theorem
def a_buffer_resists_acid():
    """The same acid that takes pure water to pH 2 moves this buffer by less than 0.1."""
    added = quantity("0.01 mol/L")

    # Equal acid and acetate, then the strong acid
    # turns 0.01 M of acetate into acetic acid.
    before = buffer_ph(acetic_constant, _tenth, _tenth)
    after = buffer_ph(acetic_constant, _tenth + added, _tenth - added)

    # The last line is the same acid in pure water, which gives pH 2.
    return (
        buffer(after, acetic_constant, _tenth + added, _tenth - added)
        and before - after < exact("0.1")
        and agrees(ph(added), 2)
    )


@theorem
def ten_times_more_base_adds_one_to_the_ph():
    """At equal amounts, the pH is the pK of the acid, here 4.745."""
    equal = buffer_ph(acetic_constant, _tenth, _tenth)

    # The pH moves by the log of the ratio of base to acid, and log10(10) is 1.
    return (
        agrees(buffer_ph(acetic_constant, _tenth, 10 * _tenth), equal + 1)
        and abs(equal - exact("4.745")) < exact("0.001")
        and agrees(ph(hydrogen_at(equal)), equal)
    )


@theorem
def water_is_asked_only_at_listed_temperatures_and_amounts():
    """A temperature that the table does not list, and a concentration of none, are refused."""
    return (
        water_ionizes.applies(_tenth, quantity("0.991e-13 mol/L"))
        and not water_ionizes.applies(_tenth, quantity("0.991e-13 mol/L"), 37)
        and not water_ionizes.applies(_tenth, quantity("0 mol/L"))
        and not water_ionizes.applies(quantity("0 mol/L"), quantity("0.991e-13 mol/L"))
    )
