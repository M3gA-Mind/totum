"""Acids, bases, and water, in dilute solutions."""

from totum import *

_equilibrium = use("equilibrium")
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
acetic_constant = exact("1.8e-5")
hydrofluoric_constant = exact("6.4e-4")


def _log10(x):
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


@law
def water_ionizes(hydrogen, hydroxide, celsius=25):
    """In every dilute solution, H+ times OH- stays the same at a fixed temperature."""
    return agrees(hydrogen * hydroxide, water_constant(celsius) * _MOLAR**2)


def weak_acid_hydrogen(concentration, constant):
    """The H+ in a solution of a weak acid, from mass action. It leaves out water's own H+."""
    c = concentration / _MOLAR
    return (sqrt(constant**2 + 4 * constant * c) - constant) / 2 * _MOLAR


def _acid_beats_water(hydrogen, concentration, constant):
    """The acid makes at least a hundred times more H+ than water does."""
    return constant * concentration / _MOLAR > 10_000 * water_constant()


@law(when=_acid_beats_water)
def weak_acid(hydrogen, concentration, constant):
    """A weak acid splits only in part, until mass action is satisfied."""
    return agrees(hydrogen, weak_acid_hydrogen(concentration, constant))


def _enough_of_both(ph_, constant, acid, base):
    """Both forms are at least a hundred times more common than H+ and OH-."""
    hydrogen = hydrogen_at(ph_)
    hydroxide = water_constant() * _MOLAR**2 / hydrogen
    return all(x > 100 * y for x in (acid, base) for y in (hydrogen, hydroxide))


def buffer_ph(constant, acid, base):
    """The pH of a weak acid mixed with its base (Henderson-Hasselbalch)."""
    return -_log10(constant) + _log10(base / acid)


@law(when=_enough_of_both)
def buffer(ph_, constant, acid, base):
    """A mixture of a weak acid and its base fixes the pH by their ratio."""
    return agrees(ph_, buffer_ph(constant, acid, base))


_tenth = quantity("0.1 mol/L")


@theorem
def pure_water_has_a_ph_of_7_when_at_25_degrees():
    return abs(neutral_ph() - 7) < exact("0.01")


@theorem
def hot_water_is_neutral_at_a_lower_ph():
    return abs(neutral_ph(60) - exact("6.515")) < exact("0.001")


@theorem
def water_stays_balanced_in_a_strong_acid():
    return water_ionizes(_tenth, quantity("0.991e-13 mol/L"))


@theorem
def mass_action_holds_in_vinegar():
    """The weak acid formula agrees with `equilibrium`."""
    hydrogen = weak_acid_hydrogen(_tenth, acetic_constant)
    acid, base, proton = molecule(C * 2 + H * 4 + O * 2), ion(C * 2 + H * 3 + O * 2, -1), ion(H, 1)
    mixture = {acid: _tenth - hydrogen, base: hydrogen, proton: hydrogen}
    split = reaction(acid >> base + proton)
    return (
        weak_acid(hydrogen, _tenth, acetic_constant)
        and _equilibrium.mass_action(split, mixture, acetic_constant)
        and abs(ph(hydrogen) - exact("2.875")) < exact("0.001")
    )


@theorem
def very_dilute_acid_is_outside_the_rule():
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
    before = buffer_ph(acetic_constant, _tenth, _tenth)
    after = buffer_ph(acetic_constant, _tenth + added, _tenth - added)
    return (
        buffer(after, acetic_constant, _tenth + added, _tenth - added)
        and before - after < exact("0.1")
        and agrees(ph(added), 2)
    )


@theorem
def ten_times_more_base_adds_one_to_the_ph():
    """At equal amounts, the pH is the pK of the acid, here 4.745."""
    equal = buffer_ph(acetic_constant, _tenth, _tenth)
    return (
        agrees(buffer_ph(acetic_constant, _tenth, 10 * _tenth), equal + 1)
        and abs(equal - exact("4.745")) < exact("0.001")
        and agrees(ph(hydrogen_at(equal)), equal)
    )
