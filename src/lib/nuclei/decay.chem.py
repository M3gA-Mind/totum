"""Radioactive decay. Nobody can say when one nucleus will decay, only how likely it is."""

from totum import *

_constants = use("constants")
_dalton_energy = _constants.dalton * _constants.speed_of_light**2
_interactions = use("interactions")
_isotopes = use("isotopes")
_particles = use("particles")


def chance_to_survive(time, half_life):
    """The chance that one nucleus or particle has not decayed yet."""
    return exp(-log(2) * time / half_life)


def mean_life(half_life):
    """The average time before decay. Particle tables list this as the lifetime."""
    return half_life / log(2)


def activity(count_, half_life):
    """How many of them decay per unit of time."""
    return count_ / mean_life(half_life)


def age(remaining, half_life):
    """How long ago a sample was whole, from the fraction that is left."""
    return -log(remaining) / log(2) * half_life


@law
def exponential_decay(at_start, left, time, half_life):
    """The expected number left halves with every half-life.

    This is an average. A real sample strays from it by about the square root of the number.
    """
    return agrees(left, at_start * chance_to_survive(time, half_life))


def alpha_decay(isotope_):
    """The isotope left after a nucleus throws out a helium nucleus."""
    return _isotopes.nucleus(isotope_.protons - 2, isotope_.mass_number - 4)


def beta_decay(isotope_):
    """The isotope left after a neutron turns into a proton, an electron, and an antineutrino."""
    return _isotopes.nucleus(isotope_.protons + 1, isotope_.mass_number)


def alpha_energy(isotope_):
    """The energy that alpha decay releases. Decay needs it to be above zero."""
    helium = _isotopes.isotope(He, 4)
    return (isotope_.daltons - alpha_decay(isotope_).daltons - helium.daltons) * _dalton_energy


def beta_energy(isotope_):
    """The energy that beta decay releases, for neutral atoms.

    The new atom gains a proton and keeps an electron, so the electron is already counted.
    """
    return (isotope_.daltons - beta_decay(isotope_).daltons) * _dalton_energy


def positron_decay(isotope_):
    """The isotope left after a proton turns into a neutron, a positron, and a neutrino.

    Electron capture leaves the same one: a proton takes in an electron of the atom instead.
    """
    return _isotopes.nucleus(isotope_.protons - 1, isotope_.mass_number)


def capture_energy(isotope_):
    """The energy that electron capture releases, for neutral atoms."""
    return (isotope_.daltons - positron_decay(isotope_).daltons) * _dalton_energy


def positron_energy(isotope_):
    """The energy that positron decay releases, for neutral atoms.

    The new atom has an electron too many, and a positron is made, so this is less than capture
    releases by two electron masses.
    """
    return capture_energy(isotope_) - 2 * _particles.electron.mass * _constants.speed_of_light**2


def double_beta_energy(isotope_):
    """The energy released when two neutrons turn into protons at once."""
    after = _isotopes.nucleus(isotope_.protons + 2, isotope_.mass_number)
    return (isotope_.daltons - after.daltons) * _dalton_energy


_ENERGY = {
    "B-": beta_energy,
    "B+": capture_energy,
    "EC": capture_energy,
    "e+": positron_energy,
    "A": alpha_energy,
    "2B-": double_beta_energy,
}


def _recorded(isotope_, way):
    """This way to decay was measured, and so were the masses before and after."""
    if way not in isotope_.decays or way not in _ENERGY:
        return False
    try:
        return _ENERGY[way](isotope_).error >= 0
    except ChemError:
        return False


@law(when=_recorded)
def decay_goes_downhill(isotope_, way):
    """Nothing decays by itself unless that releases energy."""
    energy = _ENERGY[way](isotope_)
    return energy.most > 0


def in_chain(time, first_half_life, second_half_life):
    """How much of a second nuclide there is, when a pure first one decays into it (Bateman).

    The answer is a share of the number of nuclei at the start.
    """
    first, second = log(2) / first_half_life, log(2) / second_half_life
    return first / (second - first) * (exp(-first * time) - exp(-second * time))


_carbon = _isotopes.isotope(C, 14)


@theorem
def two_half_lives_leave_a_quarter():
    life = _carbon.half_life
    return exponential_decay(1000, 250, 2 * life, life)


@theorem
def radium_turns_into_radon():
    radium = _isotopes.isotope(Ra, 226)
    energy = alpha_energy(radium)
    return alpha_decay(radium).name == "Rn-222" and abs(energy - quantity("4.87 MeV")) < quantity(
        "0.02 MeV"
    )


@theorem
def carbon_14_turns_into_nitrogen():
    energy = beta_energy(_carbon)
    return beta_decay(_carbon).name == "N-14" and abs(energy - quantity("156.48 keV")) < quantity(
        "0.02 keV"
    )


@theorem
def beta_decay_is_a_neutron_decaying():
    """The same process that the `interactions` program allows for a free neutron."""
    p = _particles
    after = [p.proton, p.electron, p.antiparticle(p.electron_neutrino)]
    return _interactions.can_decay(p.neutron, after)


@theorem
def wood_with_a_quarter_of_its_carbon_14_is_about_11400_years_old():
    found = age(exact("0.25"), _carbon.half_life)
    return abs(found - quantity("11400 yr")) < quantity("200 yr")


@theorem
def a_gram_of_radium_decays_about_37_billion_times_a_second():
    """This was the original definition of the curie."""
    radium = _isotopes.isotope(Ra, 226)
    rate = activity(quantity("1 g") / radium.mass, radium.half_life)
    return abs(rate - quantity("36.6 GBq")) < quantity("0.6 GBq")


@theorem
def every_recorded_decay_goes_downhill():
    """All 2532 that can be checked against measured masses, without one exception."""
    every = [i for x in _isotopes.elements.values() for i in _isotopes.isotopes_of(x)]
    cases = [(i, way) for i in every for way in i.decays if decay_goes_downhill.applies(i, way)]
    return len(cases) == 2532 and all(decay_goes_downhill(*case) for case in cases)


@theorem
def potassium_40_decays_both_ways():
    """Its decay to argon fills the air with argon, and its decay to calcium is more common."""
    potassium = _isotopes.isotope(K, 40)
    return (
        beta_decay(potassium).name == "Ca-40"
        and positron_decay(potassium).name == "Ar-40"
        and potassium.decays["B-"] > potassium.decays["B+"]
        and abs(beta_energy(potassium) - quantity("1310.9 keV")) < quantity("0.5 keV")
    )


@theorem
def fluorine_18_gives_the_positrons_of_medical_scans():
    """The positrons carry up to 633.9 keV."""
    energy = positron_energy(_isotopes.isotope(F, 18))
    return abs(energy - quantity("633.9 keV")) < quantity("2 keV")


@theorem
def beryllium_7_can_capture_but_not_make_a_positron():
    """It has 862 keV to spend, and a positron with its electron would cost 1022 keV.

    A bare beryllium-7 nucleus, with no electrons to capture, therefore cannot decay.
    """
    beryllium = _isotopes.isotope(Be, 7)
    zero = quantity("0 eV")
    return positron_energy(beryllium) < zero < capture_energy(beryllium)


@theorem
def germanium_76_can_only_decay_by_two_steps_at_once():
    """One step would go uphill. Two go down by 2039 keV, after about 10^21 years."""
    germanium = _isotopes.isotope(Ge, 76)
    return beta_energy(germanium) < quantity("0 eV") and abs(
        double_beta_energy(germanium) - quantity("2039 keV")
    ) < quantity("1 keV")


@theorem
def a_chain_settles_to_equal_activities():
    """Radium makes radon as fast as radon decays, after about a month."""
    radium, radon = (_isotopes.isotope(*x).half_life for x in ((Ra, 226), (Rn, 222)))
    month = quantity("40 day")
    made = activity(in_chain(month, radium, radon), radon)
    left = activity(chance_to_survive(month, radium), radium)
    return exact("0.95") < made / left < exact("1.05")
