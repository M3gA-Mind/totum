"""Neutrinos that change from one kind into another as they fly.

The three kinds that are made with an electron, a muon, or a tau are not the three that have a
definite mass. Each is a mixture, and the parts drift out of step on the way, so a neutrino
made as one kind can be found as another. This shows that neutrinos have mass.
"""

use("sources")

_constants = use("constants")
_c, _hbar = _constants.speed_of_light, _constants.reduced_planck
_avogadro = _constants.avogadro
_m = use("matrices")
_superposition = use("superposition")
_weak = use("weak_force")

# Where the measured numbers come from: a global
# fit of many experiments, and one on the Sun.

# One square electronvolt, a unit for differences of squared masses.
_EV2 = quantity("1 eV^2")

# The three kinds, named for the charged lepton that each is made with.
KINDS = ("electron", "muon", "tau")

# The larger side of each published error is used.
share_12, share_23, share_13 = (
    measured(x, "nufit-6-0") for x in ("0.308(12)", "0.470(17)", "0.02215(58)")
)

# The phase that could tell matter from antimatter,
# given in degrees and turned into radians.
turn = measured("212(41)", "nufit-6-0") * pi / 180
small_step = measured("7.49(19)e-5 eV^2", "nufit-6-0")
"""The difference between the squares of the second and first mass, times c^4."""
large_step = measured("2.513(21)e-3 eV^2", "nufit-6-0")
"""The same for the third and first mass. Nobody knows yet whether the third is heaviest."""

# The best values without their errors, for the theorems that need exact
# numbers. The first mass is the zero that the steps are counted from.
_best = [exact(x) for x in ("0.308", "0.470", "0.02215")]
_steps = (quantity("0 eV^2"), quantity("7.49e-5 eV^2"), quantity("2.513e-3 eV^2"))


# The best value of the phase, in radians.
_TURN = exact(212) * pi / 180


def mixing(shares=_best, phase_=_TURN):
    """Which masses each kind is made of, from the squared sines and the phase."""
    s12, s23, s13 = (sqrt(x) for x in shares)
    return _weak.mixing_matrix(s12, s13, s23, phase_)


# The mixing with the best values, used unless another is given.
_matrix = mixing()


def chance(start, end, distance, energy, matrix=_matrix, steps=_steps, anti=False):
    """The chance that a neutrino made as one kind is found as another.

    Each mass is one path, and the three paths add as amplitudes. For antineutrinos, the mixing
    is the mirror image. This is for empty space, and for neutrinos near the speed of light.
    """
    a, b = KINDS.index(start), KINDS.index(end)

    # Each path goes out as one kind, flies with one mass,
    # and is caught as the other kind. A heavier mass turns
    # its phase faster, and the paths drift out of step.
    paths = []
    for k in range(3):
        out, back = matrix.rows[a][k], matrix.rows[b][k]
        out, back = (out, back.conjugate) if anti else (out.conjugate, back)
        paths.append(out * back * phase(-steps[k] * distance / (2 * energy * _hbar * _c)))
    return _superposition.chance(paths)


def swing_length(step, energy):
    """How far a neutrino flies until it is back to what it was."""
    return 4 * pi * energy * _hbar * _c / step


def matter_pull(energy, electrons):
    """What ordinary matter adds for electron neutrinos, as a difference of squared masses.

    `electrons` is their number per volume. Only this kind can swap places with an electron.
    """
    return 2 * sqrt(2) * _weak.fermi_constant * (_hbar * _c) ** 3 * electrons * energy


def in_matter(energy, electrons):
    """cos of twice the mixing angle inside matter, between the first two masses."""
    # In empty space, cos and sin^2 of twice the angle.
    # Matter shifts the first, and so the angle.
    along = 1 - 2 * _best[0]
    across = 4 * _best[0] * (1 - _best[0])
    pulled = along - matter_pull(energy, electrons) * (1 - _best[2]) / _steps[1]
    return pulled / sqrt(pulled**2 + across)


# The number of electrons in each cubic metre at the center of the Sun.
_SUN_CENTER = quantity("6.0e31 m^-3")


def from_the_sun(energy, electrons=_SUN_CENTER):
    """The chance that a neutrino from the Sun arrives as it was made.

    It is born where matter is dense and leaves so slowly that it stays in step with its
    surroundings. Over such a long way all swings average out (Mikheyev, Smirnov, Wolfenstein).
    The Sun has about 100 mol of electrons in each cubic centimetre at its center.
    """
    # The third mass hardly mixes, so it is
    # apart, and the first two share the rest.
    rest = 1 - _best[2]
    two_kinds = (1 + in_matter(energy, electrons) * (1 - 2 * _best[0])) / 2
    return rest**2 * two_kinds + _best[2] ** 2


def _a_flight(start, distance, energy):
    """The kind is electron, muon, or tau, the distance is not below zero, and the energy is above
    zero.
    """
    return start in KINDS and distance >= 0 * distance and energy > 0 * energy


@law(
    when=_a_flight,
    source=(
        "PDG 2025, Neutrino Masses, Mixing, and Oscillations, unitary mixing matrix, "
        "https://pdg.lbl.gov/2025/reviews/rpp2025-rev-neutrino-mixing.pdf"
    ),
)
def nothing_is_lost(start, distance, energy):
    """A neutrino is always found as one of the three kinds."""
    return agrees(sum(chance(start, end, distance, energy) for end in KINDS), 1)


@theorem
def three_kinds_always_add_up():
    """Every kind, on short, middle, and Earth-wide
    trips, is found as one of the three.
    """
    # A reactor, the T2K beam, and a trip through the whole Earth.
    trips = (("2 km", "4 MeV"), ("295 km", "600 MeV"), ("12742 km", "5 GeV"))
    return all(nothing_is_lost(kind, quantity(d), quantity(e)) for kind in KINDS for d, e in trips)


@theorem
def a_flight_has_no_negative_length_and_a_neutrino_has_energy():
    """A neutrino of another kind, a flight backwards, and one with no energy are refused."""
    far, energy = quantity("295 km"), quantity("600 MeV")
    return nothing_is_lost.applies("muon", far, energy) and not any(
        nothing_is_lost.applies(*case)
        for case in (("photon", far, energy), ("muon", -far, energy), ("muon", far, 0 * energy))
    )


@theorem
def a_neutrino_starts_as_what_it_is():
    """Before it has flown, a neutrino is certainly the kind it was made as."""
    here, energy = quantity("0 m"), quantity("1 GeV")
    return all(agrees(chance(a, b, here, energy), int(a == b)) for a in KINDS for b in KINDS)


@theorem
def without_mass_nothing_would_change():
    """So the change proves that at least two of the masses are not zero."""
    equal = (_steps[0],) * 3
    return agrees(chance("muon", "tau", quantity("295 km"), quantity("0.6 GeV"), steps=equal), 0)


@theorem
def with_two_kinds_it_is_one_sine():
    """The usual formula, sin^2(2 angle) sin^2(step L / 4 E), from the same matrix."""
    # Only the first two masses mix, and the phase is gone.
    two = mixing((_best[0], exact(0), exact(0)), exact(0))
    far, energy = quantity("60 km"), quantity("4 MeV")
    wave = sin(_steps[1] * far / (4 * energy * _hbar * _c)) ** 2
    return agrees(
        chance("electron", "muon", far, energy, two), 4 * _best[0] * (1 - _best[0]) * wave
    )


@theorem
def reactors_lose_a_few_percent_within_two_kilometres():
    """Daya Bay found this in 2012. At 180 km, as in KamLAND, four in five can be gone."""
    # Reactors make electron antineutrinos at a few MeV.
    near = chance("electron", "electron", quantity("1.65 km"), quantity("4 MeV"), anti=True)
    far = chance("electron", "electron", quantity("180 km"), quantity("3.6 MeV"), anti=True)
    return exact("0.91") < near < exact("0.94") and far < exact("0.22")


@theorem
def muon_neutrinos_vanish_under_japan():
    """The T2K beam flies 295 km at 0.6 GeV, and at that energy almost all turn into tau."""
    trip = (quantity("295 km"), quantity("0.6 GeV"))
    stay, tau, electron = (chance("muon", k, *trip) for k in ("muon", "tau", "electron"))
    return stay < exact("0.05") and tau > exact("0.85") and exact("0.03") < electron < exact("0.1")


@theorem
def from_below_half_are_missing():
    """Super-Kamiokande, 1998: from above, 15 km, they arrive. Through the Earth, many do not."""
    energy = quantity("1 GeV")
    above = chance("muon", "muon", quantity("15 km"), energy)

    # Neutrinos made in the air on the far side cross the Earth,
    # about 12000 km. The chance is averaged over a spread
    # of lengths, as a detector cannot tell them apart.
    lengths = [quantity("12000 km") + k * quantity("41 km") for k in range(12)]
    below = sum(chance("muon", "muon", x, energy) for x in lengths) / len(lengths)
    return above > exact("0.99") and exact("0.3") < below < exact("0.65")


@theorem
def the_sun_sends_fewer_than_expected():
    """Measured: 0.57(9) of the slow ones arrive as they were made, and 0.37(8) of the fast ones.

    Matter in the Sun makes the difference. This solved a riddle that had stood for 30 years.
    """
    # Slow neutrinos barely feel matter. Fast ones
    # are turned by it as they leave the Sun.
    slow, fast = from_the_sun(quantity("0.267 MeV")), from_the_sun(quantity("8.1 MeV"))
    return (
        agrees(slow, measured("0.57(9)", "borexino-2018"), within=exact("0.28"))
        and agrees(fast, measured("0.37(8)", "borexino-2018"), within=exact("0.25"))
        and slow > exact("0.5")
        and fast < exact("0.37")
    )


@theorem
def matter_turns_the_mixture():
    """The angle inside matter comes from a matrix: here its heavier state is checked."""
    energy, electrons = quantity("8 MeV"), quantity("6.0e31 m^-3")
    step, share = _steps[1], _best[0]
    along, across = 1 - 2 * share, 2 * sqrt(share * (1 - share))
    pull = matter_pull(energy, electrons) * (1 - _best[2]) / step
    one = amplitude(1)

    # The squared masses of the first two kinds
    # in matter, in units of the small step.
    moved = _m.Matrix([[one * (pull - along), one * across], [one * across, one * (along - pull)]])
    angle = in_matter(energy, electrons)
    heavy = _m.column(one * sqrt((1 - angle) / 2), one * sqrt((1 + angle) / 2))
    return angle < 0 < along and _m.is_eigenstate(
        moved, heavy, sqrt((along - pull) ** 2 + across**2)
    )


@theorem
def matter_and_antimatter_may_fly_differently():
    """With the best fit, muon neutrinos turn into electron ones more often than their opposites.

    The fit does not exclude that there is no difference, so this is a question, not a result.
    What is sure: a neutrino that stays as it is has the same chance as its opposite.
    """
    trip = (quantity("295 km"), quantity("0.6 GeV"))
    one, other = (chance("muon", "electron", *trip, anti=x) for x in (False, True))
    stay, also = (chance("muon", "muon", *trip, anti=x) for x in (False, True))

    # The difference between neutrinos and
    # antineutrinos, from the bias of the mixing.
    angles = [
        s * trip[0] / (4 * trip[1] * _hbar * _c) for s in (*_steps[1:], _steps[2] - _steps[1])
    ]
    expected = -16 * _weak.matter_bias(_matrix) * sin(angles[0]) * sin(angles[1]) * sin(angles[2])
    return (
        one > other
        and agrees(stay, also)
        and agrees(abs(one - other), abs(expected))
        and agrees(_weak.matter_bias(mixing(phase_=pi)), 0)
    )


@theorem
def at_least_one_neutrino_weighs_a_twentieth_of_an_electronvolt():
    """That is about ten million times less than an electron. The lightest may weigh nothing."""
    # The heaviest weighs at least the root of the large
    # step, even if the lightest weighs nothing.
    heaviest = sqrt(large_step)
    electron = use("particles").electron.mass * _c**2
    return (
        quantity("0.048 eV") < heaviest < quantity("0.052 eV") and electron > 9_000_000 * heaviest
    )


@theorem
def neutrinos_mix_far_more_than_quarks():
    """The largest entry outside the middle line is 0.04 for b quarks, and 0.7 for neutrinos."""
    ours, quarks = (sqrt(x.rows[1][2].probability) for x in (_matrix, _weak.quark_mixing))
    return ours > 10 * quarks
