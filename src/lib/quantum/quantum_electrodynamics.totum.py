"""Light and charges at their deepest: every force between them is an exchange of photons.

The chance of any process comes from adding an amplitude for each way it can happen, drawn as
Feynman diagrams. Each extra photon costs a factor of about alpha / pi, or 1/430, so a few
diagrams give a very good answer. This is the most precisely tested theory there is.

The scattering formulas are worked out here from the matrices of `dirac`, with hbar and c
equal to 1, and the formulas are then used in ordinary units.
"""

_calculus = use("calculus")
_constants = use("constants")
_counting = use("counting")

# alpha, the fine structure constant, about 1/137: how strongly light and
# charges couple.
_alpha = _constants.fine_structure
_c, _hbar = _constants.speed_of_light, _constants.reduced_planck
_dirac = use("dirac")
_electromagnetism = use("electromagnetism")
_matrices = use("matrices")
_moments = use("magnetic_moments")
_particles = use("particles")
_electron, _muon, _tau = _particles.electron, _particles.muon, _particles.tau

# The energy of an electron at rest, m c^2, and the 4 by 4 unit matrix that
# Dirac's matrices act on.
_rest = _electron.mass * _c**2
_unit = _matrices.identity(4) * amplitude(1)

# The strength as measured from the recoil of atoms, which does not rest on this theory.
alpha_from_rubidium = 1 / measured("137.035999206(11)", "morel-2020")

# How much the magnetism of the electron exceeds g = 2, as (g - 2) / 2, and the
# same for the muon.
measured_anomaly = measured("1.15965218059(13)e-3", "fan-2023")
_CODATA_2022 = use("sources").codata_2022
muon_anomaly = measured("1.16592062(41)e-3", _CODATA_2022)

# What each order in alpha / pi adds. The first three are known exactly, by Schwinger, by
# Petermann and Sommerfield, and by Laporta and Remiddi. The fourth has 891 diagrams (Laporta
# 2017) and the fifth 12 672 (Volkov, PRD 110, 036001, 2024).
ANOMALY_TERMS = (
    exact("1/2"),
    exact("-0.328478965579193"),
    exact("1.181241456587"),
    exact("-1.912245764"),
    measured("5.891(61)", "volkov-2024"),
)

# Other particles, which come and go as pairs, add a little more. The quarks and the weak force
# are from Aoyama et al., PRD 97, 036001 (2018).
_QUARKS = measured("1.6927(120)e-12", "aoyama-2018")
_WEAK = measured("0.03053(23)e-12", "aoyama-2018")


def electron_anomaly(strength, orders=5):
    """How much the magnetism of the electron exceeds g = 2, as (g - 2) / 2."""
    _counting.no_truth_values(orders=orders)
    x = strength / pi
    return sum(term * x ** (n + 1) for n, term in enumerate(ANOMALY_TERMS[:orders]))


def heavy_pair_shift(strength, heavier):
    """The shift from pairs of a heavier particle in the photon: (alpha / pi)^2 times 1/45 of
    the squared ratio of masses."""
    return (strength / pi) ** 2 * (_electron.mass / heavier.mass) ** 2 / 45


# What pairs of quarks add to the strength at the mass of the Z boson, from experiments.
_QUARK_PAIRS = measured("0.02760(10)", "pdg-2025")


def strength_at(energy, quarks=_QUARK_PAIRS):
    """The strength of electricity at a high energy, up to the mass of the Z boson.

    Pairs from empty space hide part of every charge, and a hard collision gets inside that
    cloud. Each charged lepton adds a logarithm. The part of the quarks, `quarks`, is measured
    at the mass of the Z boson, so the answer holds there.
    """
    # Each lepton hides some charge: the logarithm of the energy over its rest
    # energy, squared, less 5/3.
    leptons = sum(
        log((energy / (x.mass * _c**2)) ** 2) - exact("5/3") for x in (_electron, _muon, _tau)
    )
    return _alpha / (1 - _alpha / (3 * pi) * leptons - quarks)


# The classical radius of the electron, alpha hbar / (m c), about 2.8 fm.
_classical_radius = _alpha * _hbar / (_electron.mass * _c)
thomson_area = 8 * pi / 3 * _classical_radius**2
"""How large an electron looks to soft light."""


def _dot(a, b):
    """The product of two four-vectors, with the signs of time and space from
    `dirac`."""
    return sum(s * x * y for s, x, y in zip(_dirac.METRIC, a, b, strict=True))


def _bar(matrix):
    """The partner of a matrix in the squared amplitude."""
    return _dirac.gamma[0] @ matrix.dagger @ _dirac.gamma[0]


def compton_diagrams(before, light, after, light_after, mass_):
    """The squared amplitude for light to bounce off an electron, from its two diagrams.

    The electron may take in the light first, or give out the new light first. This is averaged
    over spins at the start and summed at the end, and leaves out the factor e^4.
    """
    slash, gamma = _dirac.slash, _dirac.gamma

    # The electron in between carries p + k, or p - k' in the other order. Each
    # way is divided by how far that is from its mass: (p + k)^2 - m^2 = 2 p.k,
    # and (p - k')^2 - m^2 = -2 p.k'.
    middle = slash(tuple(a + b for a, b in zip(before, light, strict=True))) + _unit * mass_
    other = slash(tuple(a - b for a, b in zip(before, light_after, strict=True))) + _unit * mass_
    first, second = 2 * _dot(before, light), -2 * _dot(before, light_after)

    # The sums over the spins of the electron at the start and at the end.
    start, end = slash(before) + _unit * mass_, slash(after) + _unit * mass_

    # Join the indices of the two photons, with the signs of the metric: that
    # sums over the ways each photon can be polarized.
    total = exact(0)
    for j in range(4):
        for k in range(4):
            ways = gamma[j] @ middle @ gamma[k] / first + gamma[k] @ other @ gamma[j] / second
            sign = _dirac.METRIC[j] * _dirac.METRIC[k]
            total = total + (end @ ways @ start @ _bar(ways)).trace.re * sign
    return total / 4


def pair_diagram(first, second, out, out_other):
    """The squared amplitude for an electron and a positron to turn into a muon pair.

    One diagram, with masses left out, averaged and summed over spins, without the factor e^4.
    """
    slash, gamma = _dirac.slash, _dirac.gamma

    # The photon in between carries the momentum of both.
    whole = tuple(a + b for a, b in zip(first, second, strict=True))
    total = exact(0)

    # A trace for the electron and the positron, one for the muons, joined by
    # the photon.
    for j in range(4):
        for k in range(4):
            left = (slash(second) @ gamma[j] @ slash(first) @ gamma[k]).trace.re
            right = (slash(out) @ gamma[j] @ slash(out_other) @ gamma[k]).trace.re
            total = total + left * right * _dirac.METRIC[j] * _dirac.METRIC[k]
    return total / 4 / _dot(whole, whole) ** 2


def _light_scattered_by_an_electron(squared, before, after, cosine):
    """Both energies are above zero, and the cosine is from -1 to 1."""
    return before > 0 * before and after > 0 * after and -1 <= cosine <= 1


@law(
    when=_light_scattered_by_an_electron,
    source="O. Klein and Y. Nishina, Z. Phys. 52, 853 (1929), doi:10.1007/BF01366453",
)
def klein_nishina(squared, before, after, cosine):
    """Light of energy `before` leaves an electron with `after`, at an angle with this cosine."""
    return agrees(squared, 2 * (after / before + before / after - (1 - cosine**2)))


def muon_pair_area(energy):
    """The area within which an electron and a positron make a muon pair, at high energy."""
    if not energy > 10 * _muon.mass * _c**2:
        raise ChemError("this formula needs far more energy than two muons weigh")
    return 4 * pi * _alpha**2 * (_hbar * _c) ** 2 / (3 * energy**2)


def positronium_rates():
    """How often the two forms of positronium decay: opposite spins into 2 photons, aligned
    spins into 3. Each includes the first correction."""
    # The rest energy of the electron, as a rate.
    step = _rest / _hbar
    opposite = _alpha**5 / 2 * step * (1 - _alpha / pi * (5 - pi**2 / 4))

    # Aligned spins need three photons, and so one more factor of alpha.
    aligned = 2 * (pi**2 - 9) / (9 * pi) * _alpha**6 * step
    return opposite, aligned * (1 - exact("10.286606") * _alpha / pi)


def breaking_field():
    """The electric field that pulls electron pairs out of empty space (Schwinger)."""
    return _electron.mass**2 * _c**3 / (_constants.elementary_charge * _hbar)


def empty_space_pressure(gap):
    """The push between two bare mirrors, because fewer waves fit between them (Casimir)."""
    return pi**2 * _hbar * _c / (240 * gap**4)


@theorem
def the_magnetism_of_the_electron_matches_to_twelve_digits():
    """The strength comes from atoms of rubidium, and the result from one electron in a trap.

    Sixth-order pairs of muons, left out here, are below 10^-13.
    """
    # Add what the quarks, the weak force, and pairs of muons and of taus add.
    found = electron_anomaly(alpha_from_rubidium) + _QUARKS + _WEAK
    found = found + sum(heavy_pair_shift(alpha_from_rubidium, x) for x in (_muon, _tau))
    return abs(found - measured_anomaly) < exact("1.5e-12")


@theorem
def one_photon_already_gives_three_digits():
    """Schwinger's alpha / 2 pi, from 1948. Each order brings the answer closer."""
    misses = [abs(electron_anomaly(_alpha, n) - measured_anomaly) for n in (1, 2, 3)]
    return misses[0] < exact("2e-6") and misses[1] < misses[0] / 80 and misses[2] < misses[1] / 80


@theorem
def muons_feel_electron_pairs_more():
    """The difference from the electron at second order is ln(ratio) / 3 - 25/36 and small terms.

    With the third-order coefficient of 24.0505 (Aoyama et al. 2020), what is left of the
    measured value is about 7e-8, which is the work of the quarks.
    """
    # The terms that pairs of electrons add for the muon, which is about 207
    # times as heavy.
    ratio = _muon.mass / _electron.mass
    more = log(ratio) / 3 - exact("25/36") + pi**2 / (4 * ratio)
    x = _alpha / pi
    light = x / 2 + (ANOMALY_TERMS[1] + more) * x**2 + exact("24.0505") * x**3
    return exact("6e-8") < muon_anomaly - light < exact("8e-8")


@theorem
def two_diagrams_give_the_formula_of_klein_and_nishina():
    """For light of energy m, at a right angle and at two others. Every number is exact."""

    def holds(energy, cosine, sine):
        """Whether the two diagrams give Klein and Nishina for this energy, bent
        by this angle."""
        mass_ = exact(1)

        # The light keeps less energy after it bounces, the more so the more it
        # is bent (Compton).
        after = energy / (1 + energy / mass_ * (1 - cosine))

        # An electron at rest, and light along z. The light leaves in the plane
        # of x and z.
        before, light = (mass_, *(exact(0),) * 3), (energy, exact(0), exact(0), energy)
        light_after = (after, after * sine, exact(0), after * cosine)

        # What the electron carries away, which must still have the mass 1.
        left = tuple(a + b - c for a, b, c in zip(before, light, light_after, strict=True))
        squared = compton_diagrams(before, light, left, light_after, mass_)
        return _dot(left, left) == 1 and klein_nishina(squared, energy, after, cosine)

    return (
        holds(exact(1), exact(0), exact(1))
        and holds(exact(2), exact("3/5"), exact("4/5"))
        and holds(exact("1/3"), exact("-4/5"), exact("3/5"))
    )


@theorem
def one_diagram_gives_the_angles_of_muon_pairs():
    """The squared amplitude is 1 + cosine^2, which colliders see."""

    def holds(cosine, sine):
        """Whether one diagram gives 1 + cosine^2 for muons that leave at this
        angle."""
        # An electron and a positron meet head on along z, each with energy 1.
        # The muons leave back to back, at this angle to z.
        z, one = exact(0), exact(1)
        out, back = (one, sine, z, cosine), (one, -sine, z, -cosine)
        return pair_diagram((one, z, z, one), (one, z, z, -one), out, back) == 1 + cosine**2

    return holds(exact(0), exact(1)) and holds(exact("3/5"), exact("4/5"))


@theorem
def adding_up_every_angle_gives_the_whole_area():
    """The average of 1 + cosine^2 is 4/3, which is where the 4 pi / 3 comes from.

    At 10 GeV this is 0.87 billionths of a barn.
    """
    average = _calculus.integral(lambda x: 1 + x * x, exact(-1), exact(1)) / 2
    area = muon_pair_area(quantity("10 GeV"))

    # A barn, 1e-28 m^2, the unit of area for collisions.
    barn = quantity("1e-28 m^2")
    return agrees(average, exact("4/3")) and abs(area / barn - exact("0.868e-9")) < exact("1e-12")


@theorem
def the_thomson_area_matches_its_published_value():
    """The area of Thomson, from alpha and the mass of the electron, matches
    CODATA's."""
    return agrees(thomson_area, _constants.thomson_cross_section_codata)


@theorem
def electricity_is_stronger_up_close():
    """At the mass of the Z boson, 1 / alpha has fallen from 137.04 to about 128.96."""
    found = 1 / strength_at(_particles.z_boson.mass * _c**2)
    return abs(found - exact("128.96")) < exact("0.07")


@theorem
def positronium_lives_as_long_as_the_theory_says():
    """The two lives differ by a factor of over a thousand: 0.125 and 142 nanoseconds."""
    opposite, aligned = positronium_rates()

    # The two rates as measured.
    seen = (
        measured("7990.9(17) us^-1", "al-ramadhan-gidley-1994"),
        measured("7.0401(7) us^-1", "asai-2008"),
    )
    return abs(opposite / seen[0] - 1) < exact("0.0015") and (
        abs(aligned / seen[1] - 1) < exact("0.0015")
    )


@theorem
def empty_space_would_break_down_at_a_quintillion_volts_per_metre():
    """Over the length in which the light of an electron's mass fits, it gives that mass."""
    field = breaking_field()

    # The reduced Compton wavelength of the electron, hbar / (m c).
    length = _hbar / (_electron.mass * _c)
    return agrees(_constants.elementary_charge * field * length, _rest) and abs(
        field - quantity("1.323e18 V/m")
    ) < quantity("0.001e18 V/m")


@theorem
def empty_space_pushes_mirrors_together():
    """At a micrometre apart it is about a millipascal: like sunlight's push 290 times over."""
    push = empty_space_pressure(quantity("1 um"))

    # The intensity of sunlight at the Earth, 1361 watts per square metre.
    sunlight = _electromagnetism.light_pressure(quantity("1361 W m^-2"))
    return quantity("1.2 mPa") < push < quantity("1.4 mPa") and 280 < push / sunlight < 290


@theorem
def the_anomaly_is_the_one_in_magnetic_moments():
    """The anomaly measured here agrees with the g of the electron in
    `magnetic_moments`."""
    return agrees(_moments.electron_g / 2 - 1, measured_anomaly)


@theorem
def light_that_scatters_has_an_energy_and_the_cosine_of_an_angle():
    """An energy of zero, and a cosine above 1, are refused, and not found to fail."""
    one = exact(1)
    return klein_nishina.applies(one, one, one, exact("1/2")) and not any(
        klein_nishina.applies(one, *case)
        for case in ((0 * one, one, exact("1/2")), (one, one, exact(2)), (one, -one, one))
    )
