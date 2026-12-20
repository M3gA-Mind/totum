"""The first minutes: how neutrons and protons were sorted, and why a quarter ended up as helium.

For the first second, weak reactions turned neutrons into protons and back faster than space
grew, so the two stayed in the balance of a Boltzmann factor. Then the reactions fell behind
the expansion, and neutrons mostly decayed, until photons were too few to break deuterium
apart. Nearly every neutron left was then locked into helium-4. The steps in time follow
neutrons and protons against light, electron pairs, and neutrinos, and put no helium share in
by hand. They give about 6% more helium than is seen. The cause is the crude rule for when
deuterium starts to form: `light_nuclei` uses the same neutrons and the same clock, follows each
reaction instead of that rule, and gets what is seen.
"""

from itertools import pairwise

from totum.numbers.units import middle

use("sources")

_beta = use("beta_spectrum")
_binding = use("binding")
_constants = use("constants")
_decay = use("decay")
_expansion = use("expansion")
_levels = use("hydrogen")
_isotopes = use("isotopes")
_particles = use("particles")

_c, _MEV, _SECOND = _constants.speed_of_light, quantity("1 MeV"), quantity("1 s")

# Where the measured numbers come from: the review of the Particle Data Group.
_PDG = "Particle Data Group, Review of Particle Physics 2024"

# Inside, energies are in MeV and times in seconds, as plain numbers.
_neutron_atom, _hydrogen, _deuterium = (
    _isotopes.nucleus(0, 1),
    _isotopes.isotope(H, 1),
    _isotopes.isotope(H, 2),
)

# The rest energy of an electron, also in MeV.
_rest = _particles.electron.mass * _c**2
_ME = _rest / _MEV

# Hydrogen atoms weigh less than a proton and electron by 13.6 eV, which beta decay counts.
# `_Q` is how much heavier a neutron is than a proton, in MeV.
_Q = (_decay.beta_energy(_neutron_atom) + _rest + _levels.energy(1, _hydrogen)) / _MEV

# B, the energy that binds a deuteron, from the masses of the atoms.
_dalton_energy = _constants.dalton * _c**2
_B = (_neutron_atom.daltons + _hydrogen.daltons - _deuterium.daltons) * _dalton_energy / _MEV

# The mean rest energy of a nucleon, the neutron's mean life in seconds, hbar in
# MeV s, and the Planck mass in MeV.
_NUCLEON = (_particles.neutron.mass + _particles.proton.mass) * _c**2 / 2 / _MEV
_TAU = _beta.neutron_mean_life / _SECOND
_HBAR = _constants.reduced_planck / (_MEV * _SECOND)
_PLANCK_MASS = sqrt(_constants.reduced_planck * _c / _constants.gravitational) * _c**2 / _MEV

# The weak strength, fixed by how fast a free neutron decays (Fermi's rule in `beta_spectrum`).
_STRENGTH = 1 / (_TAU * _beta.phase_space(_beta.neutron_limit) * _ME**5)

# The largest momentum that the electron of a decay can have, in MeV.
_MOST = sqrt(_Q**2 - _ME**2)

# 7 pi^4 / 120 is the sum of x^3 / (e^x + 1) over all x: the energy of fermions
# without mass. Then the units of energy, time, and plain numbers.
_SEVEN_120 = 7 * pi**4 / 120
_ENERGY, _TIME, _NONE = _MEV, _SECOND, quantity("1")


def _need_positive(unit, **named):
    """Refuse a temperature or a ratio that is zero or negative, or in the wrong unit."""
    for name, value in named.items():
        if not value > 0 * unit:
            shown = value.show("MeV") if unit is _ENERGY else value
            raise ChemError(f"the {name.replace('_', ' ')} must be above zero: it is {shown}")


def _is_families(families):
    """Whether this is a whole number of neutrino families, from 1 up."""
    return isinstance(families, int) and not isinstance(families, bool) and families >= 1


def _need_families(families):
    """Refuse a number of neutrino families that is not a whole number."""
    if not _is_families(families):
        raise ChemError(
            f"the number of neutrino families must be a whole number from 1 up: it is {families!r}"
        )


def _need_cooler_than_start(temperature):
    """Refuse a temperature below zero, or above where the steps start."""
    _need_positive(_ENERGY, temperature=temperature)
    if not temperature <= _START * _MEV:
        raise ChemError(
            f"the steps in time start at {_START} MeV, so the temperature must be at most that: "
            f"it is {temperature.show('MeV')}"
        )


# zeta(3), a constant of mathematics, to 16 digits.
_ZETA3 = Quantity.bounded(exact("1.2020569031595942"), pi.dimension, exact("1e-15"))

# The share of the mass in helium-4 that is seen, baryons per photon, and how
# much heavier a neutron is than a proton. The helium share is from equation 24.3 of
# the Big Bang Nucleosynthesis review, and the baryon ratio is from its first page.
observed_helium = measured("0.245(3)", "pdg-2024")
baryons_per_photon = measured("6.143(190)e-10", "pdg-2024")
# The neutron listing (rpp2024-list-n.pdf) cites CODATA 2018 for this mass difference.
mass_difference = measured("1.29333236(46) MeV", "pdg-2024")

# Lithium-7 per hydrogen atom: seen in old stars (equation 24.4), and what the other abundances
# lead to (section 24.5 of the same review).
lithium_seen = measured("1.6(3)e-10", "pdg-2024")
lithium_expected = measured("4.72(70)e-10", "pdg-2024")


# Sums over momentum run from 0 to 24 times the temperature, in 36 steps.
_STEPS, _REACH = 36, 24
_SPACING = exact(_REACH) / _STEPS
_GRID = [i * _SPACING for i in range(_STEPS + 1)]


def _simpson(values):
    """Simpson's rule over the grid of momenta."""
    odd, even = sum(values[1:-1:2]), sum(values[2:-1:2])
    return _SPACING / 3 * (values[0] + values[-1] + 4 * odd + 2 * even)


def _fermi(x):
    """How full a state of fermions is at energy x, in units of temperature."""
    return 1 / (exp(x) + 1)


def _plasma(t):
    """Electron pairs and neutrinos at a temperature of `t` MeV, worked out momentum by momentum.

    Returns the energy of the pairs as a share of what massless ones would hold, the temperature
    of the neutrinos, and three rates: how fast a neutron turns into a proton by meeting a
    neutrino or a positron, how fast it does so in any way, and how fast a proton turns back. The
    pairs are a gas of fermions. The neutrinos stopped meeting the rest, so their temperature
    follows from the entropy that the pairs gave to the light.

    There are three ways from a neutron to a proton, as it also decays on its own. Each has its
    reverse. What would come out is blocked if it is already there, and this slows the decay too.
    Light and neutrinos have their own heat, so the two directions do not balance exactly later on.
    """
    # z is the electron's mass in units of the temperature. Each momentum has
    # its energy, and its state is this full.
    z = _ME / t
    energy = [sqrt(p * p + z * z) for p in _GRID]
    seen = [_fermi(e) for e in energy]

    # The energy of the pairs, and their entropy, summed over momentum.
    share = _simpson([p * p * e * f for p, e, f in zip(_GRID, energy, seen, strict=True)])
    heat = _simpson(
        [
            p * p * (4 * e * e - z * z) / (3 * e) * f
            for p, e, f in zip(_GRID, energy, seen, strict=True)
        ]
    )
    entropy = 3 * heat / (4 * _SEVEN_120)

    # Neutrinos keep their entropy. The pairs gave theirs to the light as they
    # vanished, so the neutrinos are cooler by the cube root of this.
    neutrinos = t * exp(log((2 + exact("3.5") * entropy) / exact("5.5")) / 3)

    # A neutron and a neutrino become a proton and an electron, or the reverse.
    absorbed, given = [], []
    for u in _GRID:
        out = neutrinos * u + _Q
        often = out * sqrt(out * out - _ME**2) * (neutrinos * u) ** 2
        there, met = _fermi(out / t), _fermi(u)
        absorbed.append(often * met * (1 - there))
        given.append(often * there * (1 - met))

    # A neutron and a positron become a proton and an antineutrino, or the
    # reverse.
    meeting, parting = [], []
    for p, e, f in zip(_GRID, energy, seen, strict=True):
        out = t * e + _Q
        there = _fermi(out / neutrinos)
        meeting.append(p * p * out**2 * f * (1 - there))
        parting.append(p * p * out**2 * there * (1 - f))

    # A neutron decays to a proton, an electron, and an antineutrino, or all
    # three join.
    decays, joins = [], []
    for u in _GRID:
        # The electron that comes out has any momentum up to the most that the decay can give.
        p = u / _REACH * _MOST
        e = sqrt(p * p + _ME**2)
        often = p * p * (_Q - e) ** 2
        electrons, others = _fermi(e / t), _fermi((_Q - e) / neutrinos)
        decays.append(often * (1 - electrons) * (1 - others))
        joins.append(often * electrons * others)
    part = _MOST / _REACH

    # Neutron to proton by meeting something, and back by every way.
    rate = neutrinos * _simpson(absorbed) + t**3 * _simpson(meeting)
    back = neutrinos * _simpson(given) + t**3 * _simpson(parting) + part * _simpson(joins)
    return (
        share / _SEVEN_120,
        neutrinos,
        _STRENGTH * rate,
        _STRENGTH * (rate + part * _simpson(decays)),
        _STRENGTH * back,
    )


def _growth(t, pairs, neutrinos, families):
    """The rate of expansion in 1/s from the energy density, for the numbers of `_plasma`."""
    # Light counts 2, the pairs 7/2 times their share, and each neutrino family
    # 7/4, each times its temperature to the fourth.
    density = (
        pi**2 / 30 * ((2 + exact("3.5") * pairs) * t**4 + exact("1.75") * families * neutrinos**4)
    )

    # Friedmann: H = sqrt(8 pi G rho / 3), with G = 1 / (Planck mass)^2.
    return sqrt(8 * pi * density / 3) / (_PLANCK_MASS * _HBAR)


def _every_mode_rate(temperature, families):
    """Add up the energy of every mode of light, electron pairs, and neutrinos.

    The pairs are summed over momenta with their mass, and the neutrinos have the temperature
    that entropy leaves them. Then ask how fast space grows.
    """
    t = temperature / _MEV
    pairs, neutrinos, *_ = _plasma(t)
    return _growth(t, pairs, neutrinos, families) / _SECOND


def _pairs_are_all_or_nothing(temperature, families):
    """The temperature is from 100 eV up to 10 MeV, there is at least one neutrino family, and
    electron pairs are all still there or all gone: above 1.533 MeV or below 51.1 keV."""
    return (
        _is_families(families)
        and temperature >= _MEV / 10000
        and temperature < 10 * _MEV
        and (temperature > 3 * _rest or temperature < _rest / 10)
    )


@reduction(
    of=_every_mode_rate,
    when=_pairs_are_all_or_nothing,
    tried=[
        (quantity("3 MeV"), 3),
        (quantity("9.9 MeV"), 3),
        (quantity("1.54 MeV"), 1),
        (quantity("2 MeV"), 4),
        (quantity("50 keV"), 3),
        (quantity("30 keV"), 2),
        (quantity("100 eV"), 3),
    ],
    within=exact("0.01"),
)
def radiation_rate(temperature, families):
    """How fast space grows when light, neutrinos, and electron pairs fill it (Friedmann).

    It counts 2 states of light, 2 for each neutrino family weighted by 7/8, and 4 for the
    electron pairs while they are as light as the rest. Once they are gone, the neutrinos are
    cooler than the light by (4/11)^(1/3).

    Approximate: the gap is at most 0.5% at the edges of the range (0.47% at 1.54 MeV with 10
    families), and 0.0002 less with 4 times as many momenta in the raw sum.
    The range starts at 100 eV: at 10 eV the raw sum cannot run (an exponential of 1e5 is too
    large to compute), so nothing was compared below 100 eV. At 100 eV the gap is 0, because
    there are no pairs left to count. It stops at 10 MeV because muons (106 MeV) are in
    nature's count and not in the raw physics, so past it the comparison would no longer be one
    with nature.
    """
    hot = temperature > _rest
    pairs = exact("7/2") if hot else 0

    # The neutrinos' temperature to the fourth, next to that of the light.
    cool = 1 if hot else exp(4 * log(exact("4/11")) / 3)
    count = 2 + pairs + exact("7/4") * families * cool
    t = temperature / _MEV

    # Friedmann: H = sqrt(8 pi^3 g / 90) T^2 / (Planck mass).
    return sqrt(8 * pi**3 * count / 90) * t**2 / (_PLANCK_MASS * _HBAR) / _SECOND


def _every_neutrino_and_positron(temperature):
    """Count every neutrino and positron a neutron can meet, with blocking and electron mass."""
    t = temperature / _MEV
    return _plasma(t)[2] / _SECOND


def _heavy_electrons_do_not_matter(temperature):
    """The temperature is from 1 MeV, twice the electron's mass, so electrons are light, up to
    10 MeV, before muons."""
    return _MEV <= temperature < 10 * _MEV


@reduction(
    of=_every_neutrino_and_positron,
    when=_heavy_electrons_do_not_matter,
    tried=[
        (quantity("1 MeV"),),
        (quantity("2 MeV"),),
        (quantity("4 MeV"),),
        (quantity("9.9 MeV"),),
    ],
    within=exact("0.09"),
)
def weak_rate(temperature):
    """How fast one neutron turns into a proton by meeting neutrinos and positrons.

    With electrons counted as light: 4 K T^3 (12 T^2 + 6 Q T + Q^2), where Q is the mass
    difference of neutron and proton and K the weak strength. The decay of the neutron itself
    is not in it. Approximate: to 9% at 1 MeV, and to 6% above 3 MeV. The formula is the one for
    Boltzmann statistics. Counting neutrinos and positrons as fermions alone takes off 4.4% at
    1 MeV and 3.0% at 10 MeV, blocking of the particles that come out about 2.5% more, and the
    electron mass the rest near 1 MeV. The strength K is right: it gives the neutron's mean
    life, with Fermi's rule in `beta_spectrum`.

    At 1 MeV the gap is 8.3% (8.7% with its own bound), under the 9% allowed; it falls to 5.6%
    by 10 MeV. The momentum sum of the raw physics moves it by under 0.05% with 4 times as many
    steps. It stops at 10 MeV for the same reason as `radiation_rate`: muons.
    """
    t = temperature / _MEV
    return 4 * _STRENGTH * t**3 * (12 * t**2 + 6 * _Q * t + _Q**2) / _SECOND


# The steps in time: from 5 MeV down to 1/20 MeV in 60 steps, each the same
# factor cooler. The table of them is filled once.
_START, _FLOOR, _COUNT = 5, exact("1/20"), 60
_COOLING = exp(-log(_START / _FLOOR) / _COUNT)
_table = []


def _nodes():
    """The plasma at 61 temperatures from 5 MeV down to 50 keV, each a little cooler."""
    if not _table:
        t = exact(_START)
        for _ in range(_COUNT + 1):
            _table.append((t, *_plasma(t)))
            t = t * _COOLING
    return _table


def _march(families, stop):
    """Follow neutrons and protons from 5 MeV down to `stop` MeV. Returns share and seconds.

    Each step takes the time that the expansion needs to cool the neutrinos by one step, and
    works out how far a neutron share moves toward its balance, if the weak rates stay at the
    average of the two ends.
    """
    nodes = _nodes()

    # It starts in balance at 5 MeV, at the age 1 / (2 H) of a universe of
    # light.
    t, pairs, neutrinos, *_ = nodes[0]
    share = 1 / (1 + exp(_Q / t))
    seconds = 1 / (2 * _growth(t, pairs, neutrinos, families))
    here = nodes[0]
    for there in [*nodes[1:], None]:
        # The last step ends at `stop`.
        if there is None or middle(there[0]) < stop:
            there = (stop, *_plasma(stop))
            last = True
        else:
            last = False
        (t1, p1, n1, _, out1, back1), (t2, p2, n2, _, out2, back2) = here, there

        # The time of the step. Neutrinos cool as 1 / size, so it is the log of
        # their cooling over H, by trapezoids.
        slow = 1 / _growth(t1, p1, n1, families) + 1 / _growth(t2, p2, n2, families)
        seconds += log(n1 / n2) * slow / 2

        # The share moves towards its balance, at the mean of the two rates.
        out, back = (out1 + out2) / 2, (back1 + back2) / 2
        target = back / (out + back)
        share = target + (share - target) * exp(-(out + back) * log(n1 / n2) * slow / 2)
        if last:
            return share, seconds
        here = there
    return share, seconds


def neutron_share(temperature, families):
    """The share of baryons that are neutrons when the plasma has cooled to this temperature.

    Starts from the balance at 5 MeV and follows weak reactions, neutron decay, and expansion
    in 60 steps in time, with `families` kinds of neutrino. It is a plain number, because steps
    in time have no bound on their error. Four times as many steps take off 0.4% at 1 MeV, and
    under 0.1% by 0.2 MeV.
    """
    _need_families(families)
    _need_cooler_than_start(temperature)
    return middle(_march(families, middle(temperature / _MEV))[0])


def age_at(temperature, families):
    """The seconds since the start that it takes to cool to this temperature."""
    _need_families(families)
    _need_cooler_than_start(temperature)
    return middle(_march(families, middle(temperature / _MEV))[1]) * _SECOND


def conditions(temperature, families):
    """What the plasma is like at this temperature, at any from 10 keV to 10 MeV.

    Gives the temperature of the neutrinos, how fast space grows, how fast one neutron turns into a
    proton, and how fast one proton turns back. `decays` is the part where a neutron decays with
    nothing to meet. At 200 keV that is 11% slower than for a free one, as some of the room for
    its electron and neutrino is taken.
    """
    _need_families(families)
    if not _MEV / 100 <= temperature <= 10 * _MEV:
        raise ChemError(
            f"the temperature must be from 10 keV to 10 MeV: it is {temperature.show('MeV')}"
        )
    t = middle(temperature / _MEV)
    pairs, neutrinos, met, out, back = _plasma(t)
    return thing(
        "plasma",
        neutrinos=middle(neutrinos) * _MEV,
        growth=middle(_growth(t, pairs, neutrinos, families)) / _SECOND,
        into_protons=middle(out) / _SECOND,
        into_neutrons=middle(back) / _SECOND,
        decays=middle(out - met) / _SECOND,
    )


def photon_crowd(temperature):
    """How many photons of light in balance there are per volume at this temperature."""
    _need_positive(_ENERGY, temperature=temperature)
    return 2 * _ZETA3 / pi**2 * (temperature / (_constants.reduced_planck * _c)) ** 3


def photons_above_threshold(temperature, ratio):
    """How many photons per baryon are energetic enough to split a deuteron.

    Light in balance has 2 zeta(3) / pi^2 photons in each (kT / hbar c) cubed, and the share
    above energy B is (x^2 + 2 x + 2) e^-x of a cubed temperature over pi^2, for x = B / kT.
    `ratio` is baryons per photon.
    """
    _need_positive(_ENERGY, temperature=temperature)
    _need_positive(_NONE, baryons_per_photon=ratio)
    return _tail(_B * _MEV / temperature, ratio)


def _tail(x, ratio):
    """Photons per baryon above the energy x times kT, for this ratio."""
    return (x * x + 2 * x + 2) * exp(-x) / (2 * _ZETA3 * ratio)


def bottleneck_temperature(ratio):
    """The temperature where photons that can split a deuteron fall to one per baryon.

    It is found for the middle of the bounds on `ratio` and has none of its own. A ratio that is
    9% off, as the measured one may be, moves it by 0.4% (82.08 to 82.69 keV).
    """
    _need_positive(_NONE, baryons_per_photon=ratio)

    # x = B / kT is between 10 and 40.
    low, high = exact(10), exact(40)
    if not middle(_tail(high, ratio)) < 1 < middle(_tail(low, ratio)):
        raise ChemError(
            "the baryons per photon must be from 3e-15 to 2e-3, where the search for the "
            f"temperature can reach it: it is {ratio}"
        )

    # Halve the range 40 times.
    for _ in range(40):
        x = (low + high) / 2
        low, high = (x, high) if middle(_tail(x, ratio)) > 1 else (low, x)
    return _B * _MEV / low


def helium_share(families, ratio):
    """The share of baryons in helium-4 once deuterium can survive, as 2 n / (n + p).

    Neutrons follow `neutron_share` down to the bottleneck temperature, and each pairs with a
    proton. Approximate: 6% above the helium that is seen (0.260 against 0.245). The rule for the
    bottleneck is at fault, and not the weak rates or the clock. With those, `light_nuclei` gets
    0.242 from the reactions themselves. A deuteron survives a photon
    bath once fewer than one photon per baryon can split it, but then deuterium is only 0.2% of
    the neutrons (Saha balance), and neutrons are captured over the next minute as it builds up.
    At 75 keV the share would be 0.247, and at 70 keV 0.237.
    Steigman (arXiv:0712.1100) has element building start only once it is cooler
    than about 80 keV. The rule is not tuned to that: it is the one in the review.
    Corrections to the weak rates, from radiation, the recoil of nucleons, and neutrinos that are
    still warmed a little, are left out. They would not help, as together they raise the helium, by
    1.84% (Pitrou et al., arXiv:1909.12046, Table 2).

    The bound of `ratio` is not carried: it moves the bottleneck by 0.4% (see
    `bottleneck_temperature`). The share has no bound for its steps in time either: 60 steps give
    0.2598, and 240 give 0.2599.
    """
    return 2 * neutron_share(bottleneck_temperature(ratio), families)


def freeze_out_temperature(families):
    """The temperature where the weak rate of the steps in time falls to the expansion rate."""
    _need_families(families)
    nodes = _nodes()

    def margin(node):
        """How far the weak rate is ahead of the expansion, as a logarithm."""
        t, pairs, neutrinos, rate, *_ = node
        return middle(log(rate / _growth(t, pairs, neutrinos, families)))

    # Between the two nodes where it falls behind, on a line in the logarithms.
    for here, there in pairwise(nodes):
        a, b = margin(here), margin(there)
        if b < 0:
            return here[0] * exp(log(there[0] / here[0]) * a / (a - b)) * _MEV
    raise ChemError("the weak rate never fell behind the expansion in the table")


def deuterium_per_neutron(temperature, ratio, protons):
    """How many deuterons there are for each neutron if deuterium were in balance (Saha).

    `protons` is the share of baryons that are protons, and `ratio` is baryons per photon at that
    time. It was higher than today until the last electron pairs had warmed the light: by a fifth at
    100 keV, and a tenth at 82 keV. Neutron, proton, and deuteron share one chemical balance, which
    weighs spin states (3 for the deuteron, 2 each for the others) and the energy B that binds it,
    against the room that free ones have.
    """
    _need_positive(_ENERGY, temperature=temperature)
    _need_positive(_NONE, baryons_per_photon=ratio)
    if not 0 <= protons <= 1:
        raise ChemError(
            f"the share of baryons that are protons must be from 0 to 1: it is {protons}"
        )
    t = temperature / _MEV

    # The room that each nucleon has, and the baryons per volume.
    room = 4 * pi / (_NUCLEON * t)
    baryons = ratio * 2 * _ZETA3 / pi**2 * t**3

    # Spin states, 3 over 2 times 2, and the binding, exp(B / kT).
    return protons * baryons * exact("3/4") * room * sqrt(room) * exp(_B / t)


def _in_touch(ratio, temperature, families):
    """The weak reactions are at least 20 times faster than the expansion.

    Only asked where both of their formulas hold: above 2 MeV, with the electron pairs all there.
    """
    return (
        radiation_rate.applies(temperature, families)
        and weak_rate.applies(temperature)
        and weak_rate(temperature) > 20 * radiation_rate(temperature, families)
    )


@law(
    when=_in_touch,
    source=(
        "PDG 2025, Big-Bang Nucleosynthesis, §24, n/p = exp(-Q/T), "
        "https://pdg.lbl.gov/2025/reviews/rpp2025-rev-bbang-nucleosynthesis.pdf"
    ),
)
def balance_of_neutrons_and_protons(ratio, temperature, families):
    """While weak reactions win over the expansion, neutrons per proton is e^(-Q/kT) (Boltzmann).

    Q is the mass difference of the neutron and proton. Approximate: to 3% where the weak rate
    is 20 times the expansion, and worse closer to freeze-out, as the ratio then lags behind.
    The steps in time deviate by 2.3% to 2.6% at the edge of the range for 2, 3, 4, and 10
    families, and by 1.3% to 1.4% at 3 MeV. The 3% is set above the first of these, and not
    from a theory.
    """
    expected = exp(-mass_difference / temperature)
    return abs(ratio - expected) < expected * 3 / 100


def _nucleons_are_slow(deuterons, temperature, ratio):
    """The temperature and baryons per photon are above zero, the deuterons are not negative,
    and the temperature is under a tenth of the rest energy of a nucleon."""
    return (
        deuterons >= 0
        and ratio > 0
        and temperature > 0 * _MEV
        and temperature * 10 < _NUCLEON * _MEV
    )


@law(
    when=_nucleons_are_slow,
    source=(
        "PDG 2025, Big-Bang Nucleosynthesis, §24, photo-dissociation delays deuterium, "
        "https://pdg.lbl.gov/2025/reviews/rpp2025-rev-bbang-nucleosynthesis.pdf"
    ),
)
def photons_hold_deuterium_back(deuterons, temperature, ratio):
    """While a photon per baryon can split deuterons, they are under a hundredth of the neutrons.

    `deuterons` is the number per neutron that `deuterium_per_neutron` gives for the
    temperature and baryons per photon in `ratio`.
    """
    return photons_above_threshold(temperature, ratio) < 1 or deuterons < exact("1/100")


def _deuterium_survives(helium, neutrons_per_proton, temperature, ratio):
    """The temperature and baryons per photon are above zero, neutrons per proton are not
    negative, and fewer than one photon per baryon can split a deuteron."""
    return (
        neutrons_per_proton >= 0
        and ratio > 0
        and temperature > 0 * _MEV
        and photons_above_threshold(temperature, ratio) < 1
    )


@law(
    when=_deuterium_survives,
    source=(
        "PDG 2025, Big-Bang Nucleosynthesis, §24, the helium-4 abundance from counting "
        "neutrons, https://pdg.lbl.gov/2025/reviews/rpp2025-rev-bbang-nucleosynthesis.pdf"
    ),
)
def neutrons_end_up_in_helium(helium, neutrons_per_proton, temperature, ratio):
    """Nearly every neutron ends in helium-4, so its share of baryons is 2 n / (n + p).

    Left over are deuterium, helium-3, and lithium, together a few parts in 100,000 by number
    of baryons. The mass fraction is a little less than this baryon fraction, by the binding:
    28.3 MeV of the 3756 MeV of four free nucleons, 0.75%. The 1% allowed covers that, and the
    measured helium's own bound is added to it by `agrees`.
    """
    return agrees(helium, 2 * neutrons_per_proton / (1 + neutrons_per_proton), within=exact("0.01"))


def _ratio(temperature, families=3):
    """Neutrons per proton from the steps in time."""
    share = neutron_share(temperature, families)
    return share / (1 - share)


@theorem
def a_neutron_outweighs_a_proton_by_1_2933_megaelectronvolts():
    """From the masses in `nuclides` and `decay`, against the Particle Data Group's value."""
    return agrees(_Q * _MEV, mass_difference)


@theorem
def the_neutron_life_in_the_nuclide_table_is_the_one_in_the_particle_tables():
    """NUBASE gives 609.8 s as the half-life, so 879.8 s as the mean life, against 878.4 s."""
    found = _decay.mean_life(_neutron_atom.half_life)
    return agrees(found, _beta.neutron_mean_life)


@theorem
def a_deuteron_is_bound_by_2_23_megaelectronvolts():
    """The Particle Data Group quotes 2.23 MeV, and `binding` gives the same for the masses."""
    freed = _binding.energy_released([_neutron_atom, _hydrogen], [_deuterium])
    return abs(_B * _MEV - quantity("2.23 MeV")) < quantity("0.006 MeV") and agrees(
        freed, _B * _MEV
    )


@theorem
def weak_reactions_hold_the_balance_at_3_megaelectronvolts_and_not_at_0_3():
    """At 3 MeV the steps in time give the Boltzmann factor. At 0.3 MeV they are 15 times over."""
    t = quantity("3 MeV")
    late = quantity("0.3 MeV")

    # How far over the Boltzmann factor the steps are at 0.3 MeV.
    lag = _ratio(late) / exp(-mass_difference / late)
    return (
        balance_of_neutrons_and_protons(_ratio(t), t, 3)
        and not balance_of_neutrons_and_protons.applies(_ratio(late), late, 3)
        and not balance_of_neutrons_and_protons(2 * _ratio(t), t, 3)
        and 12 < lag < 18
        and balance_of_neutrons_and_protons(_ratio(quantity("2.5 MeV")), quantity("2.5 MeV"), 3)
        and balance_of_neutrons_and_protons(_ratio(quantity("2.2 MeV"), 2), quantity("2.2 MeV"), 2)
        and not balance_of_neutrons_and_protons.applies(
            _ratio(quantity("2.2 MeV")), quantity("2.2 MeV"), 3
        )
        and not balance_of_neutrons_and_protons.applies(_ratio(t), t, 0)
        and not balance_of_neutrons_and_protons.applies(_ratio(t), -t, 3)
    )


@theorem
def the_weak_rate_falls_behind_near_0_7_megaelectronvolts_and_sooner_with_more_families():
    """The review puts freeze-out at about 1 MeV, and says more neutrino families make it sooner."""
    few, many = freeze_out_temperature(2), freeze_out_temperature(4)
    mid = freeze_out_temperature(3)
    return quantity("0.6 MeV") < mid < quantity("1 MeV") and few < mid < many


@theorem
def deuterium_waits_until_the_photons_are_few():
    """It takes 82 keV, not the 100 keV of the review's rough count, which leaves out the tail."""
    ratio, rough = baryons_per_photon, quantity("0.1 MeV")
    opens = bottleneck_temperature(ratio)

    # The review's rough count, B / ln(1 / ratio), without the tail.
    crude = _B * _MEV / log(1 / ratio)
    return (
        quantity("0.080 MeV") < opens < quantity("0.085 MeV")
        and photons_above_threshold(opens * exact("0.98"), ratio) < 1
        and photons_above_threshold(opens * exact("1.02"), ratio) > 1
        and abs(crude - rough) < quantity("0.007 MeV")
        and photons_above_threshold(rough, ratio) > 1
        and photons_above_threshold(quantity("0.05 MeV"), ratio) < 1
    )


@theorem
def photons_hold_deuterium_back_until_the_temperature_falls():
    """Balanced deuterium is rare above 0.08 MeV, and would outnumber neutrons by 0.06 MeV."""
    ratio = baryons_per_photon
    cases = [quantity("0.2 MeV"), quantity("0.1 MeV")]

    # A share of protons of 6/7, as when n/p is 1/7.
    low = deuterium_per_neutron(quantity("0.06 MeV"), ratio, exact("6/7"))
    return (
        all(
            photons_hold_deuterium_back(deuterium_per_neutron(t, ratio, exact("6/7")), t, ratio)
            for t in cases
        )
        and not photons_hold_deuterium_back(1, quantity("0.1 MeV"), ratio)
        and not photons_hold_deuterium_back.applies(1, quantity("200 MeV"), ratio)
        and low > 1
    )


@theorem
def a_seventh_neutron_for_every_proton_makes_a_quarter_helium():
    """The review counts n/p of about 1/7 and gets 0.25, against the 0.245 that is seen."""
    helium = 2 * exact("1/7") / (1 + exact("1/7"))
    cool = quantity("0.05 MeV")
    return (
        neutrons_end_up_in_helium(observed_helium, exact("1/7"), cool, baryons_per_photon)
        and helium == exact("1/4")
        and not neutrons_end_up_in_helium(observed_helium, exact("1/3"), cool, baryons_per_photon)
        and not neutrons_end_up_in_helium.applies(
            observed_helium, exact("1/7"), quantity("0.2 MeV"), baryons_per_photon
        )
    )


@theorem
def the_steps_in_time_give_6_percent_more_helium_than_is_seen():
    """0.260 against 0.245 +- 0.003. The two disagree by more than the bounds allow.

    The 6% is the size of the gap between the found share and the middle of the measured one (the
    bound of 3 standard errors is 3.7%, and the bound of the measured baryons per photon is not
    carried through the search for the bottleneck). Only that size is meant by `over`. The window
    of 3% to 7% was set around the program's own result after it was known, to notice if the steps
    change; it is not an outside figure. The result was 5.3% then, and is 6.0% since the decay of
    neutrons is slowed by electrons and neutrinos that are in the way.
    The steps in time give 0.2598 with 60 steps, 0.2599 with 120, and 0.2599 with 240.
    """
    found = helium_share(3, baryons_per_photon)
    over = (found - middle(observed_helium)) / middle(observed_helium)
    return not agrees(found, observed_helium) and exact("0.03") < over < exact("0.07")


@theorem
def the_helium_share_depends_on_how_long_deuterium_takes_to_build_up():
    """At 82 keV deuterium is 0.2% of the neutrons, and at 70 keV over a tenth.

    If helium starts at the first, it ends at 0.260, and at the second at 0.237. The rule cannot say
    which, and the gap is over five times the error of what is seen. So it takes the reactions
    themselves, as in `light_nuclei`, to say how much helium there is.
    """
    ratio = baryons_per_photon
    opens, later = bottleneck_temperature(ratio), quantity("0.070 MeV")
    first, last = (deuterium_per_neutron(t, ratio, exact("6/7")) for t in (opens, later))

    # How much the helium changes between the two.
    gap = 2 * (neutron_share(opens, 3) - neutron_share(later, 3))
    return (
        first < exact("1/100")
        and last > exact("1/10")
        and gap > 5 * middle(observed_helium.error / 3)
    )


@theorem
def each_neutrino_family_adds_about_0_013_helium():
    """The review gives 0.013 for each. Here 2, 3, and 4 families give 0.245, 0.260, and 0.272."""
    two, three, four = (helium_share(n, baryons_per_photon) for n in (2, 3, 4))
    return two < three < four and abs((four - two) / 2 - exact("0.013")) < exact("0.001")


@theorem
def from_0_1_megaelectronvolts_to_the_bottleneck_neutrons_only_decay():
    """The share falls as `decay` says for a neutron, and the bottleneck is at about 3 minutes."""
    opens = bottleneck_temperature(baryons_per_photon)
    early = quantity("0.1 MeV")

    # The time from 0.1 MeV to the bottleneck, and the share of neutrons that
    # survive it.
    wait = age_at(opens, 3) - age_at(early, 3)
    left = neutron_share(opens, 3) / neutron_share(early, 3)
    expected = _decay.chance_to_survive(wait, _neutron_atom.half_life)
    three_minutes = quantity("175 s") < age_at(opens, 3) < quantity("195 s")
    return abs(left / expected - 1) < exact("0.01") and wait > quantity("50 s") and three_minutes


@theorem
def this_epoch_is_far_outside_the_range_of_the_expansion_of_today():
    """Distances were a billionth of today's, and the pairs and light are what set the rate."""
    t = bottleneck_temperature(baryons_per_photon)

    # The size of the universe then: today's temperature over that one.
    size = _expansion.background_temperature * _constants.boltzmann / t
    rate = radiation_rate(quantity("3 MeV"), 3)

    # Light, electron pairs, and three neutrino families count as 43/4.
    energy = pi**2 / 30 * exact("43/4") * quantity("3 MeV") ** 4
    energy = energy / (_constants.reduced_planck * _c) ** 3
    return (
        size < exact("1e-8")
        and not _expansion.friedmann.applies(rate, size)
        and agrees(_expansion.critical_density(rate) * _c**2, energy)
    )


@theorem
def the_two_formulas_fail_outside_their_ranges():
    """Electron pairs half gone, at 0.3 MeV, change the rate by 38%, and the weak rate by 40%.

    The rate of expansion is also refused just under 1.533 MeV (1.51 MeV) and under 100 eV.
    """
    t = quantity("0.3 MeV")
    return (
        radiation_rate.applies(quantity("1.534 MeV"), 3)
        and not radiation_rate.applies(quantity("1.51 MeV"), 3)
        and not radiation_rate.applies(quantity("50 eV"), 3)
        and not radiation_rate.applies(t, 3)
        and radiation_rate.gap(t, 3) > exact("0.3")
        and not weak_rate.applies(t)
        and weak_rate.gap(t) > exact("0.3")
    )


@theorem
def lithium_is_three_times_scarcer_than_the_other_abundances_say():
    """An open problem. The stars give 1.6e-10 per hydrogen, against 4.7e-10 expected.

    Nothing here explains it, and nothing here works lithium out: the number expected is the
    review's, from a full network of nuclear reactions.

    The bounds of 3 standard errors (0.7 to 2.5, and 2.6 to 6.8) do not meet, so the two
    disagree. They are too wide to decide a factor of 3, so that is only the ratio of the middles,
    2.95, and "three times" names its size.
    """
    seen, expected = lithium_seen, lithium_expected
    return not agrees(seen, expected) and exact("2.8") < middle(expected) / middle(seen) < exact(
        "3.2"
    )


@theorem
def the_photon_count_above_the_threshold_is_the_tail_of_the_blackbody_curve():
    """Adding up u^2 / (e^u - 1) from x outward, 400 steps, gives the same as the formula.

    One baryon per photon is used, so that the bound of the measured ratio, which would be in both
    sides, does not swamp the comparison of the two sums. The 1e-4 is the gap that the 400 steps
    leave, which is about 4e-7 here (400 and 800 steps differ by that), with room.
    """
    # One baryon per photon, at 0.1 MeV.
    ratio = exact(1)
    temperature = quantity("0.1 MeV")
    x = _B * _MEV / temperature

    # Simpson's rule from x to x + 40, in 400 steps.
    step = exact(40) / 400
    values = [(x + i * step) ** 2 / (exp(x + i * step) - 1) for i in range(401)]
    total = step / 3 * (values[0] + values[-1] + 4 * sum(values[1::2]) + 2 * sum(values[2:-1:2]))
    counted = total / (2 * _ZETA3 * ratio)
    formula = photons_above_threshold(temperature, ratio)
    return abs(counted / formula - 1) < exact("1e-4")
