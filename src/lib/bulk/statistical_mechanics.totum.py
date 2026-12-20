"""How the behaviour of many particles follows from counting, in thermal equilibrium."""

from fractions import Fraction as _Fraction
from math import comb as _count
from math import factorial as _factorial

# Planck's constant, the speed of light, and Boltzmann's constant, which turns a
# temperature into an energy.
use("sources")
_constants = use("constants")
_counting = use("counting")
_h, _c, _k = _constants.planck, _constants.speed_of_light, _constants.boltzmann
_identical = use("identical_particles")
_isotopes = use("isotopes")


def boltzmann_ratio(energy_gap, temperature):
    """How much less likely a state is than one that lies lower by this energy."""
    return exp(-energy_gap / (_k * temperature))


def _square_lattice(correlation, coupling, temperature):
    """Square-lattice Ising spins with zero field, uniform nearest-neighbour coupling J > 0,
    and exterior spins fixed at +1, or the limit of growing boxes with that boundary.
    The absolute temperature T is positive and u = e^(-2J/kT) is at most 1/5.
    """
    return (
        coupling > quantity("0 J")
        and temperature > quantity("0 K")
        and boltzmann_ratio(2 * coupling, temperature) <= exact("1/5")
    )


@law(
    when=_square_lattice,
    source=(
        "Peierls, Math. Proc. Camb. Phil. Soc. 32, 477 (1936), doi:10.1017/S0305004100019174; "
        "Griffiths, Phys. Rev. 136, A437 (1964), doi:10.1103/PhysRev.136.A437"
    ),
)
def ising_low_temp_correlation(correlation, coupling, temperature):
    """The mean product of any two spins in a cold square Ising sheet is at least 1/2.

    Each unlike bond costs 2J above the aligned energy in the Hamiltonian
    H = -J sum(sigma_a sigma_b). Mark those bonds by edges on the dual lattice. Every
    dual vertex has even degree, so the edges decompose into simple cycles. A ray
    from a minus spin to the plus exterior crosses an odd number of marked edges,
    so at least one of those cycles encloses the spin. For any fixed cycle of
    length L, flipping every spin inside it is an injection that removes exactly L
    unlike bonds. Hence the probability that all its edges are marked is at most u^L.

    A cycle enclosing a site crosses its rightward ray at one of at most L/2
    positions, since its horizontal span is at most L/2. Take the first such edge,
    in either direction. There are at most three choices per step for L - 2
    more steps, and the last step must return to the start. Thus there are at most
    L * 3^(L-2) cycles of even length L >= 4. With r = 9 u^2, the single-site
    probability of a minus spin is at most (2/9) times the sum of k r^k for k >= 2,
    or (2/9) r^2 (2 - r) / (1 - r)^2. The counted geometric sum is checked in
    peierls_order. This upper bound is at most 1/8 in the stated range.

    Disagreement requires a minus spin at one of the sites, so its probability is
    at most 1/4. The mean product is one minus twice that probability. This
    estimate is uniform in the box and the choice of sites and therefore holds
    in the plus Gibbs state, the limit of those boxes with the two sites fixed.

    The checker proves the numerical bound on the sum and the step from the
    marginal probabilities to the pair bound. The contour and limit arguments
    above use the usual Peierls construction (Friedli and Velenik, The Ising Model,
    section 3.7.2, https://www.unige.ch/~velenik/smbook/Ising_Model.pdf).
    """
    return correlation >= exact("1/2")


_r = unknown("r")


@theorem
def the_cold_contour_sum_is_at_most_one_eighth():
    """The cycle count bounds the minus probability by 1/8 for every r = 9 u^2 <= 9/25."""
    with given(_r >= 0, _r <= exact("9/25")):
        # Clear 72 times the positive denominator of (2/9) r^2 (2 - r) / (1 - r)^2 <= 1/8.
        return show(16 * _r**2 * (2 - _r) <= 9 * (1 - _r) ** 2)


_pp, _pm, _mp, _mm = (unknown(name) for name in ("pp", "pm", "mp", "mm"))
_pair_correlation = unknown("pair_correlation")


@theorem
def the_minus_marginals_bound_the_mean_product():
    """The four joint probabilities give a mean product of at least 1/2.

    Each minus marginal is at most 1/8, even if the spins are dependent or coincide.
    """
    with given(
        _mm >= 0,
        _pm + _mm <= exact("1/8"),
        _mp + _mm <= exact("1/8"),
        _pp + _pm + _mp + _mm == 1,
        _pair_correlation == _pp + _mm - _pm - _mp,
    ):
        return show(_pair_correlation >= exact("1/2"))


@theorem
def the_pair_bound_is_for_the_cold_sheet():
    """At 10 meV the law covers 140 K and refuses 145 K."""
    coupling = quantity("10 meV")
    cold, warm = quantity("140 K"), quantity("145 K")
    half = exact("1/2")
    return (
        ising_low_temp_correlation(half, coupling, cold)
        and not ising_low_temp_correlation(half - exact("1/100"), coupling, cold)
        and not ising_low_temp_correlation.applies(half, coupling, warm)
    )


def places(mass_, temperature):
    """How many free particles of this mass fit into a volume before they crowd each other.

    One for each cube of the wavelength that its heat gives a particle.
    """
    # One over the square of the thermal wavelength; cubed, by taking its root,
    # it is per volume.
    square = 2 * pi * mass_ * _k * temperature / _h**2
    return square * sqrt(square)


def indistinguishable_partition(single_particle_partition, particles):
    """The classical partition sum of identical independent particles, Z1**N / N!.

    The Gibbs factor counts permutations as the same configuration. The sum applies in
    the dilute classical limit where quantum exchange corrections are negligible.
    """
    _counting.no_truth_values(single_particle_partition=single_particle_partition)
    if type(particles) is not int or particles < 0:
        raise ChemError("give a nonnegative whole particle count")
    if (
        not isinstance(single_particle_partition, (int, _Fraction, Quantity))
        or (
            isinstance(single_particle_partition, Quantity)
            and single_particle_partition.dimension != pi.dimension
        )
        or not single_particle_partition > 0
    ):
        raise ChemError("give a positive dimensionless single-particle partition sum")
    return exact(1) * single_particle_partition**particles / _factorial(particles)


def _quadratic_range(energy, stiffness, temperature):
    """Positive stiffness in energy units and positive absolute temperature."""
    return stiffness > quantity("0 J") and temperature > quantity("0 K")


@law(
    when=_quadratic_range,
    source=(
        "Arovas, Thermodynamics and Statistical Mechanics, §4.7, Ideal Gas Statistical Mechanics"
    ),
)
def quadratic_equipartition(energy, stiffness, temperature):
    """One separable classical term a q² on the whole real line has mean energy k T / 2.

    Express q in a chosen unit so that it is a dimensionless coordinate and a has
    energy units. For any positive a, rescaling the Gaussian Boltzmann integral gives Z proportional
    to beta**(-1/2), so -d(log Z)/d beta = 1/(2 beta). A certificate needs Gaussian
    scaling on the whole line and log derivatives of the resulting partition integral,
    beyond the exponential tails in #285. This derivation is open under #378.
    A coupled quadratic form uses its independent
    normal coordinates. A constrained coordinate or a quantum level is a different model.
    See Arovas, Thermodynamics and Statistical Mechanics, section 4.7.
    """
    return agrees(energy, _k * temperature / 2)


def _dilute_monatomic(amount, volume, mass_, temperature):
    return (
        amount > quantity("0 mol")
        and volume > quantity("0 m^3")
        and mass_ > quantity("0 kg")
        and temperature > quantity("0 K")
        and amount * _constants.avogadro < volume * places(mass_, temperature) / 100
    )


def sackur_tetrode(amount, volume, mass_, temperature):
    """The translational entropy of a dilute monatomic ideal gas, in the macroscopic limit.

    There are V / lambda³ single-particle states. Dividing Z1**N by N! and taking the
    leading Stirling term gives log Z per particle = 1 + log(V / (N lambda³)).
    The three momentum coordinates add 3/2 to S / (Nk). For equal temperature and
    number density, the entropy per particle is independent of the size of the sample.
    """
    if not _dilute_monatomic(amount, volume, mass_, temperature):
        raise ChemError(
            "give a positive gas state with fewer than 1 particle per 100 thermal cells"
        )
    cells = volume * places(mass_, temperature) / (amount * _constants.avogadro)
    return amount * _constants.gas_constant * (log(cells) + exact("5/2"))


def _entropy_range(entropy, amount, volume, mass_, temperature):
    """Positive amount, volume, particle mass and temperature, with fewer than one particle
    per 100 thermal cells.
    """
    return _dilute_monatomic(amount, volume, mass_, temperature)


@law(
    when=_entropy_range,
    source="Arovas, Thermodynamics and Statistical Mechanics, §4.8, Selected Examples",
)
def monatomic_entropy(entropy, amount, volume, mass_, temperature):
    """The macroscopic monatomic ideal-gas entropy is the Sackur-Tetrode expression.

    This is a classical, noninteracting model. The cutoff on occupation selects the
    dilute regime. It gives no bound on interactions or finite-size corrections.
    The certificate is open under #378. Finite products from #286 do not supply
    a Stirling limit for log(N!), and Gaussian integration goes beyond #285.
    See Arovas, Thermodynamics and
    Statistical Mechanics, section 4.8.
    """
    return agrees(entropy, sackur_tetrode(amount, volume, mass_, temperature))


def _mixing_range(change, left, right, volume_per_mole, mass_, temperature):
    """Both amounts are positive, at the same temperature and molar volume, and have
    fewer than one particle per 100 thermal cells.
    """
    return right > quantity("0 mol") and _dilute_monatomic(
        left, left * volume_per_mole, mass_, temperature
    )


@law(
    when=_mixing_range,
    source=(
        "Arovas, Thermodynamics and Statistical Mechanics, §2.12, Entropy of Mixing and the "
        "Gibbs Paradox"
    ),
)
def identical_gas_mixing(change, left, right, volume_per_mole, mass_, temperature):
    """Removing a partition between identical dilute gases adds no extensive entropy.

    Both sides and the combined volume have the same V/N and the same Sackur-Tetrode
    entropy per mole. The factor 1/N! is what turns log V into log(V/N) in the
    thermodynamic limit. Without it, doubling the volume at fixed density adds a
    spurious entropy of 2 n R log 2 for two equal amounts n. The certificate for
    taking this limit is open under #378. It needs a log-factorial limit beyond
    the finite products of #286.
    """
    before = sackur_tetrode(left, left * volume_per_mole, mass_, temperature) + sackur_tetrode(
        right, right * volume_per_mole, mass_, temperature
    )
    total = left + right
    after = sackur_tetrode(total, total * volume_per_mole, mass_, temperature)
    return agrees(change + before, after)


def parted(mass_, energy, temperature, states=1):
    """How many pairs stay apart for each that is bound, times the number per volume to meet.

    This is the balance of Saha: one * other / bound, where each is a number per volume. It is the
    same for an electron and an ion as for two nuclei. `energy` is what it takes to part them, and
    `states` counts those of both when free over those when bound. `mass_` is that of one on
    its own times the other over the mass of the bound pair, so nearly that of a light electron.
    """
    _counting.no_truth_values(states=states)
    return states * places(mass_, temperature) * boltzmann_ratio(energy, temperature)


def populations(levels, temperature):
    """The chance of each level. `levels` maps a name to its energy and its number of states."""
    # Each level weighs its Boltzmann factor once for each of its states; the
    # chances share 1.
    weights = {
        name: states * boltzmann_ratio(energy, temperature)
        for name, (energy, states) in levels.items()
    }
    total = sum(weights.values())
    return {name: weight / total for name, weight in weights.items()}


def mean_energy(levels, temperature):
    """The average energy of a system with these levels."""
    # Each level's energy, weighed by how likely it is.
    chances = populations(levels, temperature)
    return sum(chances[name] * energy for name, (energy, _) in levels.items())


def _states_at_a_temperature(chance_high, chance_low, energy_gap, temperature):
    """The temperature is above zero, and each chance is from 0 to 1."""
    return temperature > 0 * temperature and 0 <= chance_high <= 1 and 0 <= chance_low <= 1


@law(
    when=_states_at_a_temperature,
    source="Arovas, Thermodynamics and Statistical Mechanics, §4.4, Ordinary Canonical Ensemble",
)
def boltzmann_distribution(chance_high, chance_low, energy_gap, temperature):
    """In equilibrium, a state is less likely the more energy it has."""
    return agrees(chance_high, chance_low * boltzmann_ratio(energy_gap, temperature))


def entropy_of_count(ways):
    """The entropy of a state that can come about in equally likely ways (Boltzmann)."""
    return _k * log(ways)


def entropy(chances):
    """The entropy of states with these chances. Every chance must be above zero (Gibbs)."""
    return -_k * sum(chance * log(chance) for chance in chances)


def mean_square_speed(mass_, temperature):
    """The average squared speed of a molecule: each direction holds kT/2 of energy."""
    return 3 * _k * temperature / mass_


def mean_speed(mass_, temperature):
    """The average speed of a molecule."""
    return sqrt(8 * _k * temperature / (pi * mass_))


def likeliest_speed(mass_, temperature):
    """The speed at which molecules are most common."""
    return sqrt(2 * _k * temperature / mass_)


def speed_density(speed, mass_, temperature):
    """The chance per unit of speed that a molecule moves at this speed (Maxwell)."""
    # The number of directions grows with the speed squared; the Boltzmann
    # factor shrinks it.
    spread = mass_ / (2 * _k * temperature)
    return 4 * pi * sqrt(spread / pi) ** 3 * speed**2 * exp(-spread * speed**2)


def mode_energy(frequency, temperature):
    """The average energy of one mode of light or sound, above its lowest state (Planck)."""
    # A mode holds whole quanta of h times its frequency, as bosons with no cost
    # to make them.
    quantum = _h * frequency
    return quantum * _identical.mean_occupation(quantum, 0 * quantum, temperature, fermions=False)


def blackbody(wavelength, temperature):
    """The power a black surface gives off, per area and per unit of wavelength (Planck)."""
    return 2 * pi * _c / wavelength**4 * mode_energy(_c / wavelength, temperature)


def peak_wavelength(temperature):
    """Where a blackbody is brightest (Wien). The constant is from CODATA 2022."""
    return quantity("2.897771955e-3 m K") / temperature


def _a_black_surface(power, area, temperature):
    """The area and the temperature are above zero."""
    return area > 0 * area and temperature > 0 * temperature


@law(
    when=_a_black_surface,
    source="Arovas, Thermodynamics and Statistical Mechanics, §5.5, Photon Statistics",
)
def stefan_boltzmann(power, area, temperature):
    """A black surface gives off power in proportion to the fourth power of temperature."""
    return agrees(power, _constants.stefan_boltzmann * area * temperature**4)


def _quanta_at_equilibrium(level, average):
    """Count how 500 particles can share their quanta when each trade is reversible.

    A uniformly chosen particle gives one quantum to another uniformly chosen particle if the
    giver has one. Each trade between different states has the same probability as its reverse.
    All allocations can reach each other by moving one quantum at a time, and picking the same
    particle twice leaves the state as it was. So the allocations have a uniform stationary
    distribution, reached from any start. Count them by inserting 499 separators in the quanta.
    To fix the first particle's share, count the allocations of what is left to 499 particles.
    """
    _counting.no_truth_values(level=level, average=average)
    people = 500
    level, total = exact(level), people * exact(average)
    if level < 0 or total < 0 or level.denominator != 1 or total.denominator != 1:
        raise ChemError("the level and total energy must each be nonnegative whole quanta")
    if level > total:
        return exact(0)
    all_allocations = _count(int(total) + people - 1, people - 1)
    allocations_at_level = _count(int(total - level) + people - 2, people - 2)
    return exact(allocations_at_level) / all_allocations


@reduction(
    of=_quanta_at_equilibrium,
    tried=[(0, 1), (1, 1), (3, 1), (0, 4), (6, 4)],
    within=exact("0.03"),
)
def chance_of_quanta(level, average):
    """Particles that trade equal quanta at random settle to the Boltzmann distribution.

    Each quantum more is less likely by the same factor, whatever the particles started with.
    """
    _counting.no_truth_values(level=level)
    return (average / exact(1 + average)) ** level / (1 + average)


# Room temperature, the mass of a molecule of nitrogen made of two atoms of
# nitrogen-14, and a system with one low state and three states 0.05 eV above
# it.
_room = quantity("300 K")
_nitrogen = 2 * _isotopes.isotope(N, 14).mass
_levels = {"low": (quantity("0 eV"), 1), "high": (quantity("0.05 eV"), 3)}


@theorem
def two_levels_follow_the_distribution():
    """Each of the three high states is compared with the low one."""
    chances = populations(_levels, _room)
    return agrees(sum(chances.values()), 1) and boltzmann_distribution(
        chances["high"] / 3, chances["low"], quantity("0.05 eV"), _room
    )


@theorem
def random_trades_are_what_temperature_means():
    """The factor between levels is e^(-gap / kT), at the temperature with this average."""
    # At this temperature a mode with quanta of this size holds one quantum on
    # average.
    gap = quantity("0.02 eV")
    warm = gap / (_k * log(2))
    factor = chance_of_quanta(5, 1) / chance_of_quanta(4, 1)
    return agrees(mode_energy(gap / _h, warm) / gap, 1) and agrees(
        factor, boltzmann_ratio(gap, warm)
    )


@theorem
def thinly_spread_particles_all_follow_boltzmann():
    """Fermions and bosons in `identical_particles` both tend to this when states are sparse."""
    # A state 1 eV up at room temperature is very rarely filled.
    gap, level = quantity("1 eV"), quantity("0 eV")
    share = boltzmann_ratio(gap, _room)
    return all(
        abs(_identical.mean_occupation(gap, level, _room, fermions=kind) / share - 1)
        < exact("1e-16")
        for kind in (True, False)
    )


@theorem
def both_kinds_of_entropy_agree():
    """Gibbs's entropy of eight equal chances is Boltzmann's entropy of eight
    ways.
    """
    return agrees(entropy([exact("1/8")] * 8), entropy_of_count(8))


@theorem
def nitrogen_moves_at_about_480_metres_per_second():
    """At 300 K, a molecule of nitrogen in the air moves at 476 m/s on average,
    give or take 1.
    """
    return abs(mean_speed(_nitrogen, _room) - quantity("476 m/s")) < quantity("1 m/s")


@theorem
def the_likeliest_speed_is_the_peak():
    """Maxwell's spread of speeds is highest at the likeliest speed, and lower
    1% to either side.
    """
    peak = likeliest_speed(_nitrogen, _room)
    top = speed_density(peak, _nitrogen, _room)
    return all(
        speed_density(peak * exact(factor), _nitrogen, _room) < top for factor in ("0.99", "1.01")
    )


@theorem
def slow_modes_hold_kt_each():
    """Where quanta are small, the old classical answer returns."""
    # A radio wave at 1 MHz has quanta far smaller than kT at room temperature.
    energy = mode_energy(quantity("1 MHz"), _room)
    return abs(energy / (_k * _room) - 1) < exact("1e-6")


@theorem
def the_blackbody_peak_is_where_wien_says():
    """Planck's law is brightest at Wien's wavelength, and dimmer a thousandth
    to either side.
    """
    # The temperature of the surface of the Sun.
    hot = _constants.solar_effective_temperature
    peak = peak_wavelength(hot)
    top = blackbody(peak, hot)
    return all(blackbody(peak * exact(factor), hot) < top for factor in ("0.999", "1.001"))


@theorem
def adding_up_all_wavelengths_gives_stefan_boltzmann():
    """Add slices from 100 nm to 100 micrometres, each 3.5% wider than the last."""
    # Slices equal in the logarithm of the wavelength, each weighed at its
    # middle.
    hot, slices = _constants.solar_effective_temperature, 200
    step = log(1000) / slices
    widths = [quantity("100 nm") * exp((i + exact("1/2")) * step) for i in range(slices)]
    total = sum(blackbody(wavelength, hot) * wavelength * step for wavelength in widths)
    return abs(total / (_constants.stefan_boltzmann * hot**4) - 1) < exact("0.0001")


@theorem
def the_speeds_add_up_and_average_out():
    """Add slices of 10 m/s up to 4000 m/s, which hardly any molecule exceeds."""
    step = quantity("10 m/s")

    # The middle of each slice, and the chance of a speed in it.
    speeds = [(i + exact("1/2")) * step for i in range(400)]
    chances = [speed_density(speed, _nitrogen, _room) * step for speed in speeds]
    average = sum(s * c for s, c in zip(speeds, chances, strict=True))
    square = sum(s**2 * c for s, c in zip(speeds, chances, strict=True))
    tiny = exact("1e-6")
    return (
        abs(sum(chances) - 1) < tiny
        and abs(average / mean_speed(_nitrogen, _room) - 1) < exact("0.0001")
        and abs(square / mean_square_speed(_nitrogen, _room) - 1) < tiny
    )


@theorem
def one_unbounded_quadratic_coordinate_holds_half_kt():
    """Both a soft and a stiff classical coordinate hold k T / 2 at room temperature."""
    energy = _k * _room / 2
    return (
        quadratic_equipartition(energy, quantity("1 J"), _room)
        and quadratic_equipartition(energy, quantity("5 J"), _room)
        and not quadratic_equipartition.applies(energy, quantity("0 J"), _room)
    )


@theorem
def the_gibbs_factor_removes_macroscopic_entropy_of_mixing_identical_gases():
    """Identical gas at equal temperature and density keeps the same extensive entropy.

    Without the factorial, doubling the volume inside log Z1 would add 2 n R log 2.
    Subextensive fluctuations of the partition between the two sides are omitted in
    the macroscopic limit. Certification needs the factorial limit described at
    monatomic_entropy.
    """
    amount, volume, mass_ = quantity("1 mol"), quantity("1 m^3"), mass(Ar) * _constants.dalton
    first = sackur_tetrode(amount, volume, mass_, _room)
    no_change, molar_volume = quantity("0 J/K"), volume / amount
    return (
        indistinguishable_partition(3, 4) == exact("81/24")
        and monatomic_entropy(2 * first, 2 * amount, 2 * volume, mass_, _room)
        and identical_gas_mixing(no_change, amount, amount, molar_volume, mass_, _room)
        and not identical_gas_mixing.applies(
            no_change, amount, 0 * amount, molar_volume, mass_, _room
        )
        and not monatomic_entropy.applies(first, amount, quantity("1e-9 m^3"), mass_, _room)
    )


@theorem
def argon_entropy_at_its_normal_boiling_point():
    """The ideal-gas result is 129.21 J/(mol K), 0.41 above the calorimetric estimate.

    Paños and Pérez (2015), table 2, give 128.8 ± 0.3 J/(mol K) from heat capacities
    and phase-change heats, drawing on Flubacher, Leadbetter and Morrison (1961)
    and Finegold and Phillips (1969). The estimate assumes zero entropy for the
    crystal at absolute zero and uses tabulated second virial coefficients to
    convert to the ideal-gas state. It uses no Sackur-Tetrode entropy.
    https://doi.org/10.1088/0143-0807/36/5/055033
    """
    amount, temperature = quantity("1 mol"), quantity("87.3 K")
    volume = amount * _constants.gas_constant * temperature / quantity("1 atm")
    mass_ = mass(Ar) * _constants.dalton
    observation = measured("128.8(3) J/K", "panos-perez-2015")
    prediction = sackur_tetrode(amount, volume, mass_, temperature)
    return quantity("129.20 J/K") < prediction < quantity("129.22 J/K") and monatomic_entropy(
        observation, amount, volume, mass_, temperature
    )


@theorem
def a_temperature_above_zero_and_a_surface_with_an_area_are_needed():
    """No temperature, a chance of 2, and a surface with no area are refused."""
    gap, hot = quantity("0.1 eV"), quantity("300 K")
    watts, area = quantity("460 W"), quantity("1 m^2")
    return (
        boltzmann_distribution.applies(exact("1/4"), exact("3/4"), gap, hot)
        and stefan_boltzmann.applies(watts, area, hot)
        and not any(
            (
                boltzmann_distribution.applies(exact("1/4"), exact("3/4"), gap, 0 * hot),
                boltzmann_distribution.applies(exact(2), exact("3/4"), gap, hot),
                stefan_boltzmann.applies(watts, 0 * area, hot),
                stefan_boltzmann.applies(watts, area, -hot),
            )
        )
    )
