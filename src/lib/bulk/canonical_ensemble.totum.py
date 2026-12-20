"""Canonical and grand-canonical equilibrium for finite lists of supplied microstates.

For state energies E and absolute temperature T, the partition sum adds exp(-E / (k T))
over the microstates. The weights give the mean energy U. Helmholtz energy is -k T log(Z),
and entropy follows from F = U - T S. Pressure is the negative volume slope of F. Repeated
energy entries describe distinct states.
In the grand ensemble, each state also has a particle count N and its weight uses E - μN.

The sums are bounded numerical evaluations. Normalized quantities and potentials
require a relative sum bounded away from zero. The entropy relation is certified with log Z
as an input. Pressure and mean-energy certificates need differentiation through indexed sums.
Source: Daniel Arovas, Thermodynamics and Statistical Mechanics, sections 4.4 and 4.5.
https://phys.libretexts.org/Bookshelves/Thermodynamics_and_Statistical_Mechanics/Book%3A_Thermodynamics_and_Statistical_Mechanics_(Arovas)/04%3A_Statistical_Ensembles/4.04%3A_Ordinary_Canonical_Ensemble_(OCE)
"""

_constants = use("constants")
_counting = use("counting")
_statistical = use("statistical_mechanics")


def _distribution(microstates, temperature, *, relative=False):
    """Check the positive-temperature finite ensemble and calculate all state weights."""
    thermal_energy = _constants.boltzmann * temperature
    if not thermal_energy > quantity("0 J"):
        raise ChemError("a canonical ensemble needs a positive absolute temperature")
    energies = tuple(microstates)
    if not energies:
        raise ChemError("give a canonical ensemble at least one microstate")
    if not all(_energy(energy) for energy in energies):
        raise ChemError("give each microstate an energy in energy units")
    # Ratios and logarithms can factor out a common Boltzmann weight. Shift by an
    # exact lower bound so no relative exponent is positive and uncertainty stays
    # on the individual energies.
    origin = quantity("0 J")
    if relative:
        origin = Quantity(min(energy.least for energy in energies), origin.dimension)
    gaps = tuple(energy - origin for energy in energies)
    weights = tuple(_statistical.boltzmann_ratio(gap, temperature) for gap in gaps)
    total = sum(weights)
    if relative and not total.least > 0:
        raise ChemError("state energies and temperature need tighter bounds to resolve the weights")
    return origin, thermal_energy, gaps, weights, total


def partition(microstates, temperature):
    """Sum the Boltzmann weights of a nonempty finite iterable of state energies.

    The bounded exponential refuses positive exponents above 60000.
    """
    return _distribution(microstates, temperature)[4]


def _mean(energies, weights, total):
    return sum(energy * weight for energy, weight in zip(energies, weights, strict=True)) / total


def mean_energy(microstates, temperature):
    """Average the energies with their canonical weights."""
    origin, _, gaps, weights, total = _distribution(microstates, temperature, relative=True)
    return origin + _mean(gaps, weights, total)


def pressure(microstates, temperature):
    """Evaluate pressure for a fixed set of (energy, dE/dV) microstates.

    The volume slopes have pressure units and are evaluated at the same volume as the
    energies. Differentiating the partition sum gives minus their Boltzmann-weighted mean.
    This covers differentiable levels with fixed multiplicities as the volume varies.
    """
    states = tuple(microstates)
    if not all(_level(state) for state in states):
        raise ChemError("give each microstate an energy and a volume slope in pressure units")
    energies, slopes = zip(*states, strict=True) if states else ((), ())
    _, _, _, weights, total = _distribution(energies, temperature, relative=True)
    return -_mean(slopes, weights, total)


def _energy(value):
    return isinstance(value, Quantity) and value.dimension == quantity("1 J").dimension


def _level(state):
    return (
        isinstance(state, (list, tuple))
        and len(state) == 2
        and _energy(state[0])
        and isinstance(state[1], Quantity)
        and state[1].dimension == quantity("1 Pa").dimension
    )


def _energy_range(expected, microstates, temperature):
    """Positive absolute temperature and a nonempty list or tuple of microstate energies."""
    return (
        isinstance(microstates, (list, tuple))
        and bool(microstates)
        and all(_energy(energy) for energy in microstates)
        and temperature > quantity("0 K")
    )


@law(
    when=_energy_range,
    source="Arovas, Thermodynamics and Statistical Mechanics, §4.4, Ordinary Canonical Ensemble",
)
def canonical_mean_energy(expected, microstates, temperature):
    """The mean energy is minus the slope of log Z with inverse thermal energy.

    Differentiating the weights gives dZ/d beta = -sum(E exp(-beta E)).
    Dividing by Z then gives the Boltzmann-weighted mean. The indexed folds from
    #286 can prove polynomial identities but cannot differentiate the level sum,
    which the all-cases certificate still needs under #378.
    """
    return agrees(expected, mean_energy(microstates, temperature))


def _pressure_range(expected, microstates, temperature):
    """Positive absolute temperature and a nonempty list or tuple of differentiable levels.

    Each entry gives the energy and its volume slope in pressure units.
    """
    return (
        isinstance(microstates, (list, tuple))
        and bool(microstates)
        and all(_level(state) for state in microstates)
        and temperature > quantity("0 K")
    )


@law(
    when=_pressure_range,
    source="Arovas, Thermodynamics and Statistical Mechanics, §4.4, Ordinary Canonical Ensemble",
)
def canonical_pressure(expected, microstates, temperature):
    """Pressure is minus the Boltzmann-weighted average of the level volume slopes.

    Differentiating the weights gives dZ/dV = -sum(exp(-E/kT) dE/dV)/(kT).
    An all-cases certificate under #378 still needs differentiation through the
    polynomial indexed folds introduced in #286.
    """
    return agrees(expected, pressure(microstates, temperature))


def _helmholtz(thermal_energy, log_partition):
    return -thermal_energy * log_partition


def helmholtz(microstates, temperature):
    """Evaluate the Helmholtz energy from the partition sum."""
    origin, thermal_energy, _, _, total = _distribution(microstates, temperature, relative=True)
    return origin + _helmholtz(thermal_energy, log(total))


def entropy(microstates, temperature):
    """Evaluate canonical entropy from mean energy and the Helmholtz energy."""
    _, thermal_energy, gaps, weights, total = _distribution(microstates, temperature, relative=True)
    return (_mean(gaps, weights, total) - _helmholtz(thermal_energy, log(total))) / temperature


def _grand_energies(microstates, potential):
    """Shift each microstate energy by its particle count times the chemical potential."""
    for energy, particles in microstates:
        _counting.no_truth_values(particles=particles)
        if not isinstance(particles, int) or particles < 0:
            raise ChemError("a microstate must have a nonnegative whole particle count")
        yield energy - potential * particles


def grand_partition(microstates, temperature, chemical_potential):
    """Sum the weights of (energy, particle count) states at a chemical potential per particle."""
    return partition(_grand_energies(microstates, chemical_potential), temperature)


def grand_potential(microstates, temperature, chemical_potential):
    """Evaluate minus k T times the log of the grand partition sum."""
    return helmholtz(_grand_energies(microstates, chemical_potential), temperature)


@theorem
def one_zero_energy_state_has_no_thermodynamic_spread():
    """A single state at zero energy has unit partition sum and zero entropy."""
    states, temperature = [quantity("0 J")], quantity("300 K")
    return (
        partition(states, temperature) == 1
        and mean_energy(states, temperature) == quantity("0 J")
        and helmholtz(states, temperature) == quantity("0 J")
        and entropy(states, temperature) == quantity("0 J/K")
    )


@theorem
def two_equal_microstates_add_one_bit_of_entropy():
    """With two equally energetic zero states there are two unit weights, and entropy k log(2)."""
    states, temperature = [quantity("0 J"), quantity("0 J")], quantity("300 K")
    return partition(states, temperature) == 2 and agrees(
        entropy(states, temperature), _constants.boltzmann * log(2)
    )


@theorem
def two_grand_states_with_equal_shifted_energies_have_equal_weight():
    """A particle with energy equal to the chemical potential weighs as much as vacuum."""
    states = [(quantity("0 J"), 0), (quantity("1 J"), 1)]
    temperature, potential = quantity("300 K"), quantity("1 J")
    return grand_partition(states, temperature, potential) == 2 and agrees(
        grand_potential(states, temperature, potential),
        -_constants.boltzmann * temperature * log(2),
    )


_f = unknown("F", "J")
_u = unknown("U", "J")
_s = unknown("S", "J/K")
_t = unknown("T", "K")
_log_z = unknown("log_Z")
_source = "Arovas, Thermodynamics and Statistical Mechanics, section 4.4"


def _free_energy_range(free_energy, temperature, log_partition):
    """The absolute temperature is positive."""
    return temperature > 0


@law(when=_free_energy_range, over=(_f, _t, _log_z), source=_source, agreement=True)
def canonical_free_energy(free_energy, temperature, log_partition):
    """The Helmholtz energy is minus k T times the natural logarithm of the partition sum."""
    return free_energy, _helmholtz(_constants.boltzmann * temperature, log_partition)


def _entropy_range(entropy, energy, temperature, fourth):
    """The absolute temperature is positive."""
    return temperature > 0


@law(when=_entropy_range, over=(_s, _u, _t, _f), source=_source, agreement=True)
def helmholtz_entropy(entropy, energy, temperature, free_energy):
    """The entropy contribution T S equals the energy less the Helmholtz energy."""
    return temperature * entropy, energy - free_energy


@law(
    when=_entropy_range,
    over=(_s, _u, _t, _log_z),
    context=(_f,),
    from_=[(canonical_free_energy, (_f, _t, _log_z)), (helmholtz_entropy, (_s, _u, _t, _f))],
    example=[_s == 0, _u == 0, _t == quantity("1 K"), _log_z == 0, _f == 0],
    agreement=True,
)
def canonical_entropy(entropy, energy, temperature, log_partition):
    """From the canonical free energy, T S equals U plus k T log Z."""
    return temperature * entropy, energy + _constants.boltzmann * temperature * log_partition


@theorem
def entropy_from_the_finite_sum_obeys_the_certified_relation():
    """Two levels at different energies give the entropy predicted by the relation."""
    states, temperature = [quantity("0 J"), quantity("1e-21 J")], quantity("300 K")
    return canonical_entropy(
        entropy(states, temperature),
        mean_energy(states, temperature),
        temperature,
        log(partition(states, temperature)),
    )


@theorem
def canonical_pressure_averages_slopes_and_refuses_zero_temperature():
    """At equal energies the level slopes have equal weight."""
    states = [(quantity("0 J"), quantity("-4 Pa")), (quantity("0 J"), quantity("2 Pa"))]
    return canonical_pressure(quantity("1 Pa"), states, quantity("300 K")) and (
        not canonical_pressure.applies(quantity("1 Pa"), states, quantity("0 K"))
    )


@theorem
def the_mean_energy_uses_the_normalized_weights():
    """A level kT log 2 above zero has probability one third."""
    temperature = quantity("300 K")
    gap = _constants.boltzmann * temperature * log(2)
    states = [quantity("0 J"), gap]
    return canonical_mean_energy(gap / 3, states, temperature) and (
        not canonical_mean_energy.applies(gap, [], temperature)
    )


@theorem
def the_free_energy_and_entropy_laws_require_positive_temperature():
    """The premises and the certified entropy relation exclude zero temperature."""
    zero, temperature = quantity("0 J"), quantity("1 K")
    no_entropy = quantity("0 J/K")
    return (
        canonical_free_energy(zero, temperature, 0)
        and helmholtz_entropy(no_entropy, zero, temperature, zero)
        and not canonical_free_energy.applies(zero, 0 * temperature, 0)
        and not helmholtz_entropy.applies(no_entropy, zero, 0 * temperature, zero)
        and not canonical_entropy.applies(no_entropy, zero, 0 * temperature, 0)
    )
