"""Canonical and grand-canonical equilibrium for finite lists of supplied microstates.

For state energies E and absolute temperature T, the partition sum adds exp(-E / (k T))
over the microstates. The weights give the mean energy U. Helmholtz energy is -k T log(Z),
and entropy follows from F = U - T S. Repeated energy entries describe distinct states.
In the grand ensemble, each state also has a particle count N and its weight uses E - μN.

These are bounded numerical evaluations. A proof-file declaration for a variable list
and its transcendental weights needs a wider law fragment than the polynomial one in #349.
Source: Daniel Arovas, Thermodynamics and Statistical Mechanics, sections 4.4 and 4.5.
https://phys.libretexts.org/Bookshelves/Thermodynamics_and_Statistical_Mechanics/Book%3A_Thermodynamics_and_Statistical_Mechanics_(Arovas)/04%3A_Statistical_Ensembles/4.04%3A_Ordinary_Canonical_Ensemble_(OCE)
"""

_constants = use("constants")
_counting = use("counting")
_statistical = use("statistical_mechanics")


def _distribution(microstates, temperature):
    """Check the positive-temperature finite ensemble and calculate all state weights."""
    thermal_energy = _constants.boltzmann * temperature
    if not thermal_energy > quantity("0 J"):
        raise ChemError("a canonical ensemble needs a positive absolute temperature")
    energies = tuple(microstates)
    if not energies:
        raise ChemError("give a canonical ensemble at least one microstate")
    weights = tuple(_statistical.boltzmann_ratio(energy, temperature) for energy in energies)
    return thermal_energy, energies, weights, sum(weights)


def partition(microstates, temperature):
    """Sum the Boltzmann weights of a nonempty finite list of state energies."""
    return _distribution(microstates, temperature)[3]


def _mean(energies, weights, total):
    return sum(energy * weight for energy, weight in zip(energies, weights, strict=True)) / total


def mean_energy(microstates, temperature):
    """Average the energies with their canonical weights."""
    _, energies, weights, total = _distribution(microstates, temperature)
    return _mean(energies, weights, total)


def helmholtz(microstates, temperature):
    """Evaluate the Helmholtz energy from the partition sum."""
    thermal_energy, _, _, total = _distribution(microstates, temperature)
    return -thermal_energy * log(total)


def entropy(microstates, temperature):
    """Evaluate canonical entropy from mean energy and the Helmholtz energy."""
    thermal_energy, energies, weights, total = _distribution(microstates, temperature)
    return (_mean(energies, weights, total) + thermal_energy * log(total)) / temperature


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
