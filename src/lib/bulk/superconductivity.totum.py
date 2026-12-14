"""Metals that carry current without any loss, because their electrons move as one.

When some metals are cold, the electrons form pairs, and all pairs share one quantum state. An
energy gap then protects them from every small disturbance (Bardeen, Cooper, and Schrieffer,
1957). What follows can be seen with the naked eye: currents that never stop, and magnets that
float.
"""

# Constants of nature: Boltzmann's constant, the charge of a proton, how a
# vacuum carries a magnetic field, and Planck's constant, with h-bar, Planck's
# constant over 2 pi.
_calculus = use("calculus")
_constants = use("constants")
_boltzmann, _e = _constants.boltzmann, _constants.elementary_charge
_magnetic = _constants.vacuum_permeability
_hbar, _planck = _constants.reduced_planck, _constants.planck
_electron = use("particles").electron
_superposition = use("superposition")

# Where the measured gaps below come from.
_TABLE = "Schmueser, Superconductivity, https://doi.org/10.3204/PUBDB-2026-00742"

flux_quantum = _planck / (2 * _e)
"""The smallest step of magnetic flux through a ring. The 2 is there because charges pair up."""

josephson_constant = 2 * _e / _planck
"""How many times a second a junction swings, for each volt across it."""


def field_depth(pairs_per_volume):
    """How deep a magnetic field gets into a superconductor (London, 1935)."""
    return sqrt(2 * _electron.mass / (_magnetic * pairs_per_volume * (2 * _e) ** 2))


@law
def fields_stay_outside(field, inside, depth):
    """The field obeys B'' = B / depth^2, so it dies away within a thin skin (London)."""
    return agrees(_calculus.slope(field, inside, 2), _calculus.slope(field, inside, 0) / depth**2)


def gap_sum_at_zero(reach):
    """What the pairs add up to at zero temperature: the integral of 1 / sqrt(x^2 + 1).

    `reach` is the highest energy that still takes part, in units of the gap.
    """
    return log(reach + sqrt(reach**2 + 1))


def warm_gap_sum(reach):
    """The same at the temperature where the gap closes: the integral of tanh(x / 2) / x.

    `reach` is in units of k T. Close to zero the part summed is between 0.499 and 0.5.
    """

    def part(x):
        """tanh(x / 2) / x, written with the exponential that `calculus` can
        bound.
        """
        return (1 - 2 / (1 + _calculus.exponential(x))) / x

    # From 0 to 1/100 the part lies between 0.499 and 0.5, so that piece is
    # bounded by hand.
    start = exact("1/100")
    first = start * Quantity.bounded(exact("0.4995"), (0,) * 7, exact("0.0005"))
    steps = [
        start,
        # Then integrate the rest in pieces that widen as the part changes more
        # slowly.
        exact("1/30"),
        exact("1/10"),
        exact("1/3"),
        exact(1),
        *(exact(x) for x in range(3, reach + 1, 3)),
    ]
    return first + sum(
        _calculus.integral(part, steps[k], steps[k + 1], 6) for k in range(len(steps) - 1)
    )


# Both sums must equal the same number, which is one over the strength of the attraction. With
# far-reaching attraction, the gap at zero is then a fixed multiple of the critical temperature.
_REACH = 15
gap_ratio = 2 * _REACH * exp(-warm_gap_sum(_REACH))
"""The gap at zero temperature divided by k T_c: 1.764, the same for every metal."""


def _weak_coupling(gap, critical_temperature):
    """The attraction is weak: the gap is below 2 k T_c, which leaves out lead and mercury."""
    return gap / (_boltzmann * critical_temperature) < 2


@law(when=_weak_coupling)
def one_ratio_for_all(gap, critical_temperature):
    """The gap is 1.764 k T_c. Approximate: to 5%, if the attraction is weak."""
    # The gap measured in units of k T_c, against the 1.764 found above.
    ratio = gap / (_boltzmann * critical_temperature)
    return abs(ratio / gap_ratio - 1) < exact("0.05")


# The gap divided by k T_c, from the table in Schmueser's lectures (DESY).
_RATIOS = {
    "tin": "1.75",
    "indium": "1.8",
    "thallium": "1.8",
    "tantalum": "1.75",
    "niobium": "1.75",
    "mercury": "2.3",
    "lead": "2.15",
}


def gap_of(strength, top_energy):
    """The gap for an attraction of this strength between electrons within `top_energy`."""
    # This is top_energy / sinh(1 / strength), the answer to the sum at zero
    # temperature.
    return 2 * top_energy / (exp(1 / strength) - exp(-1 / strength))


def flow_between(first, second, coupling):
    """The rate at which pairs pass a thin barrier between two superconductors (Josephson).

    Each side is an amplitude. The Schrodinger equation for the two sides, i hbar a' = K b,
    gives the change of the chance to be on the first side.
    """
    change = -_i * second * coupling / _hbar  # Dividing by i is the same as times -i.
    return 2 * (first.conjugate * change).re


def two_junction_current(flux):
    """The largest current through two equal junctions side by side, as a share of the most.

    The flux between them turns the phase of one against the other, so their currents are
    sin(x) and sin(x + turn). Their sum is largest where it is 2 |cos(turn / 2)|.
    """
    return abs(cos(pi * flux / flux_quantum))


# The imaginary unit, i, as an amplitude.
_i = amplitude(0, 1)


@theorem
def the_gap_is_1_764_times_the_critical_temperature():
    """Found by adding up the pairs at both temperatures, without any measured number."""
    return exact("1.7635") < gap_ratio < exact("1.7642")


@theorem
def five_metals_share_the_ratio():
    """Measured for tin, indium, thallium, tantalum, and niobium."""
    temperature = quantity("5 K")  # It cancels out.
    metals = {name: exact(x) for name, x in _RATIOS.items()}

    # The gaps of the weakly coupled metals must fit the law; those of mercury
    # and lead are outside its range, so the law must refuse them.
    good = [x * _boltzmann * temperature for x in metals.values() if x < 2]
    strong = [x * _boltzmann * temperature for x in metals.values() if x >= 2]
    return (
        len(good) == 5
        and all(one_ratio_for_all(gap, temperature) for gap in good)
        and not any(one_ratio_for_all.applies(gap, temperature) for gap in strong)
    )


@theorem
def even_a_faint_attraction_makes_a_gap():
    """The gap falls as e^(-1 / strength), which no power series can give.

    Halving the strength from 0.2 makes the gap 148 times smaller, yet it never reaches zero.
    """
    # The energy below which electrons attract: about that of the shaking of the
    # atoms.
    top = quantity("0.03 eV")
    strong, weak = gap_of(exact("0.2"), top), gap_of(exact("0.1"), top)

    # At zero temperature, the sum of the pairs up to `top` must be one over the
    # strength.
    reach = top / strong
    return (
        148 < strong / weak < 149
        and weak > 0 * top
        and agrees(gap_sum_at_zero(reach), 1 / exact("0.2"))
    )


@theorem
def a_magnet_floats_because_the_field_stays_out():
    """In a metal with 2.5e28 pairs per cubic metre, the field fades within about 24 nm."""
    depth = field_depth(quantity("2.5e28 m^-3"))

    def field(x):
        """A field of 0.01 T at the surface, fading with the London depth below
        it.
        """
        return quantity("0.01 T") * _calculus.exponential(-x / depth)

    return (
        quantity("23 nm") < depth < quantity("25 nm")
        and fields_stay_outside(field, quantity("10 nm"), depth)
        # A field that fades at twice the depth does not obey the law.
        and not fields_stay_outside(field, quantity("10 nm"), 2 * depth)
    )


@theorem
def flux_comes_in_steps():
    """CODATA 2022 lists 2.067833848e-15 Wb. The state must return to itself after one turn."""
    # A pair of charge 2e going once around a ring with one flux quantum gains a
    # whole turn of phase. A single electron would gain only half a turn, and
    # its state would change sign.
    turn = phase(2 * _e * flux_quantum / _hbar)
    half = phase(_e * flux_quantum / _hbar)
    listed = quantity("2.067833848e-15 V s")
    return (
        abs(flux_quantum - listed) < quantity("1e-24 V s")
        and agrees(turn.re, 1)
        and agrees(half.re, -1)
    )


@theorem
def volts_can_be_counted():
    """One microvolt makes a junction swing 483.6 million times a second, in any metal."""
    swings = josephson_constant * quantity("1 uV")
    return quantity("483.597 MHz") < swings < quantity("483.598 MHz")


@theorem
def a_current_flows_without_any_voltage():
    """It follows the sine of the phase between the two sides (Josephson, 1962)."""
    # Half the chance on each side, with the second side turned by each angle
    # against the first.
    coupling, share = quantity("1e-6 eV"), 1 / sqrt(2)
    angles = [exact(x) for x in ("0", "1/2", "1", "2")]
    return all(
        agrees(
            flow_between(amplitude(1) * share, phase(x) * share, coupling) * _hbar / coupling,
            sin(x),
        )
        for x in angles
    )


@theorem
def two_junctions_measure_tiny_fields():
    """Half a flux step stops the current of both, and a whole one brings it back.

    The currents add like amplitudes: the square of the largest is the chance for two paths. No
    start of the phase gives more than the formula, and the best one gives just that.
    """

    def both(flux, start):
        """The current of both junctions, as a share of the most, for this phase
        of the first.
        """
        return (sin(start) + sin(start + 2 * pi * flux / flux_quantum)) / 2

    def holds(flux):
        """Whether the formula gives the largest current for this flux, checked
        three ways.
        """
        largest, turn = two_junction_current(flux), 2 * pi * flux / flux_quantum

        # Sixteen phases around the circle, nudged so that none falls just on
        # the best one.
        starts = [pi * k / 8 + exact("1/100") for k in range(16)]
        return (
            agrees(largest**2, _superposition.chance([amplitude(1) / 2, phase(turn) / 2]))
            and all(abs(both(flux, x)) < largest for x in starts)
            and agrees(abs(both(flux, (pi - turn) / 2)), largest)
        )

    return (
        all(holds(flux_quantum * exact(x)) for x in ("1/10", "1/4", "2/3"))
        and agrees(two_junction_current(flux_quantum / 2), 0)
        and agrees(two_junction_current(flux_quantum), 1)
    )


@theorem
def heavier_atoms_lower_the_temperature():
    """So the shaking of atoms ties the pairs. It slows as the root of the mass.

    Mercury with an average mass of 199.5 turns at 4.185 K, and with 203.4 at 4.146 K (Kittel).
    """
    # If T_c goes as mass to the power -p, then p is the log of the ratio of T_c
    # over that of mass.
    power = log(exact("4.185") / exact("4.146")) / log(exact("203.4") / exact("199.5"))
    return abs(power - exact("0.5")) < exact("0.03")


@theorem
def two_quantum_effects_give_the_kilogram():
    """Volts from junctions and ohms from the quantum Hall effect measure h and e together."""
    # The quantum Hall effect gives the resistance h / e^2, the von Klitzing
    # constant.
    hall = _planck / _e**2
    return agrees(4 / (josephson_constant**2 * hall), _planck)
