"""Why no reading stays still: warm things tremble, and charge and light come in grains.

Two kinds of noise are in nearly every electrical reading, and careful wiring does not remove them.
The charges in any resistor are kicked about by heat (Johnson and Nyquist, 1928). And a
current is made of single charges, which do not arrive evenly (Schottky, 1918). Both are told here
as a mean square, because that is what adds up, as `errors` says. Both are equally strong at every
frequency, so the wider the band of frequencies that one listens to, the more noise there is.

A hum from the mains is not noise in this sense. It has one frequency, so waiting for whole periods
removes it, while noise only shrinks as the root of the time.
"""

_calculus = use("calculus")
_constants = use("constants")
_diffusion = use("diffusion")
_errors = use("errors")
_fluctuations = use("fluctuations")
_probability = use("probability")
_simulation = use("simulation")
_statistical = use("statistical_mechanics")

# Boltzmann's constant (the energy of heat per kelvin) and the charge of a proton.
_k, _e = _constants.boltzmann, _constants.elementary_charge

_WINDOWS = 2000
"""How many stretches of time the raw physics counts in. Chance moves a spread by about 1.6%."""


def thermal_noise(resistance, temperature, band):
    """The mean square voltage across a resistor that nobody touches."""
    return _fluctuations.equilibrium_voltage_noise(resistance, temperature, band)


_voltage_square = unknown("mean square voltage", "V^2")
_resistance = unknown("resistance", "ohm")
_temperature = unknown("temperature", "K")
_band = unknown("bandwidth", "Hz")
_highest = unknown("highest frequency", "Hz")
_noise = (_voltage_square, _resistance, _temperature, _band, _highest)


@law(
    when=_fluctuations.classical_band,
    over=_noise,
    from_=[(_fluctuations.classical_voltage_fluctuation, _noise)],
    agreement=True,
)
def johnson_nyquist(mean_square, resistance, temperature, band, highest):
    """Heat alone makes a voltage with the mean square 4 k T R * band, whatever it is made of.

    Approximate: to 1%, as a wave of high frequency holds less than k T. `highest` is the highest
    frequency in the band. For a resistor the real impedance is R throughout
    the band, so the classical fluctuation-dissipation law uses R as its mean.
    """
    return mean_square, thermal_noise(resistance, temperature, band)


def _poisson_noise(mean_square, current, band, fano_factor):
    """The Fano factor for the shot noise is 1 throughout the band."""
    return fano_factor == 1


@law(
    when=_poisson_noise,
    source=(
        "Blanter and Büttiker, Shot Noise in Mesoscopic Conductors (2000), arXiv:cond-mat/9910158"
    ),
)
def shot_noise(mean_square, current, band, fano_factor):
    """A current of charges that arrive independently has the mean square 2 e I * band (Schottky).

    Give the dimensionless Fano factor of the transport model over the band. Independent
    Poisson arrivals have factor 1. Correlations can suppress or enhance their noise.
    """
    return agrees(mean_square, 2 * _e * current * band)


def _count_at_random(expected):
    """Let events happen at random times, and count them in 2000 stretches of time."""
    dice, counts = _simulation.Dice(1), [0] * _WINDOWS

    # Each event lands in one stretch, picked at random. The spread is the root
    # of the average squared gap from the expected count.
    for _ in range(round(_WINDOWS * expected)):
        counts[dice.below(_WINDOWS)] += 1
    return sqrt(sum((count_ - expected) ** 2 for count_ in counts) / _WINDOWS)


# Held against the raw count at 4, 25, and 100 events expected in each stretch.
@reduction(of=_count_at_random, tried=[4, 25, 100], within=exact("0.07"))
def spread_of_counts(expected):
    """Events that know nothing of each other are counted with a spread of the root of the count."""
    return sqrt(expected)


def signal_to_noise(signal, background, time):
    """How many spreads a signal stands out, for events that arrive at these rates."""
    return signal * time / spread_of_counts((signal + background) * time)


def band_of_average(time):
    """The band of frequencies that is left after averaging over a time."""
    return 1 / (2 * time)


def hum_left(frequency, time):
    """What a steady wave adds to an average that starts where the wave crosses zero."""
    turns = 2 * pi * frequency * time

    # The average of a sine over a time is (1 - cos 2 pi f t) / (2 pi f t):
    # zero after whole periods.
    return (1 - cos(turns)) / turns


# Room temperature, and a band of a thousand cycles a second.
_room, _kilohertz = quantity("300 K"), quantity("1 kHz")


@theorem
def a_resistor_on_a_desk_makes_0_4_microvolts():
    """For 1 kohm, and a band of 10 kHz."""
    size, band = quantity("1 kohm"), 10 * _kilohertz

    # 4 k T R times the band is about 1.66e-13 V^2, whose root is 0.407 uV.
    found = thermal_noise(size, _room, band)
    return johnson_nyquist(found, size, _room, band, band) and (
        quantity("0.40 uV") < sqrt(found) < quantity("0.41 uV")
    )


@theorem
def noise_fills_a_capacitor_with_the_energy_of_heat():
    """The noise of a resistor, added up over every frequency, is what Boltzmann demands.

    A capacitor holds C V^2 / 2, so `statistical_mechanics` says how likely each voltage is. That
    gives a mean square of k T / C, and knows nothing of noise or of the resistor.
    """
    size, plates = quantity("1 kohm"), quantity("1 nF")

    # Voltages are counted in units of the root of k T / C, so the weights
    # below are plain numbers.
    unit = sqrt(_k * _room / plates)

    def likely(x):
        """The Boltzmann weight of a voltage x units from zero, not scaled."""
        return _calculus.exponential(-(x**2) / 2)

    # Beyond 8 units, less than 10 * e^-32 is left out.
    weights = _calculus.integral(likely, exact(0), exact(8), pieces=32)
    squares = _calculus.integral(lambda x: x**2 * likely(x), exact(0), exact(8), pieces=32)
    from_heat = squares / weights * unit**2
    same_odds = agrees(
        likely(exact(2)), _statistical.boltzmann_ratio(plates * (2 * unit) ** 2 / 2, _room)
    )

    # The circuit lets 1 / (1 + u^2) of the noise at each frequency through, with u = 2 pi f R C.
    # From 1 to endlessly high, 1 / u covers the same area as u does from 0 to 1.
    area = 2 * _calculus.integral(lambda u: 1 / (1 + u**2), exact(0), exact(1))
    from_noise = thermal_noise(size, _room, 1 / (2 * pi * size * plates)) * area
    return same_odds and abs(from_noise / from_heat - 1) < exact("1e-6")


@theorem
def at_very_high_frequencies_the_rule_stops():
    """A wave holds k T only if its quanta are small. At 10 THz it holds less than half."""
    low, high = quantity("100 GHz"), quantity("10 THz")

    def held(frequency):
        """The share of k T that one wave of this frequency holds at 300 K."""
        return _statistical.mode_energy(frequency, _room) / (_k * _room)

    def covers(frequency):
        """Whether `johnson_nyquist` holds for a band up to this frequency."""
        case = (quantity("1 V^2"), quantity("1 ohm"), _room, _kilohertz)
        return johnson_nyquist.applies(*case, frequency)

    return (
        covers(low)
        and held(low) > exact("0.99")
        and not covers(high)
        and (held(high) < exact("0.5"))
    )


@theorem
def a_wire_and_a_grain_in_water_obey_one_rule():
    """What slows a thing also kicks it. Put friction for resistance, and force for voltage.

    Over a time, the kicks then move a grain as far as Einstein says in `diffusion`.
    """
    friction, time = quantity("9.4e-9 kg/s"), quantity("1 s")

    # A friction of 9.4e-9 kg/s, as of a small grain in water, over one second.
    # The kicks are a random force, with the mean square 4 k T times the
    # friction times the band.
    push = 4 * _k * _room * friction * band_of_average(time)

    # A force F moves the grain at F over the friction, so in a time t it goes
    # F t / friction.
    moved = push * (time / friction) ** 2
    return agrees(moved, _diffusion.mean_square(_diffusion.spread_rate(_room, friction), time))


@theorem
def shot_noise_is_the_luck_of_counting():
    """Count the charges of 1 mA for a time. The spread of the count is the noise."""
    current, time = quantity("1 mA"), quantity("50 us")

    # 1 mA for 50 us is about 3.1e11 charges. Their count is spread by its root.
    charges = current * time / _e
    trembles = spread_of_counts(charges) * _e / time

    # Twice that mean square does not fit: the 2 in 2 e I is exact, not a
    # rough factor.
    band = band_of_average(time)
    return (
        shot_noise(trembles**2, current, band, 1)
        and not shot_noise(2 * trembles**2, current, band, 1)
        and not shot_noise.applies(trembles**2, current, band, exact("1/3"))
        and not shot_noise.applies(trembles**2, current, band, 2)
    )


@theorem
def counts_spread_as_poisson_says():
    """His table of chances for 4 expected events. Beyond 40, less than 1e-20 is left out."""
    chances = {count_: _probability.poisson(count_, 4) for count_ in range(41)}
    gap = _probability.spread(chances) - spread_of_counts(4)
    return abs(gap) < exact("1e-9")


@theorem
def twice_as_clear_takes_four_times_as_long():
    """A signal stands out twice as clearly when counted four times as long.

    The signal grows with the time, and its noise only as the root. Here
    3 counts a second on a background of 20, counted for a minute, stand out
    by between 4 and 5 spreads.
    """
    signal, background, time = quantity("3 Hz"), quantity("20 Hz"), quantity("60 s")
    once, longer = (signal_to_noise(signal, background, n * time) for n in (1, 4))
    return agrees(longer, 2 * once) and 4 < once < 5


@theorem
def two_sources_of_noise_add_as_squares():
    """A signal of 100 counts on a background of 300 is spread as 400 counts are."""
    both = spread_of_counts(400)
    return _errors.independent_errors_add_as_squares(
        both, spread_of_counts(100), spread_of_counts(300)
    )


@theorem
def a_hum_cancels_over_whole_periods_and_not_otherwise():
    """At 50 Hz, 20 ms or 100 ms remove it. Half a period keeps 2 / pi, and noise never cancels."""
    mains = quantity("50 Hz")
    half = quantity("10 ms")

    # Half a period of a sine averages 2 / pi. Here it is found a second way,
    # by integrating it.
    added = _calculus.integral(lambda t: _calculus.sine(2 * pi * mains * t), quantity("0 s"), half)
    return (
        all(agrees(hum_left(mains, quantity(time)), 0) for time in ("20 ms", "100 ms"))
        and agrees(hum_left(mains, half), 2 / pi)
        and agrees(added / half, 2 / pi)
        # Noise always leaves something, however long one waits.
        and thermal_noise(quantity("1 ohm"), _room, band_of_average(quantity("20 ms")))
        > quantity("0 V^2")
    )
