"""Diffusive shock acceleration: the power law that a shock front leaves behind.

A charged particle in front of a shock can be scattered back across it, and behind it scattered
forward again. Each round trip takes it into gas that is moving towards it, so each gives a little
energy. The particle also has a chance of being swept away downstream and never coming back. The
race between gaining energy and escaping leaves a power law in momentum, and its index depends on
nothing but how much the shock compresses the gas. A strong shock in a single-atom gas compresses
it four times over, and then the index is exactly four, which is why so many sources far apart in
size and kind shine with nearly the same spectrum.

This is the test-particle result: the accelerated particles are taken to be too few to push back on
the gas that carries them. Where they are not, the shock is modified and the spectrum bends.
"""

_BELL = "Bell, MNRAS 182, 147 (1978), doi:10.1093/mnras/182.2.147"

use("sources")

_shocks = use("normal_shocks")

# A compression ratio and the index of the momentum power law it leaves.
_r, _q = unknown("compression"), unknown("momentum_index")

# Units: a speed, and a spread of scattered particles (a diffusion coefficient).
_kms = quantity("1 km/s")
_SPREAD = quantity("1 m^2/s")


def _a_compressing_shock(compression, momentum_index):
    """The shock compresses the gas, so the ratio is above one, and the index is above zero."""
    return compression > 1, momentum_index > 0


@law(
    when=_a_compressing_shock,
    over=(_r, _q),
    source=_BELL,
    example=[_r == 4, _q == 4],
)
def diffusive_shock_index(compression, momentum_index):
    """A shock that compresses the gas r times leaves momentum index q, with q (r - 1) = 3 r.

    The number of particles at momentum p falls as p to the minus q. The index comes from the
    chance of crossing the front once more against the chance of being carried away behind it,
    and from nothing else about the shock: not its speed, not its size, not the field in it. The
    compression is above one and the index above zero.
    """
    return momentum_index * (compression - 1) == 3 * compression


def _need_compression(compression):
    """Refuse a compression ratio that is not an exact number above one."""
    if isinstance(compression, bool) or not isinstance(compression, (int, type(exact("1/2")))):
        raise ChemError(
            f"the compression must be an exact number without units: it is {compression}"
        )
    if not compression > 1:
        raise ChemError(f"the compression must be above one: it is {compression}")


def momentum_index(compression):
    """The index of the momentum power law, 3r / (r - 1). Four for a strong shock."""
    _need_compression(compression)
    return 3 * compression / (compression - 1)


def energy_index(compression):
    """The index of the power law in energy for fast particles, (r + 2) / (r - 1).

    Counting particles in a shell of momentum brings two powers of p with it, so this is the
    momentum index less two. Two for a strong shock.
    """
    return momentum_index(compression) - 2


def radio_index(compression):
    """The index of the radio spectrum those particles make, half of the energy index less one.

    Electrons with a power law of index s shine with a synchrotron spectrum falling as the
    frequency to the minus (s - 1)/2, which is 3 / (2(r - 1)). A half for a strong shock.
    """
    return (energy_index(compression) - 1) / 2


def acceleration_time(upstream_speed, downstream_speed, upstream_spread, downstream_spread):
    """How long one round trip across the front takes to raise the momentum by its own size.

    Three over the difference of the two speeds, times the sum of each side's spread of scattered
    particles over its own speed. The speeds are measured in the frame of the front, so the gas
    runs into it on one side and away on the other.
    """
    for name, value, unit in (
        ("upstream speed", upstream_speed, _kms),
        ("downstream speed", downstream_speed, _kms),
        ("upstream spread", upstream_spread, _SPREAD),
        ("downstream spread", downstream_spread, _SPREAD),
    ):
        if not value > 0 * unit:
            raise ChemError(f"the {name} must be above zero: it is {value}")
    if not upstream_speed > downstream_speed:
        raise ChemError(
            "the gas must slow down across the front: the upstream speed "
            f"{upstream_speed} is not above the downstream speed {downstream_speed}"
        )
    return (
        3
        / (upstream_speed - downstream_speed)
        * (upstream_spread / upstream_speed + downstream_spread / downstream_speed)
    )


def _a_shell_with_a_measured_index(compression, radio):
    """The shock compresses the gas and the measured radio index is above zero."""
    return compression > 1 and radio > 0


@law(when=_a_shell_with_a_measured_index, source=_BELL)
def shock_index_shows_in_the_radio(compression, radio):
    """A shell remnant's integrated radio index is within a fifth of 3 / (2(r - 1)).

    Approximate: a fifth is what the spread across the remnants themselves supports, and not a
    per-remnant error. Of the 294 remnants in Green's catalogue, 111 are marked as shells and carry
    an index with no uncertainty or variability flag; of those, counted here from the catalogue's
    own data file, 83 lie within a tenth of a half and 106 within a fifth, with a median of exactly
    a half and a mean of 0.513. So the fifth takes in 95% of them and the claim is a real one: three
    remnants are steeper than 0.7 and two flatter than 0.3.

    The catalogue quotes the index to two decimals and gives no error, so it is read here as
    uncertain in its last place. Nothing turns on that: the band is twenty times wider.

    The law speaks only of a shell, where a shock front runs into the surrounding gas. A
    filled-centre remnant such as the Crab is lit by a wind from its pulsar instead, has no such
    front, and is outside what this says, not a counter-example to it.
    """
    return abs(radio - radio_index(compression)) < exact("1/5")


# Green's catalogue, VII/284: the integrated radio index of three shells and the strong-shock value.
_STRONG = exact(4)


@theorem
def a_strong_shock_leaves_an_index_of_exactly_four():
    """A cold single-atom gas is compressed four times over, and then q = 4, s = 2 and the radio
    index is a half, all exactly.

    The compression is not assumed: it is the one the library's own shock relations give. At the
    cold limit the upstream pressure vanishes and `normal_shocks.normal_shock_density` holds with a
    heat-capacity ratio of 5/3, a density ratio of 4, a speed ratio of a quarter and a scaled
    pressure of three quarters. A weaker shock is steeper: at Mach 5 in the same gas the gas is
    compressed 25/7 times and the energy index is 13/6, not 2.
    """
    cold = _shocks.normal_shock_density(exact("5/3"), 0, _STRONG, exact("1/4"), exact("3/4"))
    weak = exact("25/7")
    return (
        cold
        and momentum_index(_STRONG) == 4
        and energy_index(_STRONG) == 2
        and radio_index(_STRONG) == exact("1/2")
        and diffusive_shock_index(_STRONG, momentum_index(_STRONG))
        and energy_index(weak) == exact("13/6")
        and energy_index(weak) > energy_index(_STRONG)
    )


@theorem
def shell_remnants_shine_at_the_strong_shock_index_and_cassiopeia_a_does_not():
    """Tycho at 0.58 and SN 1006 at 0.60 sit within a fifth of the half a strong shock predicts.

    Both are from Green's catalogue of 294 Galactic supernova remnants (VII/284), which marks each
    a shell. Cassiopeia A, the third and brightest, is at 0.77, a quarter above the prediction and
    outside the band: the brightest shell in the sky is the one that departs most. A compression
    that does not compress is refused, and so is an index of nothing.
    """
    tycho = measured("0.58(1)", "green-2019-snrs")
    sn1006 = measured("0.60(1)", "green-2019-snrs")
    cassiopeia = measured("0.77(1)", "green-2019-snrs")
    return (
        shock_index_shows_in_the_radio(_STRONG, tycho)
        and shock_index_shows_in_the_radio(_STRONG, sn1006)
        and not shock_index_shows_in_the_radio(_STRONG, cassiopeia)
        and shock_index_shows_in_the_radio.applies(_STRONG, tycho)
        and not shock_index_shows_in_the_radio.applies(exact(1), tycho)
        and not shock_index_shows_in_the_radio.applies(_STRONG, 0 * tycho)
    )


@theorem
def raising_the_momentum_at_a_remnant_s_front_takes_a_few_hundred_years():
    """For a young remnant's front the time to double a particle's momentum is about 250 years.

    The gas runs into the front at 5000 km/s and leaves at a quarter of that, the strong-shock
    value, and the scattered particles spread at 1e22 m^2/s on both sides. Then the sum of the two
    spread-over-speed lengths is 1e16 m, the speeds differ by 3750 km/s, and the time is 8e9
    seconds, or 253 years. A remnant a thousand years old therefore has had time for a few such
    steps, which is the reason this kind of acceleration is thought to work in them at all.
    """
    fast, slow = 5000 * _kms, 1250 * _kms
    spread = exact("1e22") * _SPREAD
    time = acceleration_time(fast, slow, spread, spread)
    year = quantity("31557600 s")
    return 250 * year < time < 256 * year
