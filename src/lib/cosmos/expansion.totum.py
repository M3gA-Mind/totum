"""The universe as a whole, averaged over its largest scales.

`size` is how large distances between galaxies are, compared with today: 1 now, and smaller
in the past. The measured numbers depend on the standard model of cosmology, in which most
matter is dark and most energy is dark energy. Nobody knows what either one is. Planck's matter
and baryon parameters, today's expansion rate, and the redshift at last scattering carry
their measured bounds. Fixsen's background temperature gives the temperature of the glow today,
and Planck's fitted equation of state says how nearly dark energy behaves as a constant.
"""

from fractions import Fraction as _Fraction

from totum.numbers.units import middle

_constants = use("constants")
_c = _constants.speed_of_light
_curved = use("curved_spacetime")
_orbits = use("orbits")

# Where the measured numbers come from.
_PLANCK = use("sources").planck_2018_vi

# A megaparsec is a million parsecs.
parsec = _constants.parsec
megaparsec = 1_000_000 * parsec

# The rate of expansion today, the shares of matter and baryons, and the heat of the glow left
# from the beginning. The baryon density parameter is Omega_b h^2, for h = H0 / (100 km/s/Mpc).
hubble_constant = measured("67.4(5) km/s", _PLANCK) / megaparsec
matter_share = measured("0.315(7)", _PLANCK)
baryon_density_parameter = measured("0.02237(15)", _PLANCK)
last_scattering = measured("1089.92(25)", _PLANCK)
# Planck 2018 VI calculates this primordial helium fraction from nucleosynthesis.
primordial_helium_fraction = exact("0.2454")
background_temperature = measured("2.7255(6) K", "fixsen-2009")


_SOURCE = "David Tong, Lectures on Cosmology (2019), §1, The Expanding Universe"
_scaled_h2, _scaled_accel, _a, _m, _r, _k, _dark = (
    unknown(name)
    for name in (
        "scaled H squared",
        "scaled acceleration",
        "a",
        "matter",
        "radiation",
        "curvature",
        "vacuum",
    )
)


def _friedmann_terms(size, matter, radiation, curvature, vacuum):
    """The Friedmann sum multiplied by the fourth power of the scale factor."""
    return radiation + size * (matter + size * (curvature + size**2 * vacuum))


def _components(squared, size, matter, radiation, curvature, vacuum):
    """The scale factor is positive, and matter and radiation shares are nonnegative."""
    return size > 0, matter >= 0, radiation >= 0


@law(when=_components, over=(_scaled_h2, _a, _m, _r, _k, _dark), source=_SOURCE)
def friedmann_constraint(scaled_h2, size, matter, radiation, curvature, vacuum):
    """Friedmann's constraint for a homogeneous, isotropic universe.

    The left side is a^4 (H/H_ref)^2. The density parameters are referred to the
    critical density of the reference rate. Negative curvature share means closed space.
    With today's rate as reference, the four shares add to one at a = 1.
    """
    return scaled_h2 == _friedmann_terms(size, matter, radiation, curvature, vacuum)


def _acceleration_range(scaled_accel, size, matter, radiation, vacuum):
    """The scale factor is positive, and matter and radiation shares are nonnegative."""
    return size > 0, matter >= 0, radiation >= 0


@law(when=_acceleration_range, over=(_scaled_accel, _a, _m, _r, _dark), source=_SOURCE)
def friedmann_acceleration(scaled_accel, size, matter, radiation, vacuum):
    """Friedmann's acceleration equation, with left side a^4 (ä/a)/H0².

    Radiation gravitates with twice its density because of its pressure. Vacuum
    energy has negative pressure. The acceleration equation is independent of curvature.
    """
    return scaled_accel == vacuum * size**4 - matter * size / 2 - radiation


def _decelerating(scaled_accel, size, matter, radiation, vacuum):
    """Expansion decelerates at a positive scale factor with nonnegative matter and radiation."""
    return (*_acceleration_range(scaled_accel, size, matter, radiation, vacuum), scaled_accel < 0)


@law(
    when=_decelerating,
    over=(_scaled_accel, _a, _m, _r, _dark),
    from_=[friedmann_acceleration],
    example=[_scaled_accel == -1, _a == 1, _m == 0, _r == 1, _dark == 0],
)
def curvature_growth(scaled_accel, size, matter, radiation, vacuum):
    """In a decelerating expansion, the magnitude of a nonzero curvature share grows.

    Write F = a^4 H²/H0². Then |Ω - 1| = |Ω_k0| a²/F. Its derivative with
    respect to a has the sign of 2F - a F', the numerator proved positive here.
    This holds pointwise during deceleration on the expanding branch with H > 0.
    """
    return 2 * radiation + matter * size - 2 * vacuum * size**4 > 0


@theorem
def differentiating_the_curvature_share_gives_the_growth_numerator():
    """Differentiate the Friedmann polynomial to get the numerator in the flatness problem."""
    terms = _friedmann_terms(_a, _m, _r, _k, _dark)
    slope = change(terms, [(_a, 1)])
    return show(2 * terms - _a * slope == 2 * _r + _m * _a - 2 * _dark * _a**4)


def _flat_with_radiation(scaled_h2, size, matter, radiation, vacuum):
    """The scale factor and radiation share are positive, and matter and vacuum are nonnegative."""
    return size > 0, radiation > 0, matter >= 0, vacuum >= 0


@law(
    when=_flat_with_radiation,
    over=(_scaled_h2, _a, _m, _r, _dark),
    from_=[(friedmann_constraint, (_scaled_h2, _a, _m, _r, 0, _dark))],
    example=[_scaled_h2 == 1, _a == 1, _m == 0, _r == 1, _dark == 0],
)
def radiation_bounds_expansion(scaled_h2, size, matter, radiation, vacuum):
    """In this flat model, radiation alone is a lower bound on a^4 (H/H0)^2."""
    return scaled_h2 >= radiation


def _flat_range(scaled_h2, size, matter):
    """Distances exceed a hundredth of today's, and the matter share is nonnegative."""
    return size > exact("1/100"), matter >= 0


@law(
    when=_flat_range,
    over=(_scaled_h2, _a, _m),
    from_=[(friedmann_constraint, (_scaled_h2, _a, _m, 0, 0, 1 - _m))],
    example=[_scaled_h2 == 1, _a == 1, _m == exact("1/2")],
)
def flat_friedmann(scaled_h2, size, matter):
    """For flat space with matter and vacuum only, a^4 (H/H0)^2 is m a + (1 - m) a^4."""
    return scaled_h2 == _friedmann_terms(size, matter, 0, 0, 1 - matter)


# Dark energy as a fluid: what it pushes with, and how it thins as space grows. Chevallier and
# Polarski write the scaling solution as rho proportional to x^m with m = -3 (1 + w); Linder gives
# the two-parameter form of w(a) that Planck fits.
_FLUID_SOURCE = (
    "Chevallier and Polarski (2001), doi:10.1142/S0218271801000822, and Linder (2003), "
    "doi:10.1103/PhysRevLett.90.091301"
)
_pressure, _density, _density_slope, _state = (
    unknown(name) for name in ("pressure", "density", "density slope", "w")
)

# Planck fits a constant equation of state, with the time-varying part held at zero, together with
# baryon acoustic oscillations and type Ia supernovae.
dark_energy_state = measured("-1.03(3)", _PLANCK)


def _pressing(pressure, density, state):
    """The density is positive."""
    return (density > 0,)


@law(when=_pressing, over=(_pressure, _density, _state), source=_FLUID_SOURCE)
def equation_of_state(pressure, density, state):
    """What a fluid pushes with, as a share of what it weighs: p = w rho.

    The share is w. Pressureless matter has w = 0, radiation w = 1/3, and a cosmological
    constant w = -1. What makes expansion speed up needs w below -1/3.
    """
    return pressure == state * density


def _thinning(density_slope, density, size, state):
    """Distances and the density are positive."""
    return size > 0, density > 0


@law(when=_thinning, over=(_density_slope, _density, _a, _state), source=_FLUID_SOURCE)
def dilution(density_slope, density, size, state):
    """How a fluid thins as space grows: a drho/da = -3 (1 + w) rho.

    This is the other half of Friedmann's system, energy conservation for a fluid whose
    pressure is `state` times its density. `density_slope` is the derivative of the density
    with respect to `size`. For constant w it gives a density proportional to
    size^(-3 (1 + w)), which is what `density_at` returns.
    """
    return size * density_slope == -3 * (1 + state) * density


def _unchanging(density_slope, density, size):
    """Distances and the density are positive."""
    return size > 0, density > 0


@law(
    when=_unchanging,
    over=(_density_slope, _density, _a),
    from_=[(dilution, (_density_slope, _density, _a, -1))],
    example=[_density_slope == 0, _density == 1, _a == 1],
)
def vacuum_density_is_constant(density_slope, density, size):
    """A fluid that pushes as hard as it weighs, w = -1, keeps its density as space grows."""
    return density_slope == 0


def dilution_power(state=dark_energy_state):
    """How fast a fluid with this equation of state thins: 3 (1 + w)."""
    return 3 * (1 + state)


def friedmann_power(state):
    """The power of `size` that such a fluid adds to a^4 (H/H0)^2: 1 - 3 w."""
    return 1 - 3 * state


def _whole_power(power):
    """That power as a whole number, refusing any other: only whole powers stay exact."""
    if not isinstance(power, int | _Fraction) or power.denominator != 1:
        raise ChemError(
            f"a fluid thins as a whole power of distances only where 3 (1 + w) is a whole "
            f"number, and here it is {power}: ask `dilution` about any other equation of state"
        )
    return int(power)


def density_at(density_now, size, state):
    """What such a fluid weighed when distances were `size` of today's.

    The solution of `dilution` for constant w. Only whole powers of distance are exact, so an
    equation of state away from a third of a whole number is refused rather than rounded; Planck's
    own fitted value is one of those, and `dilution` is the way to ask about it.
    """
    if not size > 0:
        raise ChemError(f"distances must be above zero: they are {size}")
    return density_now / size ** _whole_power(dilution_power(state))


def state_parameter_at(size, now, drift):
    """Linder's two-parameter equation of state, w(a) = w0 + wa (1 - a).

    `now` is w0, the value today, and `drift` is wa, how much larger w was when space was small.
    A cosmological constant has w0 = -1 and wa = 0. Planck fits this form with wa free as well;
    `dark_energy_state` is its fit with wa held at zero.
    """
    return now + drift * (1 - size)


@theorem
def a_constant_equation_of_state_thins_a_fluid_as_a_power_of_distances():
    """Matter, radiation, and a fluid that thins like curvature each solve the fluid equation."""
    with given(_a > 0):
        return all(
            dilution(change(density, [(_a, 1)]), density, _a, state)
            for density, state in (
                (1 / _a**3, 0),
                (1 / _a**4, exact("1/3")),
                (1 / _a**2, exact("-1/3")),
            )
        )


@theorem
def the_four_terms_of_the_friedmann_sum_are_four_equations_of_state():
    """Radiation, matter, curvature and vacuum are w = 1/3, 0, -1/3 and -1.

    Curvature is not a fluid, but it enters the sum exactly as one with w = -1/3 would.
    """
    powers = tuple(friedmann_power(state) for state in (exact("1/3"), 0, exact("-1/3"), -1))
    return powers == (0, 1, 2, 4) and show(
        _friedmann_terms(_a, _m, _r, _k, _dark)
        == _r * _a ** powers[0]
        + _m * _a ** powers[1]
        + _k * _a ** powers[2]
        + _dark * _a ** powers[3]
    )


@theorem
def planck_measures_dark_energy_close_to_a_cosmological_constant():
    """Planck 2018 VI, with supernovae and acoustic oscillations, gives w0 = -1.03 +- 0.03.

    The reading agrees with -1, and it thins dark energy at under a sixth of the rate at which
    matter thins. The bound here is the one that `measured` carries, which is wider than Planck's
    own one-sigma error.
    """
    return agrees(dark_energy_state, exact(-1)) and abs(dilution_power()) * 6 < dilution_power(0)


@theorem
def matter_thins_with_the_volume_and_a_cosmological_constant_not_at_all():
    """Halve every distance and matter is eight times denser, while vacuum energy is unchanged."""
    half = exact("1/2")
    return (
        density_at(1, half, 0) == 8
        and density_at(1, half, exact("1/3")) == 16
        and density_at(1, half, -1) == 1
        and state_parameter_at(1, exact("-9/10"), exact("-1/5")) == exact("-9/10")
        and state_parameter_at(0, exact("-9/10"), exact("-1/5")) == exact("-11/10")
    )


@theorem
def the_fluid_laws_refuse_a_universe_with_nothing_in_it():
    """A fluid of no density, and distances of no size, are outside their ranges."""
    return (
        equation_of_state(-1, 1, -1)
        and not equation_of_state.applies(0, 0, 0)
        and dilution(0, 1, 1, -1)
        and not dilution.applies(0, 1, 0, -1)
        and vacuum_density_is_constant(0, 1, 1)
        and not vacuum_density_is_constant.applies(0, 0, 1)
    )


def expansion_squared(size, matter, radiation, curvature):
    """The square of H/H0, with vacuum fixed by today's four shares summing to one."""
    if not size > 0:
        raise ChemError(f"the scale factor must be above zero: it is {size}")
    return (
        _friedmann_terms(size, matter, radiation, curvature, 1 - matter - radiation - curvature)
        / size**4
    )


def expansion_rate(size, now=hubble_constant, matter=matter_share):
    """The positive expansion rate in the flat matter-and-vacuum model."""
    return now * sqrt(expansion_squared(size, matter, 0, 0))


def _after_radiation(rate, size):
    """Distances were over a hundredth of what they are today."""
    return size > exact("1/100")


@law(
    when=_after_radiation,
    source=(
        "Friedman (1922), doi:10.1007/BF01332580, and Carroll, Lecture Notes on General "
        "Relativity, arXiv:gr-qc/9712019, chapter 8, Cosmology"
    ),
)
def friedmann(rate, size):
    """What fills the universe sets how fast it expands. Space on the whole is flat.

    The normalized equation is certified in `flat_friedmann`. This check uses its
    positive root with Planck's bounded inputs and measures agreement in the rate.
    """
    return agrees(rate, expansion_rate(size))


@theorem
def the_flat_rate_is_the_positive_branch_of_the_constraint():
    """The certified flat case gives today's rate at today's size."""
    return flat_friedmann(1, 1, exact("0.315")) and not flat_friedmann.applies(
        1, exact("1/100"), exact("0.315")
    )


@theorem
def curvature_grows_in_radiation_but_not_in_vacuum_domination():
    """The curvature trend reverses between decelerating radiation and accelerating vacuum."""
    return (
        friedmann_acceleration(-1, 1, 0, 1, 0)
        and curvature_growth(-1, 1, 0, 1, 0)
        and friedmann_acceleration(1, 1, 0, 0, 1)
        and not curvature_growth.applies(1, 1, 0, 0, 1)
        and not friedmann_acceleration.applies(0, 0, 0, 0, 0)
        and not friedmann_constraint.applies(0, 0, 0, 0, 0, 0)
        and friedmann_constraint(1, 1, 0, 1, 0, 0)
        and radiation_bounds_expansion(1, 1, 0, 1, 0)
        and not radiation_bounds_expansion.applies(1, 1, 0, 0, 0)
    )


def _nearby(speed, distance):
    """The galaxy moves away at less than a tenth of the speed of light."""
    return speed * 10 < _c


@law(when=_nearby, source="Hubble (1929), doi:10.1073/pnas.15.3.168")
def hubble_law(speed, distance):
    """Galaxies move away from us in proportion to their distance.

    On average only: nearby galaxies also have motions of their own, of some hundreds of km/s.
    """
    return agrees(speed, hubble_constant * distance)


def redshift(size):
    """How much the light that left at that time has been stretched since then."""
    return 1 / size - 1


def temperature_at(size):
    """How hot the glow that fills the universe was."""
    # Light is stretched with space, so the glow cools as 1 / size.
    return background_temperature / size


def critical_density(rate):
    """The density at which space is flat."""
    # Friedmann's equation for flat space: H^2 = 8 pi G rho / 3.
    return 3 * rate**2 / (8 * pi * _constants.gravitational)


def age(size=1, now=hubble_constant, matter=matter_share):
    """The time since the beginning, when the universe had this size."""
    # Friedmann's equation for matter and dark energy, solved for the time.
    ratio = sqrt((1 - matter) / matter * size**3)
    return 2 * log(ratio + sqrt(ratio**2 + 1)) / (3 * now * sqrt(1 - matter))


# Planck's middle values without their errors, to compare formulas more sharply.
_middle = (quantity("67.4 km/s") / megaparsec, exact("0.315"))


@theorem
def the_universe_is_about_13_8_billion_years_old():
    """Planck gives 13.787 +- 0.020 billion years.

    Planck fits the expansion rate and the share of matter together. Here their errors count
    separately, and three times over, so the bounds are far wider than Planck's.
    """
    planck = quantity("13.787e9 yr")
    close = abs(age(1, *_middle) - planck) < quantity("0.02e9 yr")
    return agrees(age(), planck, within=quantity("3e9 yr")) and close


@theorem
def the_age_adds_up_from_the_expansion():
    """Growing by a small step takes the step over the size and the rate of expansion."""
    # Two sizes close together, around half of today's.
    step, size = exact("1e-9"), exact("1/2")
    passed = age(size + step, *_middle) - age(size - step, *_middle)
    expected = 2 * step / (size * expansion_rate(size, *_middle))
    return abs(passed / expected - 1) < exact("1e-12") and friedmann(hubble_constant, exact(1))


@theorem
def the_early_universe_needs_its_light_counted():
    """When atoms formed, distances were 1100 times smaller, and light still weighed a lot."""
    return not friedmann.applies(hubble_constant, exact("1/1100"))


@theorem
def a_galaxy_at_100_megaparsecs_leaves_at_6740_kilometres_per_second():
    """A galaxy 100 megaparsecs away leaves at 6740 km/s, as Hubble's law says.

    Faster than a tenth of light, the law is refused.
    """
    speed, away = quantity("6740 km/s"), 100 * megaparsec
    return hubble_law(speed, away) and not hubble_law.applies(quantity("1e5 km/s"), away)


@theorem
def flat_space_expands_at_its_own_escape_speed():
    """Take a ball of space at the critical density. Its edge just barely escapes."""
    # A rate of expansion close to today's, and a ball a megaparsec in radius.
    rate, radius = quantity("2.2e-18 s^-1"), megaparsec
    mass_ = critical_density(rate) * 4 * pi * radius**3 / 3
    return agrees(_orbits.escape_speed(_constants.gravitational * mass_, radius), rate * radius)


@theorem
def the_edge_of_expansion_is_its_own_schwarzschild_radius():
    """Where space recedes at light speed, the mass inside fits `curved_spacetime` exactly."""
    # A rate of expansion close to today's.
    rate = quantity("2.2e-18 s^-1")
    radius = _c / rate
    mass_ = critical_density(rate) * 4 * pi * radius**3 / 3
    return agrees(_curved.schwarzschild_radius(_constants.gravitational * mass_), radius)


@theorem
def space_holds_about_five_atoms_per_cubic_metre():
    """That is the critical density today, counted as hydrogen. Most of it is not atoms."""
    # Hydrogen atoms that would weigh as much as the critical density.
    atoms = critical_density(hubble_constant) / (mass(H) * _constants.dalton)
    return quantity("4.5 m^-3") < atoms < quantity("5.5 m^-3")


@theorem
def the_oldest_light_comes_from_a_glowing_gas():
    """It left when distances were 1090 times smaller, at about 2970 K."""
    size = exact("1/1090")
    return redshift(size) == 1089 and abs(temperature_at(size) - quantity("2971 K")) < quantity(
        "3 K"
    )


# A particle that annihilates in pairs leaves equilibrium once it is rare, and what is left of it
# today is set by its cross-section. Steigman, Dasgupta and Beacom solve the evolution analytically
# and match the solution to a numerical one.
_STEIGMAN = "steigman-2012"
_RELIC_SOURCE = "Steigman, Dasgupta and Beacom, Phys. Rev. D 86, 023506 (2012), eq. 20"
# Eq. 20 gives the coefficient without an error: one unit in its last digit.
_relic_scale = measured("9.92(1)e-28 cm^3/s", _STEIGMAN)


def _a_cold_relic(density_h2, cross_section, freeze_x, dof, relic_mass):
    """The mass is 0.1 GeV to 10 TeV, m/T is over 3/2 at freeze-out, and the rest are positive."""
    return (
        quantity("0.1 GeV") <= relic_mass <= quantity("1e4 GeV")
        and freeze_x > exact("3/2")
        and density_h2 > 0
        and cross_section > quantity("0 cm^3/s")
        and dof > 0
    )


@law(when=_a_cold_relic, source=_RELIC_SOURCE)
def thermal_relic(density_h2, cross_section, freeze_x, dof, relic_mass):
    """Today's share of a relic, times its cross-section, is fixed where it leaves equilibrium.

    `density_h2` is the relic's density parameter times h squared, `cross_section` its thermally
    averaged annihilation rate factor, `freeze_x` the mass over the temperature x* where it leaves
    equilibrium, and `dof` the relativistic degrees of freedom g* there. Eq. 20 gives
    Omega h^2 <sigma v> = 9.92e-28 cm^3/s (x*/g*^(1/2)) F, and for 0.1 GeV to 10 TeV the late
    annihilations make F between 0.97 and 1.07. That is checked squared, to keep it exact. Below
    0.1 GeV the paper does not bound F, so the law refuses.
    """
    retained = density_h2 * cross_section / (_relic_scale * freeze_x)
    return exact("0.97") ** 2 <= retained**2 * dof <= exact("1.07") ** 2


def _steigman_weak_relic(cross_section, relic_mass="100 GeV"):
    """The paper's 100 GeV example: x* = 22.2, and x*/g*^(1/2) = 2.4 above 10 GeV."""
    freeze_x = exact("22.2")
    return (
        exact("0.11"),
        quantity(cross_section),
        freeze_x,
        (freeze_x / exact("2.4")) ** 2,
        quantity(relic_mass),
    )


@theorem
def a_weak_cross_section_leaves_eleven_hundredths_of_the_critical_density():
    """At 100 GeV, 2.2e-26 cm^3/s leaves Omega h^2 = 0.11, and a strong one far less.

    Fig. 3 puts x* at 22.2 for this case, and eq. 24 gives x*/g*^(1/2) = 2.4 above 10 GeV. The
    strong cross-section 2e-15 cm^3/s of fig. 1 would leave a hundred billion times less. A 1 MeV
    relic is refused: it leaves equilibrium among the neutrinos, below the masses the paper bounds.
    """
    weak = _steigman_weak_relic("2.2e-26 cm^3/s")
    strong = _steigman_weak_relic("2e-15 cm^3/s")
    light = _steigman_weak_relic("2.2e-26 cm^3/s", "1e-3 GeV")
    return (
        thermal_relic(*weak)
        and thermal_relic.applies(*strong)
        and not thermal_relic(*strong)
        and not thermal_relic.applies(*light)
    )


@theorem
def planck_dark_matter_asks_for_2_0e_26_cubic_centimetres_a_second():
    """Planck's cold dark matter, Omega_c h^2 near 0.12, needs <sigma v> near 2.0e-26 cm^3/s.

    The dark matter share is the matter share less the baryons, both times h^2. Eq. 24 gives
    Omega h^2 <sigma v> near 2.4e-27 cm^3/s above 10 GeV, and the middle of Planck's numbers is
    used, as eq. 24 is accurate to 5% only.
    """
    h = middle(hubble_constant) / (quantity("100 km/s") / megaparsec)
    dark = middle(matter_share) * h**2 - middle(baryon_density_parameter)
    needed = quantity("2.4e-27 cm^3/s") / dark
    return quantity("1.95e-26 cm^3/s") < needed < quantity("2.05e-26 cm^3/s")


# Neutrinos in the expansion: radiation while they are fast, matter once they are slow.
_NEUTRINO_SOURCE = (
    "Lesgourgues and Pastor, Massive neutrinos and cosmology, Phys. Rep. 429, 307 (2006),"
    " doi:10.1016/j.physrep.2006.04.001, arXiv:astro-ph/0603494, Secs. 3.1 to 3.3, eqs. 9 to 12"
)
# Three families count as 3.046 once their late heating by electron-positron pairs is followed
# (Sec. 3.1). The paper's 93.14 eV in eq. 12 is a result of the calculation, not a measurement.
effective_neutrinos = exact("3.046")
neutrino_mass_scale = quantity("93.14 eV")


def neutrino_light_ratio(effective=effective_neutrinos):
    """How much fast neutrinos weigh next to the light: 7/8 (4/11)^(4/3) N_eff.

    The 7/8 is for fermions, and the (4/11)^(4/3) because the neutrinos missed the heat that
    electron-positron pairs gave the light, so they are cooler by (4/11)^(1/3) (eq. 11).
    """
    if not effective >= 0:
        raise ChemError("the effective number of neutrinos must not be below zero")
    return exact("7/8") * exp(exact("4/3") * log(exact("4/11"))) * effective


def _fast_neutrinos(radiation, light, effective):
    """The light's density is above zero and the effective number is not below zero."""
    return light > 0 * light and effective >= 0


@law(when=_fast_neutrinos, source=_NEUTRINO_SOURCE)
def neutrinos_join_the_radiation(radiation, light, effective):
    """While every neutrino is fast, the radiation is (1 + 7/8 (4/11)^(4/3) N_eff) times the light.

    Eq. 11 of Lesgourgues and Pastor (Sec. 3.2). It holds once the neutrinos have left
    equilibrium, at temperatures near 1 MeV, and as long as all of them still move near light
    speed.
    """
    return agrees(radiation, (1 + neutrino_light_ratio(effective)) * light)


def neutrino_share(total_mass):
    """Omega_nu h^2 = sum of the masses / 93.14 eV, for neutrinos that are slow today (eq. 12)."""
    return total_mass / neutrino_mass_scale


def _slow_neutrinos(share_h2, total_mass):
    """The summed mass is from 0.056 eV to below 1 keV.

    The oscillations give two masses of at least 0.047 eV and 0.009 eV. Both are far above the
    neutrinos' temperature today, 1.7e-4 eV, so they are slow, and a third mass too light to be
    slow adds next to nothing (Sec. 3.3). Near 1 keV the paper's count of relics no longer holds
    (Sec. 3.1)."""
    return quantity("0.056 eV") <= total_mass < quantity("1 keV")


@law(when=_slow_neutrinos, source=_NEUTRINO_SOURCE)
def massive_neutrinos_join_the_matter(share_h2, total_mass):
    """Slow relic neutrinos hold Omega_nu h^2 = sum of the masses / 93.14 eV.

    Eq. 12 of Lesgourgues and Pastor: each family has 3/11 as many relics as there are photons
    (eq. 9), and each weighs its mass. For high precision the paper's footnote asks for the
    distorted spectra of the relics instead.
    """
    return agrees(share_h2, neutrino_share(total_mass))


@theorem
def light_and_neutrinos_weigh_1_69_times_the_light():
    """With 3.046 families of fast neutrinos the radiation is 1.6918 times the light alone.

    Each family adds 7/8 (4/11)^(4/3) = 0.2271. The law accepts that, refuses a neutrino count
    below zero, and refuses a universe with no light."""
    light = quantity("1 J/m^3")
    radiation = (1 + neutrino_light_ratio()) * light
    return (
        exact("1.6917") < radiation / light < exact("1.6918")
        and exact("0.2271") < neutrino_light_ratio(1) < exact("0.2272")
        and neutrinos_join_the_radiation(radiation, light, effective_neutrinos)
        and not neutrinos_join_the_radiation(light, light, effective_neutrinos)
        and not neutrinos_join_the_radiation.applies(light, light, -1)
        and not neutrinos_join_the_radiation.applies(light, 0 * light, effective_neutrinos)
    )


@theorem
def three_neutrinos_of_15_ev_would_almost_close_the_universe():
    """At h = 0.7, three families of 15 eV make Omega_nu = 0.99, and of 16 eV 1.05.

    Lesgourgues and Pastor give this as the bound of Gershtein and Zeldovich, m_0 below about
    15 eV, from Omega_nu < 1 (Sec. 3.3). The lightest masses that oscillations allow, 0.056 eV in
    all, hold 0.13% of today's critical density at Planck's rate, a fraction 0.0042 of the matter.
    A sum of 0.01 eV, below what oscillations allow, and one of 1 keV are refused."""
    h_squared = exact("49/100")
    planck_h = middle(hubble_constant) / (quantity("100 km/s") / megaparsec)
    least = quantity("0.056 eV")
    least_share = neutrino_share(least) / planck_h**2
    law = massive_neutrinos_join_the_matter
    return (
        neutrino_share(quantity("45 eV")) / h_squared
        < 1
        < neutrino_share(quantity("48 eV")) / h_squared
        and exact("0.0013") < least_share < exact("0.0014")
        and exact("0.0041") < least_share / middle(matter_share) < exact("0.0043")
        and law(neutrino_share(least), least)
        and not law(neutrino_share(least), 2 * least)
        and not law.applies(exact(0), quantity("0.01 eV"))
        and not law.applies(exact(0), quantity("1 keV"))
    )
