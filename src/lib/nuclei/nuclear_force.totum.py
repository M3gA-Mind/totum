"""The force between two nucleons, from the pion that carries it, and the deuteron that it binds.

A neutron and a proton hold together as the deuteron, bound by 2.2 MeV. Yukawa's picture says why
the force has a reach and what sets it: it is carried by a particle with mass m, and a wave that
cannot be sent far dies away as e^(-r / L) over the length L = hbar / (m c). With the pion, the
lightest hadron, that is 1.4 fm.

The force is then drawn as the simplest well that does the job, a flat one of radius R and depth
V: inside it the radial wave is sin(K r), outside it fades as e^(-kappa r), and the two meet at the
edge where K cot(K R) = -kappa. Its depth is found from the binding energy. It is then held against
what the depth was not fitted to: how a slow neutron scatters off a proton (`scattering`) and
whether two nucleons with opposite spins bind.

This is a picture and not a derivation. What it fits, and what it does not:

- The radius R = 2.1 fm was chosen by hand so that the triplet scattering length comes out as
  measured. The depth of each well was then fitted: the triplet to the binding energy, and the
  singlet to its scattering length. So the triplet length and the binding energy are inputs, and
  the effective ranges of both wells, the share of the deuteron outside the well, and the effective
  range binding energy are the checks that are not.
- The checks are only roughly right. The triplet effective range comes out 1.7% above what was
  measured, outside the measured bounds, and the singlet one 15% below it.
- A force that depends only on the distance puts the deuteron wholly in an s-wave. It has a
  quadrupole moment, which a round state would not have, because the real force has a tensor part,
  which mixes in a d-wave. That part, forces between three nucleons, and the repulsion at less than
  0.5 fm are missing, as is the spin-orbit force that `shell_model` has to assume.
- The pion is one of many carriers. Yukawa's range is only the longest, which dominates beyond
  about 2 fm. The flat well stands for all of them together.
"""

from totum.numbers.units import middle

use("sources")

_constants = use("constants")
_hbar, _c = _constants.reduced_planck, _constants.speed_of_light
_binding, _isotopes = use("binding"), use("isotopes")
_calculus, _schrodinger = use("calculus"), use("schrodinger")
_particles, _scattering = use("particles"), use("scattering")
_proton, _neutron = _particles.proton, _particles.neutron

# The scattering lengths of a neutron and a proton, with spins alike (triplet) and opposite
# (singlet), and the effective ranges, are in row 6 of Table 4 (Houk and Wilson 1968, Houk 1971);
# the table was read in the paper, and so were the CODATA 2022 pages for the masses below. The pion
# masses, in `particles`, are those of the Particle Data Group (the 2026 listing, read online, has
# the charged pion at 139.57039(17) MeV, one unit finer in the error than the 2025 file used there).
# Babenko and Petrov, arXiv:0704.1024, Table 4, row Expt. [10, 12]
_triplet_length = measured("5.405(6) fm", "babenko-petrov-0704-1024")
_singlet_length = measured("-23.728(13) fm", "babenko-petrov-0704-1024")
_triplet_range = measured("1.738(7) fm", "babenko-petrov-0704-1024")
_singlet_range = measured("2.56(10) fm", "babenko-petrov-0704-1024")

# The proton, neutron, and deuteron masses, as energies. The deuteron's binding energy is the mass
# that its parts lack. The proton's CODATA value is shared by `particles` and `scattering`.
_proton_energy = _particles.proton_rest_energy
_neutron_energy = _particles.neutron_rest_energy
_deuteron_energy = _particles.deuteron_rest_energy
deuteron_binding = _proton_energy + _neutron_energy - _deuteron_energy

# One nucleon moving against the other has this mass, and so does a pair of neutrons if the first
# is a neutron.
reduced_mass = _proton.mass * _neutron.mass / (_proton.mass + _neutron.mass)
_neutron_pair_mass = _neutron.mass / 2

# The radius of the well, which was chosen by hand so that the triplet scattering length
# comes out as measured (see above).
well_radius = quantity("2.1 fm")

# 1 with an error of 1e-13: how well the halving below pins down an angle.
_ROUND = Quantity.bounded(exact(1), pi.dimension, exact("1e-13"))


def _printed(text):
    """A number as it is printed in a docstring here, with its unit if it has one.

    Its last digit is rounded, so it stands for half a unit of that digit either way.
    """
    number, _, unit = text.partition(" ")
    half = exact("0.5") / 10 ** len(number.partition(".")[2])
    if not unit:
        return Quantity(exact(number), error=half, measured=True)
    one = quantity(f"1 {unit}")
    return Quantity(exact(number) * one.value, one.dimension, half * one.value, measured=True)


def _reads(value, text):
    """The value is the number printed in `text`, to the error of its sources and the rounding.

    The two together are what `agrees` is told to allow, so that a value with a wide error is
    held to the digits, and is not turned away for being wide. Nothing else is allowed. It checks
    that the numbers in the docstrings are those that the program works out: it is not a claim
    about nature, and the claims are stated beside it.
    """
    printed = _printed(text)
    return agrees(value, printed, within=Quantity(value.error + printed.error, value.dimension))


def _need(**values):
    """Refuse a value that is not above zero, saying which it was."""
    for name, x in values.items():
        try:
            fine = x > 0 * x
        except TypeError, ChemError:
            raise ChemError(f"the {name} must be a quantity above zero: {x!r}") from None
        if not fine:
            raise ChemError(f"the {name} must be above zero: it is {x}")


def pion_range(mass_):
    """The reach of a force that a particle of this mass carries: hbar / (m c).

    A wave of the field of that particle cannot go further than the energy m c^2 it costs, over
    the time it lasts (Yukawa 1935). For a massless one, the reach is not bounded.
    """
    _need(mass=mass_)
    return _hbar / (mass_ * _c)


def yukawa(strength, reach, distance):
    """The energy of two nucleons at this distance: -strength e^(-r / reach) / r."""
    _need(strength=strength, reach=reach, distance=distance)
    return -strength * exp(-distance / reach) / distance


def _halve(is_above, low, high):
    """Find where `is_above` turns from true to false, by 45 halvings of the interval.

    The answer is in the interval that is left, which is 2^-45 times as wide as the one before.
    """
    for _ in range(45):
        mid = (low + high) / 2
        low, high = (mid, high) if is_above(mid) else (low, mid)
    return (low + high) / 2 * _ROUND


def _angle_of_triplet(y):
    """The K R in (pi/2, pi) with K R cot(K R) = -y, where y = kappa R: the bound s-wave."""
    # x cos(x) + y sin(x) falls from y at pi/2 to -pi at pi, and falls all the way between.
    return _halve(lambda x: x * cos(x) + y * sin(x) > 0, exact("1.5707963"), exact("3.1415926"))


def _angle_of_singlet(length_over_radius):
    """The K R in (0, pi/2) with tan(K R) = c K R, where c = 1 - a / R: the length a < -R."""
    c = 1 - length_over_radius
    return _halve(lambda z: sin(z) - c * z * cos(z) < 0, exact("1e-6"), exact("1.5707963"))


def _wavenumber_squared(binding, mass_):
    """kappa^2, where the wave outside the well fades as e^(-kappa r): 2 m B / hbar^2."""
    return 2 * mass_ * binding / _hbar**2


def _weakly_bound(radius, binding, mass_):
    """The radius, binding energy and mass are above zero, and kappa R is at most 1."""
    try:
        if not all(x > 0 * x for x in (radius, binding, mass_)):
            return False
        return _wavenumber_squared(binding, mass_) * radius**2 <= 1
    except TypeError, ChemError:
        return False


def _depth_by_stepping(radius, binding, mass_):
    """Step the radial equation through the well, and change the depth until the wave fits.

    Inside, u'' = -(K^2) u, from u = 0 at the centre. At the edge the wave must have the slope
    u' = -kappa u, to continue as e^(-kappa r). The slope is found from the last five steps. It is
    too high when the depth is too low, so the depth is halved in on. The steps are Numerov's:
    each value from the two before it, with an error of order step^6.
    """
    # Length is counted in radii, so the edge is at 1.
    y = middle(_wavenumber_squared(binding, mass_) * radius**2).value
    kappa_r = middle(sqrt(y)).value
    steps = 400
    h = exact(1) / steps

    def edge_slope_plus(big_squared):
        """u' + kappa u at the edge, for K^2 R^2 = big_squared: zero at the right depth."""
        g = big_squared
        k = h * h / 12
        # The first step from u = 0, u' = 1 follows from the series of sin(K r) / K.
        u = [exact(0), h * (1 - g * h**2 / 6 + g**2 * h**4 / 120 - g**3 * h**6 / 5040)]
        for _ in range(steps - 1):
            top = 2 * (1 - 5 * k * g) * u[-1] - (1 + k * g) * u[-2]
            u.append(exact(round(top / (1 + k * g) * 10**30)) / 10**30)
        w = u[-5:][::-1]
        slope = (25 * w[0] - 48 * w[1] + 36 * w[2] - 16 * w[3] + 3 * w[4]) / (12 * h)
        return slope + kappa_r * w[0]

    # K^2 R^2 = x^2 lies between 1 (where the wave has not yet turned) and 9.8 (just under pi^2).
    low, high = exact(1), exact("9.8")
    for _ in range(40):
        mid = (low + high) / 2
        low, high = (mid, high) if edge_slope_plus(mid) > 0 else (low, mid)
    x_squared = (low + high) / 2
    return _hbar**2 * (x_squared + y) / (2 * mass_ * radius**2)


@reduction(
    of=_depth_by_stepping,
    when=_weakly_bound,
    tried=[
        (quantity("2.1 fm"), quantity("2.2246 MeV"), reduced_mass),
        (quantity("1.5 fm"), quantity("1 MeV"), reduced_mass),
        (quantity("3 fm"), quantity("4 MeV"), reduced_mass),
    ],
    within=exact("1e-5"),
)
def well_depth(radius, binding, mass_):
    """The depth of a flat well of this radius that binds two particles by this energy.

    Inside, the s-wave is sin(K r) with K^2 = 2 m (V - B) / hbar^2, and outside it is e^(-kappa r).
    Their slopes meet where K R cot(K R) = -kappa R, which has one answer with K R between pi/2
    and pi, found here by halving. The bounds cover the halving.
    """
    _need(radius=radius, binding=binding, mass=mass_)
    y = _wavenumber_squared(binding, mass_) * radius**2
    x = _angle_of_triplet(middle(sqrt(y)).value)
    return _hbar**2 * (x**2 + y) / (2 * mass_ * radius**2)


def well_depth_from_length(length, radius, mass_):
    """The depth of a flat well of this radius with this scattering length, below minus the radius.

    A scattering length a = R (1 - tan(k0 R) / (k0 R)) that is below minus R belongs to a well that
    does not bind, with k0 R below pi/2. The depth is hbar^2 k0^2 / (2 m).
    """
    _need(radius=radius, mass=mass_)
    if not middle(length) < -middle(radius):
        raise ChemError(
            f"the scattering length must be below minus the radius, {-radius}: {length}"
        )
    z = _angle_of_singlet(middle(length / radius).value)
    return _hbar**2 * z**2 / (2 * mass_ * radius**2)


def _wavenumber(depth, mass_):
    """k0, where the depth is hbar^2 k0^2 / (2 m): the wavenumber of the well at zero energy."""
    return sqrt(2 * mass_ * depth) / _hbar


def scattering_length(depth, radius, mass_):
    """The length of a slow s-wave off the well, R (1 - tan(k0 R) / (k0 R)), from `scattering`."""
    _need(depth=depth, radius=radius, mass=mass_)
    return _scattering.scattering_length(_wavenumber(depth, mass_), radius)


def effective_range(depth, radius, mass_):
    """The effective range of the well, r = R - R^3 / (3 a^2) - 1 / (k0^2 a) (Bethe 1949).

    It sets the first change of k cot(delta) = -1 / a + r k^2 / 2 with energy. That is written out
    for a well by expanding the matching of slopes in k^2.
    """
    a, k0 = scattering_length(depth, radius, mass_), _wavenumber(depth, mass_)
    return radius - radius**3 / (3 * a**2) - 1 / (k0**2 * a)


def share_outside(depth, radius, binding, mass_):
    """The chance to find the two nucleons further apart than the radius of the well.

    The wave is sin(K r) inside and sin(K R) e^(-kappa (r - R)) outside, and the chance is the
    area of its square beyond R, over the whole area.
    """
    _need(depth=depth, radius=radius, binding=binding, mass=mass_)
    kappa = sqrt(_wavenumber_squared(binding, mass_))
    big = sqrt(_wavenumber(depth, mass_) ** 2 - kappa**2)
    inside = radius / 2 - sin(2 * big * radius) / (4 * big)
    outside = sin(big * radius) ** 2 / (2 * kappa)
    return outside / (inside + outside)


def _slow_and_flat(binds, depth, radius, mass_):
    """The depth, radius and mass are above zero, and the depth is under a tenth of m c^2."""
    try:
        return all(x > 0 * x for x in (depth, radius, mass_)) and depth * 10 < mass_ * _c**2
    except TypeError, ChemError:
        return False


@law(
    when=_slow_and_flat,
    source=(
        "Tong, Quantum Mechanics (Cambridge lecture notes), section 4.2.2, Bound States "
        "in 3d, with Eq. 2.38 of section 2.3.1: the s-wave of a spherical well is the "
        "odd solution of the one-dimensional well, which exists only if 2 m V0 "
        "a^2/hbar^2 > pi^2/4, that is, k0 a > pi/2 (shallow wells in three dimensions "
        "hold no bound state); Fitzpatrick, Quantum Mechanics (University of Texas "
        "lecture notes), Scattering Theory, Resonances, Eq. 1345: sqrt(2 m |V0| "
        "a^2/hbar^2) = pi/2 is the condition for a bound state at zero energy"
    ),
)
def s_wave_binds(binds: bool, depth, radius, mass_):
    """A flat well holds a bound s-wave exactly when k0 R is above pi/2, and not otherwise.

    The wave is sin(K r) inside, and it can fade outside only if it has turned past its top by the
    edge. At k0 R = pi/2 the binding energy is zero, and below it no state is bound. Slow
    nucleons only: the depth is under a tenth of the rest energy m c^2 of the pair's mass.
    """
    return binds == (_wavenumber(depth, mass_) * radius > pi / 2)


# The wells that follow: the triplet is fitted to the binding energy and the singlet to its
# scattering length. They have the same radius.
triplet_depth = well_depth(well_radius, deuteron_binding, reduced_mass)
singlet_depth = well_depth_from_length(_singlet_length, well_radius, reduced_mass)


@theorem
def the_pion_reaches_1_4_femtometres():
    """hbar / (m c) is 1.41 fm for the charged pion, and 1.46 fm for the neutral, which is lighter.

    The masses are from the Particle Data Group, in `particles`. A heavier carrier reaches less far.
    """
    charged = pion_range(_particles.charged_pion.mass)
    neutral = pion_range(_particles.neutral_pion.mass)
    return _reads(charged, "1.41 fm") and _reads(neutral, "1.46 fm") and neutral > charged


@theorem
def a_pion_cloud_fades_as_the_pions_reach_says():
    """e^(-r / L) / r solves (laplacian - 1 / L^2) phi = 0 away from the middle, and 1 / r does not.

    L is the pion's reach, here 3/2 for a number. The charge that carries no mass, 1 / r, has no
    reach: it is the Coulomb force, which solves laplacian phi = 0 and no more.
    """
    reach = exact("3/2")

    def screened(x, y, z):
        """The Yukawa form e^(-r / L) / r, as a series around a point."""
        r = _calculus.root(x**2 + y**2 + z**2)
        return _calculus.exponential(-r / reach) / r

    def bare(x, y, z):
        """The Coulomb form 1 / r."""
        return 1 / _calculus.root(x**2 + y**2 + z**2)

    (x, y, z) = _calculus.variables(exact(1), exact(2), exact(2))
    wave, coulomb = screened(x, y, z), bare(x, y, z)
    return (
        agrees(_schrodinger.laplacian(wave).value, wave.value / reach**2)
        and agrees(_schrodinger.laplacian(coulomb).value, 0)
        and not agrees(_schrodinger.laplacian(coulomb).value, coulomb.value / reach**2)
    )


@theorem
def the_yukawa_energy_has_the_sign_and_reach_of_the_pion():
    """It pulls (below zero), and at three reaches it is e^-3 of the pull that 1 / r would give."""
    reach = pion_range(_particles.charged_pion.mass)
    strength = quantity("1 MeV") * quantity("1 fm")
    near, far = quantity("1 fm"), 3 * reach
    ratio = yukawa(strength, reach, far) / (-strength / far)
    return yukawa(strength, reach, near) < 0 * strength / near and agrees(ratio, exp(-3))


@theorem
def the_mass_the_deuteron_lacks_is_its_binding_energy_from_two_sources():
    """CODATA masses give 2.224566 MeV, and the atomic masses of `binding` agree.

    The second set is the 2020 atomic mass evaluation, weighed separately, with electrons counted.
    """
    atomic = _binding.binding_energy(_isotopes.isotope(H, 2))
    return _reads(deuteron_binding, "2.224566 MeV") and agrees(deuteron_binding, atomic)


@theorem
def a_well_34_megaelectronvolts_deep_holds_the_deuteron():
    """A well of radius 2.1 fm and the depth found from the binding energy: 33.73 MeV.

    It binds, as the law says, and the wave outside is much wider than the well: the neutron and
    proton are further apart than 2.1 fm 63% of the time, because 1 / kappa is 4.3 fm.
    """
    depth = triplet_depth
    outside = share_outside(depth, well_radius, deuteron_binding, reduced_mass)
    return (
        _reads(depth, "33.73 MeV")
        and s_wave_binds(True, depth, well_radius, reduced_mass)
        and _reads(outside, "0.63")
    )


@theorem
def the_triplet_well_gives_the_measured_length_and_nearly_the_measured_range():
    """The well fits the binding energy and its radius was chosen for the length; the range is not.

    The scattering length it gives, 5.410 fm, is inside the measured 5.405(6) fm. The effective
    range, 1.767 fm, is 1.7% above the measured 1.738(7) fm and outside its bounds: a flat well
    does not have the shape of the real force.

    The claim is that they disagree, by more than the errors of the source. The 1.7% is a record
    of the miss, read to the digits printed and to the source's errors. The model has no error
    budget of its own to say how large a miss it should have, so "nearly" in the name is not a
    claim: no limit is set on the miss.
    """
    length = scattering_length(triplet_depth, well_radius, reduced_mass)
    reach = effective_range(triplet_depth, well_radius, reduced_mass)
    return (
        agrees(length, _triplet_length)
        and not agrees(reach, _triplet_range)
        and _reads(reach, "1.767 fm")
        and _reads(reach / _triplet_range - 1, "0.017")
    )


@theorem
def the_effective_range_of_the_well_is_what_its_own_waves_give():
    """k cot(delta) from the matched waves of `scattering` gives the same range, from low energy.

    At k = 0.1 per fm, 2 (k cot(delta) + 1 / a) / k^2 is 1.772 fm: 0.3% above the formula, the
    difference being the next term of the series in k^2.
    """
    k = quantity("0.1 fm^-1")
    a = scattering_length(triplet_depth, well_radius, reduced_mass)
    k0 = _wavenumber(triplet_depth, reduced_mass)
    tangent = _scattering.square_well_tan_shift(k, k0, well_radius)
    from_waves = 2 * (k / tangent + 1 / a) / k**2
    formula = effective_range(triplet_depth, well_radius, reduced_mass)
    # The next term of the series is of the order of r (k r)^2, when the shape of the well is
    # not extreme. That is an order of magnitude and not a proved bound, so the claim is only that
    # the difference is above zero, below it, and the percentage printed.
    next_term = formula * (k * formula) ** 2
    return (
        from_waves > formula
        and from_waves - formula < next_term
        and _reads(from_waves / formula - 1, "0.003")
    )


@theorem
def effective_range_theory_gives_the_binding_energy_from_the_length_and_range():
    """kappa = (1 - sqrt(1 - 2 r / a)) / r from a and r gives 2.2 MeV: 1% off for the well.

    The well's own length and range give 2.25 MeV, 1% above what it was fitted to. The difference
    is the next term of the expansion, which is cut off. The measured length and range give
    2.22 MeV to the bounds of 0.3 MeV: the range was itself defined with the deuteron in view, so
    that is a check of the form and not of the measurement.
    """
    a = scattering_length(triplet_depth, well_radius, reduced_mass)
    r = effective_range(triplet_depth, well_radius, reduced_mass)
    by_the_well = _scattering.deuteron_binding(a, r, reduced_mass)
    by_measurement = _scattering.deuteron_binding(_triplet_length, _triplet_range, reduced_mass)
    return (
        not agrees(by_the_well, deuteron_binding)
        and _reads(by_the_well / deuteron_binding - 1, "0.01")
        and agrees(
            by_measurement,
            deuteron_binding,
            within=Quantity(
                by_measurement.error + deuteron_binding.error, by_measurement.dimension
            ),
        )
    )


@theorem
def with_opposite_spins_the_same_radius_does_not_bind():
    """The singlet well, fitted to the length -23.7 fm, is 21.65 MeV deep, and k0 R is 1.517.

    So the pair is not bound, as measured: its scattering length is negative. The well is 12 MeV
    shallower than the triplet one, so the force depends on spin. A well 7% deeper would bind
    (the depth where k0 R reaches pi / 2), so the pair is only just short: the state it almost has
    is why the length is so large. The length is what the depth was fitted to. The effective range,
    2.18 fm, is not, and it is 15% below the measured 2.56(10) fm, outside its bounds. The 15% is
    a record of the miss, to the digits printed and the source's errors; no limit is set on it.
    """
    k0 = _wavenumber(singlet_depth, reduced_mass)

    # The depth at which the well first binds is where k0 R = pi / 2.
    threshold = (pi * _hbar / (2 * well_radius)) ** 2 / (2 * reduced_mass)
    length = scattering_length(singlet_depth, well_radius, reduced_mass)
    reach = effective_range(singlet_depth, well_radius, reduced_mass)
    return (
        _reads(singlet_depth, "21.65 MeV")
        and s_wave_binds(False, singlet_depth, well_radius, reduced_mass)
        and not s_wave_binds(True, singlet_depth, well_radius, reduced_mass)
        and s_wave_binds(True, threshold * exact("1.001"), well_radius, reduced_mass)
        and not s_wave_binds(True, threshold * exact("0.999"), well_radius, reduced_mass)
        and _reads(threshold / singlet_depth - 1, "0.07")
        and k0 * well_radius < pi / 2
        and agrees(length, _singlet_length)
        and triplet_depth > singlet_depth
        and _reads(triplet_depth - singlet_depth, "12 MeV")
        and not agrees(reach, _singlet_range)
        and _reads(reach, "2.18 fm")
        and _reads(reach / _singlet_range - 1, "-0.15")
    )


@theorem
def two_neutrons_in_the_singlet_well_do_not_bind():
    """Two neutrons in an s-wave must have opposite spins, and the same singlet well holds no state.

    A neutron pair has half a neutron's mass, 0.07% off that of a neutron and a proton, which
    does not bring it near binding. This assumes that the force between two neutrons is that
    between a neutron and a proton with opposite spins, which is only roughly true, so it is
    not a prediction of the neutron-neutron length. It agrees with the dineutron never having been
    found as a bound state.
    """
    pair_depth = singlet_depth
    return (
        s_wave_binds(False, pair_depth, well_radius, _neutron_pair_mass)
        and not s_wave_binds(True, pair_depth, well_radius, _neutron_pair_mass)
        and _reads(abs(_neutron_pair_mass / reduced_mass - 1), "0.0007")
    )


@theorem
def a_depth_that_the_law_does_not_cover_is_outside_its_range():
    """A well of 60 MeV is over a tenth of the pair's rest energy; a negative radius is none."""
    case = (triplet_depth, well_radius, reduced_mass)
    return (
        s_wave_binds.applies(True, *case)
        and not s_wave_binds.applies(True, quantity("60 MeV"), well_radius, reduced_mass)
        and not s_wave_binds.applies(True, triplet_depth, -well_radius, reduced_mass)
        and not well_depth.applies(quantity("2.1 fm"), quantity("100 MeV"), reduced_mass)
        and well_depth.applies(quantity("2.1 fm"), quantity("2.2246 MeV"), reduced_mass)
    )
