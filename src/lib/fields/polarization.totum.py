"""Which way light shakes, and how filters and crystals change it.

Light that moves along z shakes across it. Its state has two amplitudes, for x and y, and a
filter or a crystal is a matrix of two by two (Jones). The same numbers describe a bright beam
and a single photon: for a photon, the squared sizes are chances.
"""

_calculus = use("calculus")
_counting = use("counting")
_m = use("matrices")
_momentum = use("angular_momentum")
_optics = use("optics")
_spin = use("spin")

# One half, and i, the square root of -1, as an exact amplitude.
_half = exact("1/2")
_i = amplitude(0, 1)

# Light that shakes along x, and light that shakes along y.
horizontal = _m.column(amplitude(1), amplitude(0))
vertical = _m.column(amplitude(0), amplitude(1))


def linear(angle):
    """Light that shakes along one line, at an angle from the x axis."""
    return _m.column(cos(angle) * amplitude(1), sin(angle) * amplitude(1))


def circular(turn):
    """Light whose shaking goes round: `turn` is +1 or -1 for the two ways."""
    _counting.no_truth_values(turn=turn)
    return _m.column(amplitude(1) / sqrt(2), _i * turn / sqrt(2))


def filter_at(angle):
    """A filter that passes only light shaking along one line."""
    # The filter keeps only the part of the light along its line: the outer
    # product of that line with itself.
    state = linear(angle)
    return state @ state.dagger


def retarder(angle, delay):
    """A crystal plate that holds back the shaking across its axis by a part of a turn.

    `delay` is in radians: pi / 2 for a quarter-wave plate, and pi for a half-wave plate.
    """
    # The part along the axis passes as it is, and the part across it is held
    # back by `delay`.
    along, across = filter_at(angle), filter_at(angle + pi / 2)
    return along + across * phase(delay)


def brightness(state):
    """The share of the light that is left, or the chance that a photon is still there."""
    return _m.average(_m.identity(2) * amplitude(1), state)


@law(
    always=(
        "The angle is the one between the filter and light that shakes along one line, "
        "and the share is cos^2 of it at every angle."
    ),
    source="OpenStax, University Physics Volume 3, §1.7, Polarization",
)
def malus(share, angle):
    """A filter passes cos^2 of the angle between it and the light (Malus)."""
    return agrees(share, cos(angle) ** 2)


def stokes(state):
    """Three numbers that can be measured with filters: the light's place on a sphere.

    They are the averages of the Pauli matrices: along x against y, along the two diagonals,
    and round one way against the other (Stokes and Poincare).
    """
    # Taken in the order z, x, y: along x against y first, then the diagonals,
    # then the circles.
    x, y, z = _m.pauli
    return tuple(_m.average(s, state) for s in (z, x, y))


def _a_filter_and_a_beam(filter_, state):
    """The filter is a matrix of two by two, and the state is a column of two amplitudes."""
    return filter_.shape == (2, 2) and state.shape == (2, 1)


@law(when=_a_filter_and_a_beam)
def filters_only_take_away(filter_, state):
    """No filter makes light brighter."""
    left, before = brightness(filter_ @ state), brightness(state)
    return agrees(left, before) or left < before


# Turning the light about its own path, as a matrix. Its eigenvalues are the photon's spin.
helicity = _m.pauli_y


_admittance_in, _admittance_out = unknown("Y_in"), unknown("Y_out")
_reflection, _transmission = unknown("r"), unknown("t")
_interface = (_admittance_in, _admittance_out, _reflection, _transmission)
_matching_case = [
    _admittance_in == 1,
    _admittance_out == 3 / 2,
    _reflection == -1 / 5,
    _transmission == 4 / 5,
]
_MAXWELL_INTERFACE = "Ellingson, Electromagnetics II, §1.4, Electromagnetic Field Theory: A Review"
_electric_before, _electric_after = unknown("E_before", "V/m"), unknown("E_after", "V/m")
_magnetic_before, _magnetic_after = (
    unknown("n_cross_H_before", "A/m"),
    unknown("n_cross_H_after", "A/m"),
)
_surface_current = unknown("K_free", "A/m")
_electric_unit, _magnetic_unit = quantity("1 V/m"), quantity("1 A/m")


@law(
    always="Across fixed interfaces with a finite rate of change of magnetic flux density.",
    over=(_electric_before, _electric_after),
    source=_MAXWELL_INTERFACE,
    agreement=True,
)
def tangential_electric_jump(electric_before, electric_after):
    """A tangential electric component matches across a fixed interface (Faraday's law)."""
    return electric_before, electric_after


@law(
    always="Across fixed interfaces with finite displacement current density.",
    over=(_magnetic_before, _magnetic_after, _surface_current),
    source=_MAXWELL_INTERFACE,
    agreement=True,
)
def tangential_magnetic_jump(magnetic_before, magnetic_after, surface_current):
    """The jump in the cross product of n and H equals the free surface current.

    The normal n points from the first medium into the second. This condition follows from
    the Ampère-Maxwell law on a vanishing loop across the interface.
    """
    return magnetic_after - magnetic_before, surface_current


def _propagates(incident, outgoing, reflected, transmitted):
    """Both wave admittances are positive."""
    return incident > 0, outgoing > 0


@law(
    when=_propagates,
    over=_interface,
    from_=[
        (
            tangential_electric_jump,
            ((1 + _reflection) * _electric_unit, _transmission * _electric_unit),
        )
    ],
    example=_matching_case,
)
def tangential_electric_is_continuous(incident, outgoing, reflected, transmitted):
    """At a planar interface, the tangential electric amplitudes match across the boundary."""
    return 1 + reflected == transmitted


@law(
    when=_propagates,
    over=_interface,
    from_=[
        (
            tangential_magnetic_jump,
            (
                _admittance_in * (1 - _reflection) * _magnetic_unit,
                _admittance_out * _transmission * _magnetic_unit,
                0 * _magnetic_unit,
            ),
        )
    ],
    example=_matching_case,
)
def tangential_magnetic_is_continuous(incident, outgoing, reflected, transmitted):
    """The backward reflected wave contributes with the opposite sign to the tangential field."""
    return incident * (1 - reflected) == outgoing * transmitted


_matching = [tangential_electric_is_continuous, tangential_magnetic_is_continuous]


@law(when=_propagates, over=_interface, from_=_matching, example=_matching_case)
def fresnel_reflection(incident, outgoing, reflected, transmitted):
    """Fresnel reflection for electric amplitudes tangential to a lossless interface."""
    return (incident + outgoing) * reflected == incident - outgoing


@law(when=_propagates, over=_interface, from_=_matching, example=_matching_case)
def fresnel_transmission(incident, outgoing, reflected, transmitted):
    """Fresnel transmission for electric amplitudes tangential to a lossless interface."""
    return (incident + outgoing) * transmitted == 2 * incident


@law(when=_propagates, over=_interface, from_=_matching, example=_matching_case)
def fresnel_preserves_power(incident, outgoing, reflected, transmitted):
    """Incident power equals the reflected and transmitted powers for propagating real waves."""
    return incident == incident * reflected**2 + outgoing * transmitted**2


def _tangential_amplitudes(incident, outgoing):
    """Solve the Fresnel reflection law and the tangential electric boundary condition."""
    reflection = (incident - outgoing) / (incident + outgoing)
    return reflection, 1 + reflection


def fresnel_amplitudes(index_a, index_b, cosine_in, cosine_out):
    """Signed (reflection, transmission) pairs for s and then p tangential electric fields.

    The media are transparent and nonmagnetic. The cosines are those of the incident and
    refracted rays, measured from the normal. A negative real amplitude reverses the field's
    phase by half a turn. When one cosine vanishes, the pairs are their grazing limits.
    """
    _counting.no_truth_values(
        index_a=index_a, index_b=index_b, cosine_in=cosine_in, cosine_out=cosine_out
    )
    across = _tangential_amplitudes(index_a * cosine_in, index_b * cosine_out)
    # For p, multiply both admittances n/cos(theta) by the product of the cosines.
    within = _tangential_amplitudes(index_a * cosine_out, index_b * cosine_in)
    return across, within


def reflected(index_a, index_b, cosine_in, cosine_out):
    """The shares reflected, for shaking across the plane of the rays and within it (Fresnel)."""
    across, within = fresnel_amplitudes(index_a, index_b, cosine_in, cosine_out)
    return across[0] ** 2, within[0] ** 2


_index_a, _index_b, _tangent = (unknown(name) for name in ("n_a", "n_b", "tan_in"))


def _brewster_range(index_a, index_b, tangent):
    """Both indices and the candidate tangent are positive."""
    return index_a > 0, index_b > 0, tangent > 0


@law(
    when=_brewster_range,
    over=(_index_a, _index_b, _tangent),
    from_=[(fresnel_reflection, (_index_a * _tangent, _index_b, 0, 1))],
    example=[_index_a == 1, _index_b == 4 / 3, _tangent == 4 / 3],
)
def brewster_tangent(index_a, index_b, tangent):
    """The complementary ray angles with zero p reflection obey n_a tan(theta_in) = n_b.

    With complementary angles the outgoing cosine is the incident sine. Scale both p
    admittances by the outgoing cosine so they become n_a tan(theta_in) and n_b.
    Zero reflection requires them to be equal. The equality also satisfies Snell's law,
    since the outgoing sine is the incident cosine. With equal indices every angle
    has zero reflection.
    """
    return index_a * tangent == index_b


def glare_angle_tangent(index_a, index_b):
    """The tangent of the angle at which reflected light shakes in one direction (Brewster)."""
    _counting.no_truth_values(index_a=index_a, index_b=index_b)
    # Solve brewster_tangent for the incident tangent.
    return index_b / index_a


@theorem
def a_surface_current_changes_the_tangential_magnetic_field():
    """A sheet current changes the tangential H field while the tangential E field matches."""
    electric = 2 * _electric_unit
    before, after = _magnetic_unit, 3 * _magnetic_unit
    return (
        tangential_electric_jump(electric, electric)
        and not tangential_electric_jump(electric, -electric)
        and tangential_magnetic_jump(before, after, 2 * _magnetic_unit)
        and not tangential_magnetic_jump(before, after, -2 * _magnetic_unit)
    )


@theorem
def normal_incidence_matches_a_pair_of_dielectrics():
    """For admittances 1 and 3/2, reflection is -1/5 and transmission is 4/5."""
    laws = [*_matching, fresnel_reflection, fresnel_transmission, fresnel_preserves_power]
    valid = (1, 3 / 2, -1 / 5, 4 / 5)
    evanescent = (1, 0, -1 / 5, 4 / 5)
    return (
        all(item.applies(*valid) and item(*valid) for item in laws)
        and all(not item.applies(*evanescent) for item in laws)
        and reflected(1, 3 / 2, 1, 1) == (1 / 25, 1 / 25)
    )


# A few angles in radians, to turn the filters below to.
_angles = tuple(exact(x) for x in ("0", "1/3", "1", "2"))


@theorem
def filters_follow_malus():
    """A filter at any angle to horizontal light passes cos^2 of that angle."""
    return all(malus(brightness(filter_at(a) @ horizontal), a) for a in _angles) and not malus(
        brightness(filter_at(exact(1)) @ horizontal), exact("1.1")
    )


@theorem
def a_filter_between_two_crossed_ones_lets_light_through():
    """Two crossed filters pass nothing. Put a third between them, and a quarter comes out.

    Looking changes the light, so adding a filter can leave more.
    """
    crossed = filter_at(pi / 2) @ horizontal
    through = filter_at(pi / 2) @ filter_at(pi / 4) @ horizontal
    return agrees(brightness(crossed), 0) and agrees(brightness(through), exact("1/4"))


@theorem
def many_small_steps_turn_light_without_loss():
    """With 20 filters, each turned a little more, 88% arrives shaking at a right angle."""
    state = horizontal

    # Each filter is turned 4.5 degrees more than the last, so the twentieth
    # stands at 90.
    for k in range(1, 21):
        state = filter_at(k * pi / 40) @ state
    return exact("0.88") < brightness(state) < exact("0.89")


@theorem
def a_filter_twice_is_a_filter_once():
    """Using a filter twice does what using it once does, like any projection.

    A filter is also something that can be measured, and it never makes light
    brighter.
    """
    once = filter_at(exact(1))
    return (
        _m.same(once @ once, once)
        and _m.observable(once)
        and filters_only_take_away(once, circular(1))
    )


@theorem
def a_filter_takes_two_amplitudes_and_gives_two():
    """A filter of three by three, or a state of three amplitudes, is refused, not found to fail."""
    once, beam = filter_at(exact(1)), circular(1)
    three = _m.identity(3)
    return (
        filters_only_take_away.applies(once, beam)
        and not filters_only_take_away.applies(three, beam)
        and not filters_only_take_away.applies(
            once, _m.column(amplitude(1), amplitude(0), amplitude(0))
        )
    )


@theorem
def a_quarter_wave_plate_makes_light_go_round():
    """At 45 degrees it turns a straight shake into a circle, and a second one turns it back."""
    plate = retarder(pi / 4, pi / 2)
    once = plate @ horizontal

    # The third Stokes number measures going round. Two plates turn
    # horizontal into vertical.
    return agrees(abs(stokes(once)[2]), 1) and agrees(stokes(plate @ once)[0], -1)


@theorem
def a_half_wave_plate_mirrors_the_direction():
    """Light at 0 comes out at twice the angle of the plate."""
    angle = exact("1/3")
    made = retarder(angle, pi) @ horizontal

    # A filter at twice the plate's angle passes all the light, and the plate
    # loses none: its matrix is unitary.
    share = brightness(filter_at(2 * angle) @ made)
    return _m.unitary(retarder(angle, pi)) and agrees(share, 1)


@theorem
def a_photon_has_one_unit_of_spin_along_its_path():
    """Going round one way carries +1 and the other -1, in units of hbar. Never 0.

    A massive particle of spin 1 has all three. A photon has no mass, and lacks the middle one.
    """
    # A massive particle of spin 1 can have +1, 0, or -1 along any line.
    massive = _momentum.directions(exact(1))
    return (
        _m.is_eigenstate(helicity, circular(1), 1)
        and _m.is_eigenstate(helicity, circular(-1), -1)
        and massive == [1, 0, -1]
    )


@theorem
def straight_light_is_an_even_mixture_of_both_turns():
    """The chance to find either turn is one half, and the average spin is zero."""
    # The chance of each turn is the squared overlap between that turn and
    # horizontal light.
    shares = [(circular(t).dagger @ horizontal).rows[0][0].probability for t in (1, -1)]
    return all(agrees(x, _half) for x in shares) and agrees(_m.average(helicity, horizontal), 0)


@theorem
def pure_light_lies_on_a_sphere():
    """The three Stokes numbers, squared, add up to 1."""
    states = (linear(exact("1/3")), circular(-1), retarder(exact(1), exact(2)) @ horizontal)
    return all(agrees(sum(x**2 for x in stokes(s)), 1) for s in states)


@theorem
def photons_turn_twice_as_fast_as_electrons():
    """Filters at a right angle are opposites for light. For an electron, it takes half a turn."""
    # Spin up measured half a turn away is never up, as horizontal light never
    # passes a filter at a right angle. Halfway, at 2 radians and at 1, the
    # chances agree too.
    electron = _spin.measure(_spin.up, pi)["up"]
    photon = brightness(filter_at(pi / 2) @ horizontal)
    halfway = _spin.measure(_spin.up, exact(2))["up"]
    return (
        agrees(electron, 0)
        and agrees(photon, 0)
        and agrees(halfway, brightness(filter_at(exact(1)) @ horizontal))
    )


@theorem
def at_one_angle_glare_shakes_only_one_way():
    """For glass of index 4/3 the tangent is 4/3, so every number is a fraction.

    This is why sunglasses with a filter cut the glare from water.
    """
    tangent = glare_angle_tangent(exact(1), exact("4/3"))

    # At this angle the cosine and sine are 3/5 and 4/5. Inside, the sine falls
    # to 3/5, so the reflected ray and the one that goes in are at right angles.
    cosine, sine = exact("3/5"), exact("4/5")
    after = _optics.sine_after(exact(1), _calculus.arctangent(tangent), exact("4/3"))

    # The share that shakes within the plane of the rays is exactly zero.
    across, within = reflected(exact(1), exact("4/3"), cosine, sine)
    return (
        brewster_tangent(exact(1), exact("4/3"), tangent)
        and not brewster_tangent.applies(exact(1), 0, tangent)
        and sine / cosine == tangent
        and agrees(after, exact("3/5"))
        and within == 0 < across
    )


@theorem
def straight_on_the_two_shares_are_equal():
    """Then they are the 4% of window glass, as in `optics`."""
    one, glass = exact(1), exact("3/2")

    # Head on, both cosines are 1, and glass of index 3/2 reflects
    # (1/5)^2 = 1/25.
    across, within = reflected(one, glass, one, one)
    return across == within == _optics.reflected_share(one, glass) == exact("1/25")
