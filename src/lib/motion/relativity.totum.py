"""Energy and momentum at any speed, without gravity (Einstein)."""

_c = use("constants").speed_of_light
_mechanics = use("mechanics")
_spacetime = use("spacetime")


def energy(mass_, speed):
    """The total energy of a moving body, including its rest energy."""
    return _spacetime.gamma(speed) * mass_ * _c**2


def momentum(mass_, speed):
    """The momentum of a body at any speed below light's."""
    return _spacetime.gamma(speed) * mass_ * speed


def kinetic_energy(mass_, speed):
    """The energy of motion alone."""
    return (_spacetime.gamma(speed) - 1) * mass_ * _c**2


def momentum_from_kinetic_energy(mass_, kinetic):
    """The momentum of a body that was given this much energy of motion."""
    return sqrt(kinetic**2 + 2 * kinetic * mass_ * _c**2) / _c


@law(
    always=(
        "A free body's energy, momentum, and rest mass obey the exact mass-shell identity in "
        "special relativity."
    )
)
def energy_momentum(total_energy, momentum_, mass_):
    """Energy squared is momentum and mass, each in units of energy, squared and added.

    It also covers light, which has momentum but no mass.
    """
    return agrees(total_energy**2, (momentum_ * _c) ** 2 + (mass_ * _c**2) ** 2)


def doppler(frequency, receding_speed):
    """The frequency seen from a source moving straight away. Use a negative speed if nearing."""
    ratio = receding_speed / _c
    return frequency * sqrt((1 - ratio) / (1 + ratio))


_beta, _gamma = unknown("beta"), unknown("gamma")
_observed, _emitted = unknown("observed", "Hz"), unknown("emitted", "Hz")
_observed_direction, _emitted_direction = unknown("cos_observed"), unknown("cos_emitted")
_wave = (_beta, _gamma, _observed, _emitted, _observed_direction, _emitted_direction)
_wave_case = [
    _beta == 3 / 5,
    _gamma == 5 / 4,
    _observed == quantity("4 Hz"),
    _emitted == quantity("5 Hz"),
    _observed_direction == 0,
    _emitted_direction == -3 / 5,
]
_BOOST_SOURCE = "Oxford special relativity, MT 2020 set 2, Doppler effect and aberration"
# https://www-thphys.physics.ox.ac.uk/people/AndreiStarinets/TUTORIALS/SR-MT-2020/sr_set_2_twin_paradox.pdf


def _boost_range(beta, gamma, observed, emitted, cos_observed, cos_emitted):
    """The boost is subluminal with its positive Lorentz factor, positive frequencies,
    and cosines in [-1, 1].
    """
    return (
        beta > -1,
        beta < 1,
        gamma > 0,
        gamma**2 * (1 - beta**2) == 1,
        observed > 0,
        emitted > 0,
        cos_observed >= -1,
        cos_observed <= 1,
        cos_emitted >= -1,
        cos_emitted <= 1,
    )


@law(when=_boost_range, over=_wave, source=_BOOST_SOURCE, example=_wave_case)
def boosted_light_frequency(beta, gamma, observed, emitted, cos_observed, cos_emitted):
    """The time component of the wavevector transforms from observer to source frame."""
    return emitted == gamma * observed * (1 - beta * cos_observed)


@law(when=_boost_range, over=_wave, source=_BOOST_SOURCE, example=_wave_case)
def boosted_light_direction(beta, gamma, observed, emitted, cos_observed, cos_emitted):
    """The wavevector component along the boost gives frequency times the source-frame cosine."""
    return emitted * cos_emitted == gamma * observed * (cos_observed - beta)


@law(
    when=_boost_range,
    over=_wave,
    from_=[boosted_light_frequency, boosted_light_direction],
    example=_wave_case,
)
def light_aberration(beta, gamma, observed, emitted, cos_observed, cos_emitted):
    """The common frequency scale cancels from the ratio of the boosted components."""
    return cos_emitted * (1 - beta * cos_observed) == cos_observed - beta


def _transverse_range(beta, gamma, observed, emitted, cos_observed, cos_emitted):
    """The ray is perpendicular to a subluminal boost in the observer frame."""
    return (
        *_boost_range(beta, gamma, observed, emitted, cos_observed, cos_emitted),
        cos_observed == 0,
    )


@law(
    when=_transverse_range,
    over=_wave,
    from_=[boosted_light_frequency],
    example=_wave_case,
)
def transverse_doppler(beta, gamma, observed, emitted, cos_observed, cos_emitted):
    """For perpendicular observation the source-frame frequency exceeds it by the Lorentz factor."""
    return emitted == gamma * observed


@theorem
def a_perpendicular_observation_exhibits_aberration_and_time_dilation():
    """A boost at three fifths of light speed gives a factor of five quarters."""
    gamma = _spacetime.gamma(_c * 3 / 5)
    case = (3 / 5, gamma, quantity("4 Hz"), quantity("5 Hz"), 0, -3 / 5)
    invalid = (1, *case[1:])
    laws = [boosted_light_frequency, boosted_light_direction, light_aberration, transverse_doppler]
    return all(item(*case) and not item.applies(*invalid) for item in laws)


def _weigh_a_box_of_light(energy_, length, push):
    """Push a box with a pulse of light bouncing in it, and see how hard it resists.

    The box is two mirrors, `length` apart, that speed up together at the rate `push`. It is at
    rest halfway through. The pulse is followed from mirror to mirror and back. Nothing here says
    what light weighs. It only moves at c, carries energy / c of momentum, and changes its energy
    by the Doppler shift when a moving mirror throws it back.
    """
    # The time light takes to cross the box once.
    half = length / _c

    def meet(since, near, far, way):
        """When light that left one mirror at `since` reaches the other."""
        # It must cover c (t - since) = way * (far + push t^2 / 2 - near).
        a, b, c = way * push / 2, -_c, _c * since + way * (far - near)
        return 2 * c / (-b + sqrt(b**2 - 4 * a * c))

    def bounce(carried, speed):
        """The energy of light after a mirror, which recedes from it at this speed, returns it."""
        return doppler(doppler(carried, speed), speed)

    # Up: the pulse leaves the floor one crossing before the box is at rest. The
    # top mirror, then moving with the box at push times the time, throws it
    # back.
    up = meet(-half, push * half**2 / 2, length, 1)
    after_top = bounce(energy_, push * up)

    # Down: the floor, which moves towards the pulse, throws it back up with
    # more energy.
    down = meet(up, length + push * up**2 / 2, 0 * length, -1)
    after_floor = bounce(after_top, -push * down)

    # In all, the mirrors give the light this much momentum, and the push must
    # make it up.
    # Each bounce turns the momentum around, so a mirror takes what came and what left.
    given = (after_top + after_floor) / _c - (energy_ + after_top) / _c

    # Over the time of the round trip that is a force, and a force per push is a
    # mass.
    return given / (down + half) / push


def _gentle_push(energy_, length, push):
    """The box picks up less than a millionth of light speed while light crosses it."""
    return push * length * 1_000_000 < _c**2


@reduction(
    of=_weigh_a_box_of_light,
    when=_gentle_push,
    # A joule in a metre at about Earth's gravity; about a gram's worth of
    # energy in a kilometre; an electronvolt, the energy of one electron through
    # a volt, in a nanometre, pushed hard.
    tried=[
        (quantity("1 J"), quantity("1 m"), quantity("9.8 m s^-2")),
        (quantity("90 TJ"), quantity("1 km"), quantity("1 m s^-2")),
        (quantity("1 eV"), quantity("1 nm"), quantity("1e15 m s^-2")),
    ],
    within=exact("1e-6"),
)
def mass_of_trapped_energy(energy_, length, push):
    """Energy held inside a body resists a push like a mass of energy / c^2: E = m c^2.

    Neither the size of the body nor the strength of the push matters.
    """
    return energy_ / _c**2


# A kilogram, and three fifths of light speed, where gamma is exactly 5/4.
_kilogram = quantity("1 kg")
_fast = _c * exact("3/5")


@theorem
def energy_and_momentum_fit_together():
    """At three fifths of light speed, energy and momentum still fit E^2 = (p
    c)^2 + (m c^2)^2.
    """
    return energy_momentum(energy(_kilogram, _fast), momentum(_kilogram, _fast), _kilogram)


@theorem
def a_kilogram_of_light_is_a_kilogram():
    """The mass that its light gives a box is the mass that `mechanics` gives that energy."""
    held = _mechanics.rest_energy(_kilogram)
    return mass_of_trapped_energy(held, quantity("1 m"), quantity("1 m s^-2")) == _kilogram


@theorem
def a_violent_push_shakes_the_light_too_much():
    """Its energy then changes by so much on each trip that no single energy describes it."""
    case = quantity("1 J"), quantity("1 m"), quantity("1e15 m s^-2")
    return not mass_of_trapped_energy.applies(*case) and (
        mass_of_trapped_energy.gap(*case) > exact("0.001")
    )


@theorem
def light_carries_momentum():
    """A joule of light carries a joule over c of momentum, though it has no
    mass.
    """
    return energy_momentum(quantity("1 J"), quantity("1 J") / _c, quantity("0 kg"))


@theorem
def at_low_speed_this_agrees_with_newton():
    """The limit in which the `mechanics` program holds: here, one kilometre per second."""
    speed = quantity("1 km/s")
    newton, einstein = _mechanics.kinetic_energy(_kilogram, speed), kinetic_energy(_kilogram, speed)
    return abs(einstein - newton) < newton * exact("1e-10")


@theorem
def at_high_speed_newton_falls_short():
    """At three fifths of light speed, the true energy of motion is over 1.38
    times Newton's.
    """
    newton = _kilogram * _fast**2 / 2
    return kinetic_energy(_kilogram, _fast) > newton * exact("1.38")


@theorem
def a_source_moving_away_looks_redder():
    """Light from a source receding at three fifths of light speed arrives at
    half its frequency.

    Redder light has a lower frequency.
    """
    return doppler(quantity("100 Hz"), _fast) == quantity("50 Hz")


@theorem
def momentum_follows_from_kinetic_energy():
    """Momentum worked out from the energy of motion is the momentum worked out
    from the speed.
    """
    return agrees(
        momentum_from_kinetic_energy(_kilogram, kinetic_energy(_kilogram, _fast)),
        momentum(_kilogram, _fast),
    )
