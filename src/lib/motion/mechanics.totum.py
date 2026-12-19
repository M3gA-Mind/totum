"""Motion, force, and gravity, for things much slower than light."""

_constants = use("constants")


def _slow(speed):
    """Whether a speed is below a tenth of light's, where Newton's laws are
    close enough.
    """
    return abs(speed) * 10 < _constants.speed_of_light


@law(
    source="Newton, Principia (1687), Axioms or Laws of Motion, Law II",
    always="In Newtonian mechanics, net force is defined as mass times acceleration.",
)
def newton_second(force, mass_, acceleration):
    """Force equals mass times acceleration."""
    return agrees(force, mass_ * acceleration)


@law(
    source="Newton, Principia (1687), Axioms or Laws of Motion, Law III",
    always="For a pairwise Newtonian interaction, the two forces are equal and opposite.",
)
def newton_third(force_on_a, force_on_b):
    """When two things push on each other, the forces are equal and opposite."""
    return agrees(force_on_a, -force_on_b)


def momentum(mass_, speed):
    """The momentum of a slow body."""
    return mass_ * speed


def _all_slow(before, after):
    """Every speed is below a tenth of the speed of light."""
    return all(_slow(speed) for _, speed in (*before, *after))


@law(when=_all_slow)
def momentum_is_conserved(before, after):
    """Bodies that only push on each other keep their total momentum.

    Each side is a list of pairs: the mass and the speed of one body along a line.
    """
    return agrees(sum(momentum(*body) for body in before), sum(momentum(*body) for body in after))


def _slow_body(energy, mass_, speed):
    """The speed is below a tenth of the speed of light."""
    return _slow(speed)


@law(when=_slow_body)
def energy_of_motion(energy, mass_, speed):
    """The energy of motion is half the mass times the speed squared.

    Approximate: at a tenth of the speed of light it is already 0.8% too low.
    """
    return agrees(energy, kinetic_energy(mass_, speed))


def kinetic_energy(mass_, speed):
    """The energy of motion of a slow body. For fast ones, see the `relativity` program."""
    if not _slow(speed):
        raise ChemError(f"{speed} is too fast for Newton; use relativity.kinetic_energy")
    return mass_ * speed**2 / 2


def gravity(mass_a, mass_b, distance):
    """The attraction between two masses (Newton). `distance` is between their centres."""
    return _constants.gravitational * mass_a * mass_b / distance**2


def work(force, distance):
    """The energy a force gives to what it moves by this distance along itself."""
    return force * distance


def fall_time(height, acceleration):
    """How long something dropped from rest takes to fall, without air."""
    return sqrt(2 * height / acceleration)


def rest_energy(mass_):
    """The energy equivalent of a mass at rest (Einstein)."""
    return mass_ * _constants.speed_of_light**2


@theorem
def a_newton_moves_a_kilogram():
    """One newton is the force that speeds up one kilogram by one metre per
    second, each second.

    It is how the newton is defined, so Newton's second law must hold for it.
    """
    return newton_second(quantity("1 N"), quantity("1 kg"), quantity("1 m s^-2"))


@theorem
def pushes_come_in_pairs():
    """A push of 3 newtons one way comes with a push of 3 newtons
    the other way.
    """
    return newton_third(quantity("3 N"), quantity("-3 N"))


@theorem
def equal_balls_swap_speeds_when_they_bounce():
    """When a moving ball hits an equal one at rest head on, the first stops and
    the second moves.

    Momentum, mass times speed, is the same before and after.
    """
    ball, fast, still = quantity("1 kg"), quantity("2 m/s"), quantity("0 m/s")
    return momentum_is_conserved([(ball, fast), (ball, still)], [(ball, still), (ball, fast)])


@theorem
def one_fast_body_is_enough_to_need_relativity():
    """Momentum conservation, as written here, refuses a body at a tenth of
    light speed or more.
    """
    # 3e7 m/s is just over a tenth of light speed, 2.998e8 m/s.
    ball, fast, still = quantity("1 kg"), quantity("3e7 m/s"), quantity("0 m/s")
    return not momentum_is_conserved.applies([(ball, fast), (ball, still)], [(ball, still)])


@theorem
def earth_pulls_with_about_9_8_newtons_per_kilogram():
    """Newton's gravity, with Earth's mass and radius, gives the pull we feel on
    a kilogram.
    """
    # Earth's mass, and its mean radius: a kilogram on the ground is that far
    # from the centre.
    pull = gravity(quantity("5.972e24 kg"), quantity("1 kg"), _constants.earth_mean_radius)
    return abs(pull - quantity("9.82 N")) < quantity("0.01 N")


@theorem
def falling_turns_work_into_motion():
    """A falling body gains as much energy of motion as gravity does
    work on it.
    """
    mass_, height, g = quantity("2 kg"), quantity("5 m"), _constants.standard_gravity

    # Without air, the speed at the ground is g times the time of the fall.
    speed = g * fall_time(height, g)
    return energy_of_motion(work(mass_ * g, height), mass_, speed)


@theorem
def kinetic_energy_is_an_energy():
    """Two kilograms at three metres per second carry nine joules: half of 2
    times 3 squared.
    """
    return kinetic_energy(quantity("2 kg"), quantity("3 m/s")) == quantity("9 J")


@theorem
def newton_does_not_cover_fast_bodies():
    """At a third of light speed, the energy of motion is out of
    Newton's range.
    """
    return not energy_of_motion.applies(quantity("1 J"), quantity("1 kg"), quantity("1e8 m/s"))


@theorem
def a_gram_holds_about_90_terajoules():
    """A gram of anything at rest holds about 90 terajoules: its mass times c
    squared.
    """
    return abs(rest_energy(quantity("1 g")) - quantity("89876 GJ")) < quantity("1 GJ")
