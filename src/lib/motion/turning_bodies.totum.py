"""Bodies that turn: torque, spin, and the odd forces seen from a turning frame.

A turning body resists a change of spin by its moment of inertia, which adds up the mass of its
parts weighted by the square of their distance from the axis. Here that sum is held against the
formulas for a rod, a disc, and a sphere. The same few ideas give a ball rolling down a slope, the
slow precession of a fast top, the centrifugal and Coriolis forces, and the turn of a Foucault
pendulum. The Earth supplies the measurements: its flattening, and the precession of its axis.
"""

use("sources")

# Other programs of the library that this one builds on: the constants of
# nature, Newton's laws of motion, and the pulls of the Sun and the planets.
_constants = use("constants")
_mechanics = use("mechanics")
_orbits = use("orbits")

# Where the numbers of the Earth and the Moon come from, and standard gravity at
# the Earth's surface, 9.80665 m/s^2.
_G = _constants.standard_gravity


def _above_zero(name, value):
    """Refuse a number that is not above zero, and say which one it was."""
    if not value > 0 * value:
        raise ChemError(f"the {name} must be above zero: it is {value}")


# ---- Adding up many small masses -----------------------------------------------------------


def _rod_sum(cells, axis):
    """The mean of x^2 for a rod of length 1, cut into `cells` equal pieces, about a parallel axis.

    `axis` is the distance of the axis from the middle, in rod lengths. Each piece counts at its
    centre. Whole numbers only, so the answer is exact.
    """
    # Piece i sits (2i + 1 - cells + 2 cells axis) / (2 cells) from the axis.
    # Doubling keeps it a whole number, so the square of each, added up, is
    # exact.
    top = sum((2 * i + 1 - cells + 2 * cells * axis) ** 2 for i in range(cells))
    return exact(top) / (4 * cells**3)


def _disc_sum(cells):
    """The mean of r^2 over the square pieces of a disc of radius 1 whose centres lie inside it."""
    # One quarter of the disc is enough: by symmetry the other three give the
    # same mean. r2 is the square of a centre's distance from the middle, times
    # 4 cells^2 so that it stays whole.
    count = total = 0
    for i in range(cells):
        for j in range(cells):
            r2 = (2 * i + 1) ** 2 + (2 * j + 1) ** 2
            if r2 <= 4 * cells**2:
                count, total = count + 1, total + r2
    return exact(total) / (4 * cells**2 * count)


def _ball_sum(cells):
    """The mean of x^2 + y^2 over the cubes of a ball of radius 1 whose centres lie inside it."""
    # One eighth of the ball is enough, by symmetry. `flat` is the square of a
    # centre's distance from the axis, times 4 cells^2 so that it stays whole.
    count = total = 0
    for i in range(cells):
        for j in range(cells):
            for k in range(cells):
                flat = (2 * i + 1) ** 2 + (2 * j + 1) ** 2
                if flat + (2 * k + 1) ** 2 <= 4 * cells**2:
                    count, total = count + 1, total + flat
    return exact(total) / (4 * cells**2 * count)


def _add_up_the_pieces(shape, mass_, size):
    """Cut the body into many equal pieces and add mass times distance squared for each.

    A rod (length `size`) is cut into 200 pieces, turning about its middle across its length. A
    disc and a ball (radius `size`) are cut into cubes of a 120th and a 50th of the radius, and
    turn about an axis through the middle. A piece counts if its centre is inside.
    """
    # The rod and the disc have their own sums; any other shape here is the
    # ball.
    share = {"rod": lambda: _rod_sum(200, 0), "disc": lambda: _disc_sum(120)}.get(shape)
    return mass_ * size**2 * (share() if share else _ball_sum(50))


# The formulas stand in for adding up the pieces, and must match them to 0.1% on
# three bodies. The last is about the mass and the size of the Earth.
@reduction(
    of=_add_up_the_pieces,
    tried=[
        ("rod", quantity("2 kg"), quantity("1.5 m")),
        ("disc", quantity("0.5 kg"), quantity("20 cm")),
        ("ball", quantity("6e24 kg"), quantity("6.4e6 m")),
    ],
    within=exact("1e-3"),
)
def moment_of_inertia(shape, mass_, size):
    """The moment of inertia of a uniform body about its middle: a rod, disc, or ball.

    A rod of length `size` is a twelfth of mass times length squared, a disc of radius `size` is
    half of mass times radius squared, and a ball is two fifths. It turns about an axis through
    its middle, across a rod and along the axis of a disc.
    """
    if shape not in ("rod", "disc", "ball"):
        raise ChemError(f"{shape!r} is not a shape here; use 'rod', 'disc', or 'ball'")
    _above_zero("mass", mass_)
    _above_zero("size", size)

    # The share of mass times size squared for each shape, as calculus gives it.
    return (
        mass_ * size**2 * {"rod": exact(1) / 12, "disc": exact(1) / 2, "ball": exact(2) / 5}[shape]
    )


# ---- Laws of turning -----------------------------------------------------------------------


@law(
    always=(
        "For rotation about a fixed axis with constant moment of inertia, torque is inertia "
        "times angular acceleration."
    ),
    source="OpenStax University Physics Volume 1, §10.7, Newton's Second Law for Rotation",
)
def torque_spins_up(torque, inertia, spin_up):
    """A torque is the moment of inertia times the rate at which the spin grows."""
    return agrees(torque, inertia * spin_up)


@law(
    always=(
        "With zero external torque, angular momentum conservation keeps the sum of inertia "
        "times spin unchanged."
    ),
    source="OpenStax University Physics Volume 1, §11.3, Conservation of Angular Momentum",
)
def angular_momentum_kept(before, after):
    """With no torque, the moment of inertia times the spin stays the same.

    Each side is a list of pairs: a moment of inertia and a spin, one pair for each part.
    """
    return agrees(sum(i * w for i, w in before), sum(i * w for i, w in after))


@law(
    always=(
        "For parallel axes, the moment of inertia differs by the body's mass times the square "
        "of the distance between them."
    ),
    source=(
        "OpenStax University Physics Volume 1, §10.5, Calculating Moments of Inertia, the"
        " parallel-axis theorem"
    ),
)
def parallel_axes(about_the_axis, about_the_middle, mass_, apart):
    """The moment of inertia about an axis `apart` from the middle exceeds the middle's by m d^2."""
    return agrees(about_the_axis, about_the_middle + mass_ * apart**2)


def _holds_without_slipping(acceleration, gravity, sine, cosine, shape_factor, friction):
    """The friction needed to keep the body from slipping is no more than the ground can give.

    The slope is one that a body can roll down (the sine and the cosine are both from 0 to 1),
    gravity is above zero, and the shape factor and the friction are not negative.
    """
    # Rolling needs a friction force of k / (1 + k) times m g sin(slope), with k
    # the shape factor. The ground can give at most the coefficient times m g
    # cos(slope).
    return (
        gravity > 0 * gravity
        and 0 <= sine <= 1
        and 0 <= cosine <= 1
        and shape_factor >= 0
        and friction >= 0
        and friction * cosine * (1 + shape_factor) >= shape_factor * sine
    )


@law(
    when=_holds_without_slipping,
    source=("OpenStax University Physics Volume 1, §11.1, Rolling Motion"),
)
def rolling_acceleration(acceleration, gravity, sine, cosine, shape_factor, friction):
    """A body rolling down a slope speeds up by g sin(slope) over one plus its shape factor.

    The shape factor is the moment of inertia over mass times radius squared: 1/2 for a disc,
    2/5 for a ball. The slope is given by its sine and cosine, and `friction` is the coefficient.
    """
    return agrees(acceleration, gravity * sine / (1 + shape_factor))


def _fast(rate, mass_, gravity, arm, inertia, spin, transverse):
    """The top spins over 100 times faster than it precesses, and its sideways inertia is small.

    That is I w^2 > 100 m g r, and I' m g r < (I w)^2 / 100, where I' is the moment of inertia
    about a line through the tip across the axis. The mass, gravity, arm, and both moments of
    inertia are above zero. The spin can have either sign: a top that spins the other way turns
    the other way.
    """
    # The torque of gravity on the top about its tip, m g r.
    pull = mass_ * gravity * arm
    return (
        mass_ > 0 * mass_
        and gravity > 0 * gravity
        and arm > 0 * arm
        and inertia > 0 * inertia
        and transverse > 0 * transverse
        and inertia * spin**2 > 100 * pull
        and 100 * transverse * pull < (inertia * spin) ** 2
    )


@law(when=_fast, source="OpenStax University Physics Volume 1, §11.4, Precession of a Gyroscope")
def top_precession(rate, mass_, gravity, arm, inertia, spin, transverse):
    """A fast top leans over and turns slowly round the vertical at m g r over I times its spin.

    `arm` is the distance from the tip to the centre of mass, `inertia` is the moment of inertia
    about the axis, and `transverse` is that about a line through the tip across the axis.
    Approximate: to 2% in this range. The rule leaves out the turn's own sideways swing, which
    changes the rate by the factor 1 + I' m g r cos(lean) / (I w)^2, under 1% here.
    """
    # The slow rate: the torque of gravity over the angular momentum of the
    # spin, I w.
    slow = mass_ * gravity * arm / (inertia * spin)
    return abs(rate - slow) < slow * exact("0.02")


def centrifugal(place, spin):
    """The acceleration, seen from a frame turning at `spin`, that flings a body outwards."""
    return tuple(spin**2 * x for x in place)


def coriolis(velocity, spin):
    """The sideways acceleration, seen from a frame turning at `spin`, of a body moving in it.

    The frame turns in a plane, and so the velocity has two parts, along x and along y.
    """
    if len(velocity) != 2:
        raise ChemError(
            f"the velocity needs two parts, along x and along y, as the frame turns in a plane: "
            f"it has {len(velocity)}"
        )
    x, y = velocity

    # The Coriolis acceleration, -2 w cross v: in the plane, v turned a quarter
    # turn clockwise (for a frame that turns anticlockwise) and made 2 w times
    # as large.
    return (2 * spin * y, -2 * spin * x)


# A factor of one, give or take 1%: the error of the Foucault rule in its range.
_ONE_PERCENT = Quantity.bounded(exact(1), pi.dimension, exact("0.01"))


def _a_nearly_straight_small_swing(rate, spin, latitude, swing, width, frequency):
    """The pendulum swings less than 0.1 radians, and its own turn is under 1% of the Earth's.

    The spin of the Earth and the pendulum's frequency are above zero, the swing is above zero,
    and the width is not negative.

    Its own turn, Airy's, is 3/8 times its frequency times the swing and the width of its path
    (both in radians), and it must be under a hundredth of the spin times the sine of the latitude.
    """
    if not (spin > 0 * spin and frequency > 0 * frequency and swing > 0 and width >= 0):
        return False

    # Airy's turn of a path that is an ellipse, which adds to the Earth's.
    own = exact(3) / 8 * frequency * swing * width
    return swing * 10 < 1 and 100 * own < spin * abs(sin(latitude))


@law(
    when=_a_nearly_straight_small_swing,
    source=(
        "Cline, Variational Principles in Classical Mechanics (open textbook, University of "
        "Rochester), section 12.13, Foucault pendulum: the plane turns at Omega sin(latitude)"
    ),
)
def foucault_turn(rate, spin, latitude, swing, width, frequency):
    """The plane of a pendulum turns against the Earth at its spin times the sine of the latitude.

    `swing` and `width` are the long and short reach of the path in radians, and `frequency` is the
    pendulum's own. Approximate: to 1% in this range. A path that is an ellipse and not a line
    turns by itself (Airy, 3/8 times frequency times swing times width), in the way that the
    bob goes round, and that can be larger than the Earth's turn, so it is kept under 1% here.
    """
    return agrees(rate, spin * sin(latitude) * _ONE_PERCENT)


# A factor of one, give or take 0.5%: the second-order terms that Clairaut's
# rule leaves out.
_SECOND_ORDER = Quantity.bounded(exact(1), pi.dimension, exact("0.005"))


def _slow_to_turn(flattening, pull, ratio):
    """The outward acceleration at the equator is above zero, under a two-hundredth of gravity."""
    return ratio > 0 and ratio * 200 < 1


@law(when=_slow_to_turn)
def clairaut(flattening, pull, ratio):
    """The flattening of a turning planet plus its gravity's flattening is 5/2 of `ratio`.

    The ratio is the outward acceleration at the equator over gravity there. Flattening is the
    gap of the radii over the equatorial one, and the gravity's is the gap of gravity at pole and
    equator over gravity at the equator. Approximate: to 0.5% in this range. Terms of second order
    are left out; they grow with the ratio, and for the Earth (ratio 0.0035) they are 0.16% of the
    sum, from the exact ellipsoid of WGS84.
    """
    return agrees(flattening + pull, exact(5) / 2 * ratio * _SECOND_ORDER)


# ---- Theorems ------------------------------------------------------------------------------

# One kilogram and one metre, to give the formulas their units.
_kg, _m = quantity("1 kg"), quantity("1 m")


@theorem
def pieces_add_up_to_a_twelfth_of_mass_times_length_squared():
    """A rod cut into 200 pieces, about its middle, adds up to a twelfth of its
    mass times its length squared, to 1e-5.

    The pieces need no calculus, so they check the formula of
    `moment_of_inertia` from outside it.
    """
    return abs(_rod_sum(200, 0) - exact(1) / 12) < exact("1e-5")


@theorem
def the_pieces_of_a_ball_and_a_disc_add_to_two_fifths_and_a_half():
    """The cut into pieces is off by 0.006% for the disc and 0.02% for the ball."""
    return (
        abs(_disc_sum(120) - exact("0.5")) < exact("2e-4")
        and abs(_ball_sum(50) - exact("0.4")) < exact("1e-3")
        # And not a half: the sum tells the ball from the disc.
        and not abs(_ball_sum(50) - exact("0.5")) < exact("0.05")
    )


@theorem
def a_shape_that_is_not_known_is_refused():
    """A cube is not one of the three shapes: asking for it raises an error, not
    a wrong number.
    """
    try:
        moment_of_inertia("cube", _kg, _m)
    except ChemError:
        return True
    return False


@theorem
def pieces_of_a_rod_obey_the_parallel_axes():
    """Turning the rod about its end, the sum of the pieces is the middle's plus m d^2. Exactly."""
    mass_, length = quantity("3 kg"), quantity("2 m")

    # The same pieces, summed about the middle and about one end, half a length
    # away.
    middle = mass_ * length**2 * _rod_sum(200, 0)
    end = mass_ * length**2 * _rod_sum(200, exact(1) / 2)
    return parallel_axes(end, middle, mass_, length / 2) and not parallel_axes(
        end, middle, mass_, length
    )


@theorem
def a_rod_end_is_a_third_of_mass_times_length_squared():
    """A rod of 200 pieces turning about its end adds up to a third of mass
    times length squared.

    That is the twelfth about its middle plus a quarter, as the parallel axes
    say.
    """
    return abs(_rod_sum(200, exact(1) / 2) - exact(1) / 3) < exact("1e-4")


@theorem
def pushing_each_piece_of_a_rod_makes_the_torque_of_the_formula():
    """Each piece obeys Newton's second law, and the torques add to I times the spin-up."""
    cells, mass_, length, spin_up = 10, quantity("2 kg"), quantity("1 m"), quantity("3 s^-2")
    piece, torque = mass_ / cells, quantity("0 N m")

    # Piece i is x from the middle. To spin up with the rod it must speed up at
    # the spin-up times x, and Newton's second law gives the force for that. Its
    # torque is x times the force.
    for i in range(cells):
        x = length * (2 * i + 1 - cells) / (2 * cells)
        force = piece * (spin_up * x)
        assert _mechanics.newton_second(force, piece, spin_up * x)
        torque += x * force
    inertia = mass_ * length**2 * _rod_sum(cells, 0)
    return torque_spins_up(torque, inertia, spin_up) and not torque_spins_up(
        torque, 2 * inertia, spin_up
    )


@theorem
def a_skater_who_pulls_in_her_arms_spins_faster():
    """A skater who pulls her moment of inertia down to a third spins three
    times as fast.

    No torque acts on her, so her angular momentum stays the same. Spinning at
    the old rate would break that.
    """
    wide, tight = quantity("3 kg m^2"), quantity("1 kg m^2")
    start, end = quantity("2 s^-1"), quantity("6 s^-1")
    return angular_momentum_kept([(wide, start)], [(tight, end)]) and not angular_momentum_kept(
        [(wide, start)], [(tight, start)]
    )


@theorem
def a_ball_beats_a_disc_down_a_slope():
    """On one slope, g sin over 1.4 is more than g sin over 1.5."""
    # A slope with a sine of 0.6 (about 37 degrees), and a coefficient of
    # friction of 0.5.
    sine, cosine, grip = exact("0.6"), exact("0.8"), exact("0.5")
    ball = _G * sine / (1 + exact(2) / 5)
    disc = _G * sine / (1 + exact(1) / 2)
    ok = rolling_acceleration(ball, _G, sine, cosine, exact(2) / 5, grip)
    return (
        ok and ball > disc and not rolling_acceleration(disc, _G, sine, cosine, exact(2) / 5, grip)
    )


@theorem
def a_steep_slope_with_no_grip_is_beyond_rolling():
    """On a slope with a sine of 0.8 and a coefficient of friction of only 0.1,
    a ball slips.

    The ground cannot give the friction that rolling needs, so the rolling law
    does not answer.
    """
    return not rolling_acceleration.applies(
        quantity("3 m s^-2"), _G, exact("0.8"), exact("0.6"), exact(2) / 5, exact("0.1")
    )


@theorem
def a_fast_top_precesses_at_its_slow_rate():
    """A 1 kg top with I = 4e-4 kg m^2, tip to centre 0.05 m, spinning at 500 rad/s."""
    args = (
        quantity("1 kg"),
        _G,
        quantity("0.05 m"),
        quantity("4e-4 kg m^2"),
        quantity("500 s^-1"),
        quantity("5e-4 kg m^2"),
    )

    # The rate of the rule, m g r over I w. Twice that is refused.
    rate = args[0] * _G * args[2] / (args[3] * args[4])
    return top_precession(rate, *args) and not top_precession(2 * rate, *args)


@theorem
def a_fast_top_holds_the_rule_against_the_exact_slow_turn():
    """With the axis vertical, I' P^2 - I w P + m g r = 0 gives the turn P, in the limit of a small
    lean (the cosine in the rule's docstring is 1, its largest). The slow root differs from the
    rule by the factor there, 0.6% here. A level axis would have no such factor: the rule is then
    exact."""
    mass_, arm, inertia = quantity("1 kg"), quantity("0.05 m"), quantity("4e-4 kg m^2")
    spin, transverse = quantity("500 s^-1"), quantity("5e-4 kg m^2")

    # x is I' m g r over (I w)^2, small for a fast top. The slow root of the
    # quadratic is the turn.
    x = transverse * mass_ * _G * arm / (inertia * spin) ** 2
    exact_rate = inertia * spin / (2 * transverse) * (1 - sqrt(1 - 4 * x))
    args = (mass_, _G, arm, inertia, spin, transverse)
    return top_precession(exact_rate, *args) and not top_precession(
        exact_rate * exact("1.05"), *args
    )


@theorem
def a_slow_top_is_beyond_the_precession_rule():
    """The same top, spun at 10 rad/s and not 500, is too slow for the
    precession rule.

    Its I w^2 is then under 100 m g r, so the rule does not answer.
    """
    slow_spin = quantity("10 s^-1")
    return not top_precession.applies(
        quantity("1 s^-1"),
        quantity("1 kg"),
        _G,
        quantity("0.05 m"),
        quantity("4e-4 kg m^2"),
        slow_spin,
        quantity("5e-4 kg m^2"),
    )


@theorem
def a_top_that_is_fat_across_is_beyond_the_precession_rule():
    """Fast, but its sideways inertia is 40 times the axis one, so the turn's own swing matters."""
    return not top_precession.applies(
        quantity("2.45 s^-1"),
        quantity("1 kg"),
        _G,
        quantity("0.05 m"),
        quantity("4e-4 kg m^2"),
        quantity("500 s^-1"),
        quantity("16e-3 kg m^2"),
    )


@theorem
def a_body_at_rest_in_space_circles_in_a_turning_frame():
    """Seen from a frame turning at w, a stone that hangs still in space goes round, clockwise.

    The two fictitious forces must add to the pull towards the axis that makes the circle: w^2 r.
    """
    spin, radius = quantity("2 s^-1"), quantity("1.5 m")

    # The stone sits at (r, 0). The frame turns at w, so it sees the stone move
    # at w r, clockwise.
    place, velocity = (radius, 0 * radius), (0 * radius * spin, -spin * radius)
    flung, sideways = centrifugal(place, spin), coriolis(velocity, spin)

    # Added up, the two fictitious accelerations must point to the axis, with
    # size w^2 r.
    toward_axis = tuple(f + s for f, s in zip(flung, sideways, strict=True))
    return abs(toward_axis[0] + spin**2 * radius) < quantity("1e-12 m s^-2") and (
        abs(toward_axis[1]) < quantity("1e-12 m s^-2")
    )


@theorem
def the_fictitious_forces_match_the_turned_path_of_a_straight_one():
    """Follow a stone that moves straight in space, as a turning frame sees it, and take its
    acceleration from three close times. It is the Coriolis plus the centrifugal, to 1e-5.
    """
    # A frame that turns at one radian per unit of time, and a step of a
    # thousandth of that unit. The stone moves along x at a speed of 0.7,
    # starting from 0.4.
    spin, h = exact(1), exact("1e-3")
    speed, start = exact("0.7"), exact("0.4")

    def seen(t):
        """Where the turning frame sees the stone at time t: its place, turned
        back by w t.
        """
        x, y = start + speed * t, exact(0) * t
        return (x * cos(spin * t) + y * sin(spin * t), y * cos(spin * t) - x * sin(spin * t))

    t = exact("0.5")
    before, now, after = seen(t - h), seen(t), seen(t + h)

    # From three close times: the second difference gives the acceleration, the
    # central one the velocity.
    accel = [(b - 2 * n + a) / h**2 for b, n, a in zip(before, now, after, strict=True)]
    velocity = [(a - b) / (2 * h) for b, a in zip(before, after, strict=True)]
    predicted = [
        f + s for f, s in zip(centrifugal(now, spin), coriolis(velocity, spin), strict=True)
    ]
    return all(abs(a - p) < exact("1e-4") for a, p in zip(accel, predicted, strict=True))


# The Earth's sidereal day, the time it takes to turn once against the stars,
# and its flattening: how much shorter its polar radius is than its equatorial
# one, as a share of it.
_day = measured("23.9345(1) h", "nasa-earth-fact-sheet")
_flattening = measured(
    "0.003353(1)",
    "world-geodetic-system-1984",
)

# The Earth's spin in radians per second, and the latitude of Paris, 48 deg 52
# min north, in radians.
_spin = 2 * pi / _day
_paris = (48 + exact(52) / 60) * pi / 180


@theorem
def a_pendulum_at_the_south_pole_turns_in_about_a_day():
    """Researchers at the South Pole station confirmed about 24 hours (Wikipedia, Foucault pendulum,
    https://en.wikipedia.org/wiki/Foucault_pendulum). The Earth's sidereal day is 23.9345 h."""
    # At the pole the sine of the latitude is one, and the path is a straight
    # line.
    pole, line = pi / 2, exact(0)
    period = 2 * pi / (_spin * sin(pole))
    return foucault_turn(
        _spin * sin(pole), _spin, pole, exact("0.01"), line, quantity("0.4 s^-1")
    ) and abs(period - quantity("24 h")) < quantity("1 h")


@theorem
def foucaults_pendulum_in_paris_turned_once_in_about_31_point_8_hours():
    """In the Panthéon, at 48 deg 52 min north, the plane turned 11.3 degrees an hour, once in
    about 31.8 h (Wikipedia, Foucault pendulum; the figures are worked out there, and are not a
    measurement of ours). Missing the sine would give a full day."""
    swing, rate = exact("0.03"), _spin * sin(_paris)
    narrow, wide = exact("1e-4"), exact("0.03")  # sideways reach of the path
    own = sqrt(_G / quantity("67 m"))  # the pendulum of 67 m

    # How long one full turn takes, and how many degrees the plane turns in an
    # hour.
    period = 2 * pi / rate
    degrees = rate * quantity("1 h") * 180 / pi
    return (
        foucault_turn(rate, _spin, _paris, swing, narrow, own)
        and abs(period - quantity("31.8 h")) < quantity("0.1 h")
        and abs(degrees - exact("11.3")) < exact("0.1")
        # With the cosine in place of the sine it fails; a swing too wide or a
        # path too round is out of range.
        and not foucault_turn(_spin * cos(_paris), _spin, _paris, swing, narrow, own)
        and not foucault_turn.applies(rate, _spin, _paris, exact("0.5"), narrow, own)
        and not foucault_turn.applies(rate, _spin, _paris, swing, wide, own)
    )


@theorem
def the_earth_is_flatter_where_it_turns_as_clairaut_said():
    """NASA's radii give the flattening, and its gravity at pole and equator the gravity's. The
    outward pull at the equator is w^2 a over gravity. Gravity there was itself worked out from an
    exact ellipsoid, so this checks the first-order rule against a better theory, not against a
    separate measurement of the shape. The flattening that it is compared with, 0.003353, is that
    of WGS 84, which was fitted to the same kind of survey data as NASA's radii, so the two are
    not independent: the check is of the arithmetic of the radii, and not of the Earth."""
    # The Earth's equatorial and polar radii, and its gravity at the equator and
    # at the pole.
    a, c = _constants.earth_equatorial_radius, _constants.earth_polar_radius
    g_equator, g_pole = (
        measured("9.780(1) m s^-2", "nasa-earth-fact-sheet"),
        measured("9.832(1) m s^-2", "nasa-earth-fact-sheet"),
    )

    # The three ratios of Clairaut's rule: the shape, the outward pull, and the
    # gravity.
    flattening = (a - c) / a
    ratio = _spin**2 * a / g_equator
    pull = (g_pole - g_equator) / g_equator
    return (
        clairaut(flattening, pull, ratio)
        and not clairaut(flattening, pull, ratio * exact("0.8"))
        and not clairaut.applies(flattening, pull, exact("0.3"))
        and not clairaut.applies(flattening, pull, exact("0.02"))
        and agrees(flattening, _flattening)
    )


@theorem
def the_first_order_rule_is_a_sixth_of_a_percent_off_for_the_exact_ellipsoid():
    """WGS 84 (Wikipedia, World Geodetic System and Gravity of Earth) is a defined ellipsoid with
    gravity worked out from it, not a measurement. Its numbers give the rule's own error, with no
    measurement error to hide it: 0.16% for a ratio of 0.0035."""
    # WGS 84's equatorial radius, the Earth's spin, its flattening, and its
    # gravity at the equator and the pole.
    a, w = _constants.earth_wgs84_equatorial_radius, _constants.earth_wgs84_angular_velocity
    flattening = _constants.earth_wgs84_flattening
    g_equator, g_pole = quantity("9.7803253359 m s^-2"), quantity("9.8321849378 m s^-2")
    ratio, pull = w**2 * a / g_equator, (g_pole - g_equator) / g_equator
    return (
        clairaut(flattening, pull, ratio)
        and not clairaut(flattening, pull, ratio * exact("1.01"))
        and not clairaut(flattening, pull, ratio * exact("0.99"))
    )


def equator_precession(pull, distance, eccentricity, tilt, ellipticity, obliquity, spin):
    """How fast one body's pull on a spinning planet's equatorial bulge turns its axis.

    Per second, round the pole of the orbit (Newton): 3/2 times pull over distance cubed, over
    (1 - e^2)^(3/2), times the dynamical ellipticity (C - A) / C, times cos(obliquity), over
    the spin.
    `tilt` is the sine of the angle between the body's orbit and the ecliptic, squared, which
    reduces the pull by 1 - 3/2 of it. It uses the body's orbit averaged over a year.
    """
    _above_zero("pull", pull)
    _above_zero("distance", distance)
    _above_zero("spin", spin)
    if not 0 <= eccentricity < 1:
        raise ChemError(
            f"the eccentricity must be from 0 up to but not including 1: it is {eccentricity}"
        )
    if not 0 <= tilt <= 1:
        raise ChemError(f"the squared sine of the tilt must be from 0 to 1: it is {tilt}")

    # The body's pull, averaged over its orbit and reduced by the tilt of that
    # orbit.
    orbit = pull * (1 - exact(3) / 2 * tilt) / (distance**3 * sqrt((1 - eccentricity**2) ** 3))
    return exact(3) / 2 * orbit * ellipticity * cos(obliquity) / spin


@theorem
def the_sun_and_moon_turn_the_earths_axis_once_in_25800_years():
    """Williams' fit adds to 15.94887 + 34.45770 = 50.40657 arcseconds a year (via Wikipedia,
    Axial precession, https://en.wikipedia.org/wiki/Axial_precession). Here the moment of inertia
    of the Earth, 0.3308 of M a^2 (NASA), was itself found from this precession, so the two
    are not independent: what it tests is the 3/2, the cube, and the sizes of the Sun and Moon.
    The sum comes to 50.39 arcseconds a year, 0.04% (0.02) below the fit. `agrees` only asks that
    the bounds of the inputs, which are +-0.18, allow it, so the real gap is the 0.02. The fit
    is a number taken from observations of the Earth's axis, so it is entered with `measured`;
    the sum is a formula."""
    # J2, the flattening of the Earth's gravity, over its moment of inertia as a
    # share of M a^2, gives the dynamical ellipticity (C - A) / C.
    j2, inertia = (
        measured("1082.63(1)e-6", "nasa-earth-fact-sheet"),
        _constants.earth_axial_inertia_factor,
    )
    ellipticity = j2 / inertia

    # The tilt of the Earth's axis against its orbit, in radians.
    obliquity = measured("23.44(1)", "nasa-earth-fact-sheet") * pi / 180

    # The Sun: its pull, its mean distance, and the eccentricity of the Earth's
    # orbit, which lies in the ecliptic.
    sun = equator_precession(
        _orbits.sun.pull,
        measured("149.598(1)e9 m", "nasa-earth-fact-sheet"),
        measured("0.0167(1)", "nasa-earth-fact-sheet"),
        0,
        ellipticity,
        obliquity,
        _spin,
    )

    # The Moon: G times its mass, and the tilt of its orbit against the
    # ecliptic.
    moon_pull = _constants.gravitational * measured("0.07346(1)e24 kg", "nasa-moon-fact-sheet")
    sine_tilt = sin(measured("5.145(1)", "nasa-moon-fact-sheet") * pi / 180) ** 2
    moon = equator_precession(
        moon_pull,
        _orbits.moon_mean_half_length,
        _orbits.moon_mean_eccentricity,
        sine_tilt,
        ellipticity,
        obliquity,
        _spin,
    )
    # Williams 1994 fit, 15.94887 + 34.45770, via Wikipedia, Axial precession
    fit = measured("50.40657(1)", "williams-1994")

    # Turn radians per second into arcseconds a year.
    year = quantity("1 yr")
    arcsec = 180 * 3600 / pi
    total = (sun + moon) * year * arcsec
    return (
        agrees(total, fit) and not agrees(total * 2, fit) and not agrees(sun * year * arcsec, fit)
    )


@theorem
def the_earth_holds_its_mass_deeper_than_a_uniform_ball():
    """NASA gives 0.3308 for the Earth's I over M R^2. A uniform ball is 0.4, as the sum of the
    pieces says, so the Earth's mass lies nearer its middle, in its dense core."""
    earth = _constants.earth_axial_inertia_factor
    ball = moment_of_inertia("ball", _kg, _m) / (_kg * _m**2)
    return earth < ball and not earth < moment_of_inertia("rod", _kg, _m) / (_kg * _m**2)


@theorem
def a_body_with_no_sense_is_refused_with_a_message():
    """A negative mass, a velocity with three parts in a flat frame, and a top with a negative arm.

    Each is refused by an error that says what to change, or by being out of the range, and not
    with a wrong answer or a bare Python error.
    """
    refused = 0

    # Each of these calls makes no sense, and each must raise a ChemError.
    for call in (
        lambda: moment_of_inertia("rod", -_kg, _m),
        lambda: moment_of_inertia("ball", _kg, 0 * _m),
        lambda: coriolis((_m, _m, _m), quantity("1 s^-1")),
        lambda: equator_precession(1, _m, exact(2), 0, 1, 0, quantity("1 s^-1")),
    ):
        try:
            call()
        except ChemError:
            refused += 1

    # The fast top from above: in range with a positive arm, and out of it with
    # a negative one.
    top = (quantity("1 kg"), _G, quantity("0.05 m"), quantity("4e-4 kg m^2"), quantity("500 s^-1"))
    sideways = quantity("5e-4 kg m^2")
    arm = quantity("-0.05 m")
    return (
        refused == 4
        and top_precession.applies(quantity("1 s^-1"), *top, sideways)
        and not top_precession.applies(quantity("-1 s^-1"), top[0], _G, arm, *top[3:], sideways)
        and not clairaut.applies(exact("0.0033"), exact("0.0053"), exact("-0.0035"))
        and not foucault_turn.applies(
            quantity("1 s^-1"), -_spin, _paris, exact("0.03"), exact("0"), quantity("0.4 s^-1")
        )
    )
