"""Flow with friction: the equations of Navier and Stokes, checked at points in the fluid.

They are Newton's second law for a small piece of fluid. Nobody has a general solution, and
nobody knows whether a smooth flow always stays smooth in three dimensions. A few flows are
known exactly, and each of them is put into the equations here.

Blood is not one of them. In a glass tube narrower than about 300 microns it flows as if it were
thinner (Fahraeus and Lindqvist, 1931): the red cells crowd to the middle and leave a layer of
plasma at the wall to slide on. Pries and his colleagues fitted the apparent viscosity, as a
multiple of the plasma's, to measurements in tubes from 3.3 to 1978 microns wide.
"""

from itertools import pairwise as _pairwise

_calculus = use("calculus")
_fluids = use("fluids")
_mechanics = use("mechanics")
use("sources")


def _d(x, *by):
    """A derivative as a number, by time (0) or by x, y, or z (1, 2, or 3)."""
    return _calculus.derivative(x, *by).value


class Flow:
    """What the equations say about a flow at one place and time.

    `flow` gives the pressure divided by the density, and the three parts of the velocity, as
    functions of t, x, y, and z. `friction` is the viscosity divided by the density.
    """

    def __init__(self, flow, friction, event):
        """Take the slopes that the equations need."""
        event = [exact(x) if isinstance(x, int | str) else x for x in event]

        # Evaluate the flow with slopes carried up to the second, at this place
        # and time.
        pressure, *speeds = flow(*_calculus.variables(*event, order=2))
        zero = 0 * pressure
        speeds = [zero + v for v in speeds]

        # How much more fluid leaves a place than enters it.
        self.spreading = sum(_d(speeds[i - 1], i) for i in (1, 2, 3))

        # What is left of force = mass x acceleration, for each direction.
        self.left_over = tuple(
            _d(v, 0)
            + sum(speeds[j - 1].value * _d(v, j) for j in (1, 2, 3))
            + _d(zero + pressure, i)
            - friction * sum(_d(v, j, j) for j in (1, 2, 3))
            for i, v in zip((1, 2, 3), speeds, strict=True)
        )

        # How fast a small piece of fluid turns about the z axis: dv/dx - du/dy.
        self.spin = _d(speeds[1], 1) - _d(speeds[0], 2)


def _a_flow_at_an_event(flow):
    """The flow is one that `Flow` made, with its slopes at a place and a time."""
    return isinstance(flow, Flow)


@law(
    when=_a_flow_at_an_event,
    source="Batchelor, An Introduction to Fluid Dynamics, §3.3",
)
def nothing_piles_up(flow):
    """As much fluid leaves every place as enters it, if it cannot be squeezed."""
    return agrees(flow.spreading, 0)


@law(when=_a_flow_at_an_event, source="Batchelor, An Introduction to Fluid Dynamics, §3.3")
def navier_stokes(flow):
    """A piece of fluid speeds up as pressure and friction push it.

    Approximate: the fluid is not squeezed, and it is thick enough to count as continuous.
    """
    return all(agrees(x, 0) for x in flow.left_over)


def _obeys(flow, friction, event):
    """Whether a flow keeps its volume and obeys Navier and Stokes at this place
    and time.
    """
    found = Flow(flow, friction, event)
    return nothing_piles_up(found) and navier_stokes(found)


def through_a_pipe(radius, drop, viscosity):
    """The speed at a distance from the middle of a round pipe. `drop` is pressure per length."""

    def speed(away):
        """The speed at this distance from the middle: fastest there, and still
        at the wall.
        """
        return drop * (radius**2 - away**2) / (4 * viscosity)

    return speed


def pipe_flow(radius, drop, viscosity):
    """The volume per time through a round pipe (Hagen and Poiseuille)."""
    return pi * drop * radius**4 / (8 * viscosity)


def _gap_load_coefficient(radius, viscosity, supply):
    """The area-averaged pressure times gap height to the fourth power."""
    return 3 * viscosity * supply * radius**2 / 2


def injected_gap_fourth_power(radius, viscosity, supply, load):
    """The fourth power of the height of a round, flat gap under a mean pressure load.

    The stationary walls impose no slip in the radial direction. One wall uniformly supplies
    volume per area per time equal to supply divided by height, as in conduction-limited
    evaporation. The fluid is incompressible and inertia is neglected. The rim is at ambient
    pressure. The inputs are positive quantities in m, Pa s, m^2/s, and Pa, respectively.
    """
    for name, value, unit in (
        ("radius", radius, "m"),
        ("viscosity", viscosity, "Pa s"),
        ("supply", supply, "m^2/s"),
        ("load", load, "Pa"),
    ):
        if not isinstance(value, Quantity) or value.dimension != quantity(f"1 {unit}").dimension:
            raise ChemError(f"{name} must be a positive quantity in {unit}")
        if value.least <= 0:
            raise ChemError(f"{name} must be a positive quantity in {unit}")
    return _gap_load_coefficient(radius, viscosity, supply) / load


@theorem
def uniform_injection_gives_the_mean_load_of_a_round_gap():
    """Certify radial mass balance, plate mobility and the mean pressure for any flat gap.

    The flow per unit circumference times height is supply*r/2. The local pressure gradient
    times height^4 is then 6*viscosity*supply*r by the parabolic no-slip profile. To get the mean
    pressure, weight each gradient by the fraction of the disk it supports, r^2/R^2.
    """
    r, radius = unknown("radial coordinate", "m"), unknown("radius", "m")
    z, height = unknown("wall coordinate", "m"), unknown("gap height", "m")
    supply, viscosity = unknown("wall supply", "m^2/s"), unknown("fluid viscosity", "Pa s")
    speed_scale = 6 * supply * r
    scaled_speed = speed_scale * z * (height - z) / 2
    primitive = speed_scale * (height * z**2 / 4 - z**3 / 6)
    return (
        show(partial(r * supply * r / 2, r) == supply * r)
        and show(-viscosity * partial(partial(scaled_speed, z), z) == 6 * viscosity * supply * r)
        and show(partial(primitive, z) == scaled_speed)
        and show(
            integral(primitive, [(z, 1)], by=z, start=quantity("0 m"), end=height)
            == supply * r * height**3 / 2
        )
        and show(
            partial(_gap_load_coefficient(r, viscosity, supply) * r**2, r)
            == 6 * viscosity * supply * r**3
        )
        and show(
            integral(
                _gap_load_coefficient(r, viscosity, supply) * r**2,
                [(r, 1)],
                by=r,
                start=quantity("0 m"),
                end=radius,
            )
            == _gap_load_coefficient(radius, viscosity, supply) * radius**2
        )
    )


def slow_drag(viscosity, radius, speed):
    """The drag on a small ball that creeps through a fluid (Stokes)."""
    return 6 * pi * viscosity * radius * speed


def slip(path_over_radius):
    """How many times faster a tiny drop falls, as air slips past it (Cunningham and Millikan).

    The drag of Stokes takes air to be smooth. But air is made of molecules, and a drop feels that
    when they fly a good part of its radius between hits. Divide the drag by this number.
    Approximate, and only for paths below a third of the radius. The factor 0.874 is measured, from
    how drops of different sizes compare (Millikan, Phys. Rev. 2, 109, 1913).
    """
    if not 0 <= path_over_radius * 3 < 1:
        raise ChemError("the molecules must fly less than a third of the radius between hits")
    return 1 + exact("0.874") * path_over_radius


def _creeping(force, density, viscosity, radius, speed):
    """The fluid must flow far more smoothly than in a tap: a Reynolds number below 0.1."""
    return _fluids.reynolds(density, speed, 2 * radius, viscosity) < exact("0.1")


@law(
    when=_creeping,
    source=(
        "OpenStax University Physics Volume 1, §6.4, Drag Force and Terminal Speed "
        "(Stokes' law, F = 6 pi r eta v)"
    ),
)
def stokes_drag(force, density, viscosity, radius, speed):
    """Approximate: to 2%, as the ball must creep."""
    return abs(force / slow_drag(viscosity, radius, speed) - 1) < exact("0.02")


# Swimming at low Reynolds number. Purcell, Life at low Reynolds number, Am. J. Phys. 45, 3 (1977),
# doi:10.1119/1.10903, figures 4 to 7. With inertia gone, a body's speed is linear in the rate at
# which it changes shape, so how far it moves over a change of shape does not depend on how fast.


def stroke_displacement(primitives, stroke):
    """How far a body swims through a list of (shape, duration) steps, in units of its length.

    A shape is a tuple of angles. Each step changes one angle, with the others held. Along angle i
    the body moves m_i(shape) per radian, and `primitives[i]` is a function whose slope along angle
    i is m_i, so a step moves the body by the change of that function. The durations are checked
    and never used: in Stokes flow time does not matter, only the path in shapes.
    """
    if len(stroke) < 2:
        raise ChemError("a stroke needs at least two shapes")
    for shape, duration in stroke:
        if len(shape) != len(primitives):
            raise ChemError(f"each shape needs one angle per primitive: {shape} has {len(shape)}")
        if not (isinstance(duration, Quantity) and duration.dimension == quantity("1 s").dimension):
            raise ChemError(f"each step needs a time: it is {duration!r}")
        if not duration > 0 * duration:
            raise ChemError(f"each step must take some time: it takes {duration}")
    moved = 0
    for (before, _), (after, _) in _pairwise(stroke):
        changed = [i for i, (a, b) in enumerate(zip(before, after, strict=True)) if a != b]
        if len(changed) > 1:
            raise ChemError(f"a step may change one angle at a time: {before} to {after}")
        for i in changed:
            moved += primitives[i](*after) - primitives[i](*before)
    return moved


def _one_hinge_and_back(primitives, stroke):
    """The body has one angle to change, and the stroke ends in the shape it started from."""
    return len(primitives) == 1 and len(stroke) >= 2 and stroke[0][0] == stroke[-1][0]


@law(
    when=_one_hinge_and_back,
    source=(
        "Purcell, Life at low Reynolds number, Am. J. Phys. 45, 3 (1977), doi:10.1119/1.10903, "
        "figure 6, the scallop theorem"
    ),
)
def scallop_theorem(primitives, stroke):
    """A body with one hinge that ends where it began in shape has swum nowhere, however fast it
    opened and closed.

    In Stokes flow, at a Reynolds number far below 1, inertia is gone, and "time doesn't matter.
    The pattern of motion is the same, whether slow or fast, whether forward or backward in time."
    One hinge can only open and close again, a reciprocal motion, so the body retraces its path. It
    does not hold once inertia counts, nor for two or more hinges, which can go around a loop in
    shapes and swim.
    """
    return stroke_displacement(primitives, stroke) == 0


def _oseen_range(coefficient, reynolds):
    """Steady continuum flow past an isolated rigid no-slip sphere at diameter Re above 0
    and below 0.4.
    """
    return 0 < reynolds < exact("0.4")


def _oseen_normalized(reynolds):
    """The leading inertial correction, as a ratio to Stokes drag."""
    return 1 + 3 * reynolds / 16


def oseen_drag_coefficient(reynolds):
    """Predict the sphere drag coefficient in the range of oseen_sphere_drag."""
    if not _oseen_range(0, reynolds):
        raise ChemError("Oseen sphere drag needs diameter Reynolds number above 0 and below 0.4")
    return 24 * _oseen_normalized(reynolds) / reynolds


@law(
    when=_oseen_range,
    source="Proudman and Pearson, J. Fluid Mech. 2, 237 (1957), doi:10.1017/S0022112057000105",
)
def oseen_sphere_drag(coefficient, reynolds):
    """Check the first-order Oseen model, C_d = (24/Re)(1 + 3 Re/16).

    C_d divides the force by half the density times far-field speed squared times frontal area.
    Linearize Navier-Stokes advection about the uniform flow far from the sphere. Matching that
    outer flow to the near-sphere flow gives the 3/16 correction for diameter Reynolds number.
    A derivation certificate needs the exterior flow and asymptotic matching, open under #321.
    The range follows the falling-sphere tests of Kumagai and Fujiwara (1983), Figure 7.
    """
    return agrees(coefficient * reynolds, 24 * _oseen_normalized(reynolds))


def froude(speed, gravity, length):
    """Speed divided by sqrt(g L). Its square compares inertia to gravity."""
    return speed / sqrt(gravity * length)


def mach(speed, sound_speed):
    """Speed divided by local sound speed. Its square compares inertia to the bulk modulus."""
    return speed / sound_speed


def strouhal(frequency, length, speed):
    """The unsteady acceleration scale f U divided by the advective scale U squared over L."""
    return frequency * length / speed


def weber(density, speed, length, surface_tension):
    """The inertia pressure scale rho U squared divided by capillary pressure scale sigma/L."""
    return density * speed**2 * length / surface_tension


def bond(density_difference, gravity, length, surface_tension):
    """The gravity pressure difference across two fluids divided by capillary pressure sigma/L."""
    return density_difference * gravity * length**2 / surface_tension


def knudsen(mean_free_path, length):
    """Molecular mean free path divided by the flow length scale used in the continuum model."""
    return mean_free_path / length


@theorem
def oseen_drag_is_compared_with_falling_spheres():
    """At diameter Re about 0.120, 0.226 and 0.368, the drag exceeds Stokes by
    fractions 0.030, 0.058 and 0.064.

    Read the open circles in Kumagai and Fujiwara (1983), Figure 7, from terminal speeds and
    buoyant weight, with their stated finite-container correction. The plotted normalization
    uses Stokes drag, and no Oseen coefficient enters the measurement. The signed differences
    of measured C_d from Oseen, in units of 24/Re, are +0.0075, +0.015625 and -0.005.
    Including the reported 1.2% and graph reading, the absolute differences are below 0.033
    in these units. The point around Re=0.43 lies outside the stated range.
    """
    key = "kumagai-fujiwara-1983-sphere"
    rows = (
        ("0.1200(11)", "0.0300(50)"),
        ("0.2260(16)", "0.0580(50)"),
        ("0.3680(22)", "0.0640(50)"),
    )
    for re_read, drag_read in rows:
        reynolds = measured(re_read, key)
        excess = measured(drag_read, key)
        # Compare C_d/(24/Re), avoiding a second interval occurrence of the same Re.
        if not oseen_sphere_drag.applies(0, reynolds):
            return False
        if not abs(1 + excess - _oseen_normalized(reynolds)) < exact("0.033"):
            return False
    return not oseen_sphere_drag.applies(0, measured("0.430(3)", key))


# One time and place, t, x, y, z, at which each flow below is checked.
_event = (exact("1/2"), exact("1/3"), exact("1/4"), 1)


@theorem
def between_two_plates_the_speed_grows_evenly():
    """One plate stands still and the other slides. No pressure is needed."""
    return _obeys(lambda t, x, y, z: (0 * t, 3 * y, 0, 0), exact(2), _event)


@theorem
def in_a_pipe_the_speed_is_a_parabola():
    """The pressure drops evenly along z. A flatter flow would not obey the equations."""
    friction, drop = exact(2), exact(8)

    def right(t, x, y, z):
        """The pressure, and a speed along the pipe that falls as a parabola
        away from its axis.
        """
        return -drop * z, 0, 0, drop * (1 - x**2 - y**2) / (4 * friction)

    def flatter(t, x, y, z):
        """A speed flatter in the middle, which this pressure cannot drive."""
        return -drop * z, 0, 0, drop * (1 - (x**2 + y**2) ** 2) / (4 * friction)

    found = Flow(flatter, friction, _event)
    return _obeys(right, friction, _event) and not navier_stokes(found)


@theorem
def twice_as_wide_a_pipe_carries_sixteen_times_as_much():
    """The volume is the sum of the speed over the whole opening."""
    # A pipe 1 cm in radius, with a liquid about as thick as water.
    radius, drop, viscosity = quantity("1 cm"), quantity("1 Pa/m"), quantity("1 mPa s")
    speed = through_a_pipe(radius, drop, viscosity)

    # Add up the speed over thin rings of the opening, each 2 pi r wide.
    added = _calculus.integral(lambda r: 2 * pi * r * speed(r), 0 * radius, radius, 2, 6)
    return agrees(added, pipe_flow(radius, drop, viscosity)) and agrees(
        pipe_flow(2 * radius, drop, viscosity) / pipe_flow(radius, drop, viscosity), 16
    )


@theorem
def a_pattern_of_whirls_dies_away_by_friction():
    """Taylor and Green, 1937. Here the fluid also carries its own speed along, and the pressure
    balances that. Without friction the whirls would turn for ever.
    """
    friction = exact("1/10")

    def whirls(fading):
        """Whirls side by side, which fade at this rate."""

        def flow(t, x, y, z):
            """The pressure and the velocity of the whirls at this time and
            place.
            """
            left = _calculus.exponential(-fading * t)
            u = _calculus.cosine(x) * _calculus.sine(y) * left
            v = -_calculus.sine(x) * _calculus.cosine(y) * left
            p = -(_calculus.cosine(2 * x) + _calculus.cosine(2 * y)) * left**2 / 4
            return p, u, v, 0

        return flow

    # They must fade at twice the friction, not at any other rate, and with no
    # friction not at all.
    return (
        _obeys(whirls(2 * friction), friction, _event)
        and not navier_stokes(Flow(whirls(friction), friction, _event))
        and _obeys(whirls(exact(0)), exact(0), _event)
    )


@theorem
def a_shaken_plate_moves_only_the_fluid_near_it():
    """The motion fades as e^(-k y), and k = sqrt(pace / 2 friction). So honey follows further."""
    friction, k = exact(2), exact("3/2")
    pace = 2 * friction * k**2

    def flow(t, x, y, z):
        """A sideways wave, sent into the fluid by the plate at y = 0, that
        fades as it goes.
        """
        return 0 * t, _calculus.exponential(-k * y) * _calculus.cosine(pace * t - k * y), 0, 0

    return _obeys(flow, friction, _event)


@theorem
def a_whirlpool_can_turn_without_any_spin():
    """Where the speed falls as 1 / r, a floating leaf goes round but does not turn itself.

    Faster water then has lower pressure, as Bernoulli says.
    """

    def flow(t, x, y, z):
        """Water circling the z axis, at a speed of 1 / r, with the pressure
        that holds it there.
        """
        square = x**2 + y**2
        return -1 / (2 * square), -y / square, x / square, 0

    found = Flow(flow, exact(2), _event)
    return nothing_piles_up(found) and navier_stokes(found) and agrees(found.spin, 0)


@theorem
def fog_hangs_in_the_air():
    """A drop 10 um wide falls 3 mm a second. Weight and drag are then equal."""
    # The density of air and of water, and the viscosity of air, near room
    # temperature.
    air, water = quantity("1.2 kg/m^3"), quantity("998 kg/m^3")
    viscosity, radius = quantity("1.81e-5 Pa s"), quantity("5 um")

    # The weight of the drop, less the push of the air it displaces.
    weight = 4 * pi * radius**3 / 3 * (water - air) * use("constants").standard_gravity

    # It falls at the speed at which drag holds up that weight.
    speed = weight / (6 * pi * viscosity * radius)
    left = weight - slow_drag(viscosity, radius, speed)
    return (
        quantity("2.9 mm/s") < speed < quantity("3.1 mm/s")
        and stokes_drag(weight, air, viscosity, radius, speed)
        # With no force left over, the drop, of about 5.2e-13 kg, does not speed
        # up.
        and _mechanics.newton_second(left, quantity("5.2e-13 kg"), quantity("0 m s^-2"))
    )


@theorem
def a_falling_stone_is_too_fast_for_this_drag():
    """A stone 2 cm wide falling at 10 m/s through air is far outside the range
    of Stokes drag.
    """
    # A force, the density and viscosity of air, and the radius of the stone.
    ball = (quantity("1 N"), quantity("1.2 kg/m^3"), quantity("1.81e-5 Pa s"), quantity("1 cm"))
    return not stokes_drag.applies(*ball, quantity("10 m/s"))


@theorem
def a_finer_fog_slips_through_the_air():
    """Molecules of air fly about 66 nm. A drop 1 um wide falls an eighth faster for it."""
    # How far a molecule of air flies between hits, near room temperature and
    # pressure.
    path = quantity("66 nm")
    small, large = slip(path / quantity("0.5 um")), slip(path / quantity("0.1 mm"))
    return abs(small - exact("1.115")) < exact("0.001") and large < exact("1.001")


@theorem
def the_laws_of_a_flow_are_for_a_flow_at_a_place_and_a_time():
    """A bare number, which has no slopes, is refused, and so is a function not yet evaluated."""

    def still(t, x, y, z):
        """Nothing moves, and the pressure is the same everywhere."""
        return 0 * x, 0 * x, 0 * x, 0 * x

    found = Flow(still, exact(1), _event)
    return (
        nothing_piles_up.applies(found)
        and navier_stokes.applies(found)
        and not any((nothing_piles_up.applies(exact(1)), navier_stokes.applies(still)))
    )


@theorem
def a_scallop_that_opens_slowly_and_shuts_fast_goes_nowhere():
    """A hinge that moves the body 1 + theta^2 per radian. Opening from 0 to 1 radian over ten
    seconds moves it 4/3 of its length; snapping shut in a tenth of a second brings it back. Any
    paces, and any number of strokes, give zero.
    """
    primitives = (lambda theta: theta + theta**3 / 3,)
    slow, fast = quantity("10 s"), quantity("0.1 s")
    opened = ((exact(0),), slow), ((exact(1),), fast)
    stroke = (*opened, ((exact(0),), slow))
    twice = (*stroke, ((exact("1/2"),), fast), ((exact(1),), fast), ((exact(0),), slow))
    return (
        stroke_displacement(primitives, opened) == exact("4/3")
        and scallop_theorem(primitives, stroke)
        and scallop_theorem(primitives, twice)
        and not scallop_theorem.applies(primitives, opened)
    )


@theorem
def two_hinges_going_around_a_loop_swim():
    """Purcell's figure 7: a body with two hinges takes shapes S1 to S5 around a square in
    (theta_1, theta_2) and swims. When the first hinge moves the body theta_2 per radian and the
    second does not move it, the loop moves the body by the area it encloses, 4, and the loop run
    the other way moves it back by 4. The scallop theorem does not apply, as there are two hinges.
    """
    primitives = (lambda one, two: one * two, lambda one, two: 0)
    second = quantity("1 s")
    corners = ((1, -1), (-1, -1), (-1, 1), (1, 1), (1, -1))
    loop = tuple(((exact(a), exact(b)), second) for a, b in corners)
    return (
        stroke_displacement(primitives, loop) == 4
        and stroke_displacement(primitives, loop[::-1]) == -4
        and not scallop_theorem.applies(primitives, loop)
    )


@theorem
def a_bacterium_lives_far_below_a_reynolds_number_of_1():
    """Purcell's figures 2 and 4. A body 1 micron across, at 30 microns a second in water (1
    centipoise, 1 g per cm^3), has a Reynolds number of 3 x 10^-5. For water, viscosity^2 / density
    is 10^-4 dyne, and Stokes' drag at a Reynolds number of 1, from the ball's radius, is 6 pi
    times that for a ball of any size.
    """
    water, density = quantity("1e-3 Pa s"), quantity("1 g/cm^3")  # 1 centipoise
    scale = water**2 / density
    held = True
    for radius in (quantity("1 um"), quantity("1 m")):
        speed = water / (density * radius)
        # Without pi, the drag's viscosity x radius x speed is exactly the scale at any size.
        held = held and water * radius * speed == scale
        held = held and agrees(slow_drag(water, radius, speed), 6 * pi * scale)
    return (
        held
        and _fluids.reynolds(density, quantity("30 um/s"), quantity("1 um"), water) == exact("3e-5")
        and scale == quantity("1e-9 N")  # 10^-4 dyne
    )


# ---------------------------------------------------------------------------------------------
# Blood in a narrow tube: the Fahraeus-Lindqvist effect.
# ---------------------------------------------------------------------------------------------

_PRIES = (
    "relative apparent viscosities of human blood in glass tubes 3.3 to 1978 microns across, at "
    "hematocrits up to 0.9 and shear rates of 50 per second or more, compiled from the literature "
    "(from Fahraeus and Lindqvist, Am. J. Physiol. 96, 562 (1931), "
    "doi:10.1152/ajplegacy.1931.96.3.562, on) and measured anew by Pries, Neuhaus and "
    "Gaehtgens, Am. J. Physiol. 263, H1770 (1992), doi:10.1152/ajpheart.1992.263.6.H1770; the "
    "fit as eqs. 3 to 5 of Secomb and Pries, C. R. Physique 14, 470 (2013), "
    "doi:10.1016/j.crhy.2013.04.002"
)


def _power(x, p):
    """x^p for x above zero and any p, as exp(p log x)."""
    return exp(p * log(x))


def blood_viscosity_at_normal_hematocrit(diameter):
    """The apparent viscosity of blood with 45% red cells in a tube of this diameter, as a
    multiple of the plasma's: 220 exp(-1.3 D) + 3.2 - 2.44 exp(-0.06 D^0.645), with D in
    microns."""
    d = diameter / quantity("1 um")
    return (
        220 * exp(exact("-1.3") * d)
        + exact("3.2")
        - exact("2.44") * exp(exact("-0.06") * _power(d, exact("0.645")))
    )


def _hematocrit_curvature(diameter):
    """C = (0.8 + exp(-0.075 D)) (-1 + 1 / (1 + 1e-11 D^12)) + 1 / (1 + 1e-11 D^12): how far
    from a straight line the viscosity rises with the share of red cells."""
    d = diameter / quantity("1 um")
    narrow = 1 / (1 + exact("1e-11") * d**12)
    return (exact("0.8") + exp(exact("-0.075") * d)) * (narrow - 1) + narrow


def relative_blood_viscosity(diameter, hematocrit):
    """The apparent viscosity of blood in a tube, as a multiple of its plasma's:
    1 + (mu_0.45 - 1) ((1 - H)^C - 1) / ((1 - 0.45)^C - 1), where H is the share of the flow
    that is red cells."""
    c = _hematocrit_curvature(diameter)
    share = (_power(1 - hematocrit, c) - 1) / (_power(exact("0.55"), c) - 1)
    return 1 + (blood_viscosity_at_normal_hematocrit(diameter) - 1) * share


def _a_measured_tube(relative, diameter, hematocrit):
    """The tube is from 3.3 to 1978 microns across and red cells are from none to 90% of the
    flow: the measurements that the fit was made to, all at shear rates of 50 per second or
    more."""
    return quantity("3.3 um") <= diameter <= quantity("1978 um") and exact(
        0
    ) <= hematocrit <= exact("0.9")


@law(when=_a_measured_tube, fitted_on=_PRIES)
def fahraeus_lindqvist(relative, diameter, hematocrit):
    """The apparent viscosity of blood in a tube, as a multiple of its plasma's, agrees with
    `relative_blood_viscosity`: it falls as the tube narrows below a few hundred microns, to a
    least value near 7 microns, and rises again in tubes narrower than a red cell.

    Approximate: an empirical fit, in glass tubes, at high shear. In living microvessels the
    apparent viscosity is substantially higher than this fit says (Secomb and Pries, eqs. 6
    and 7), and at low shear blood is thicker."""
    return agrees(relative, relative_blood_viscosity(diameter, hematocrit))


@theorem
def blood_in_a_40_micron_tube_is_two_thirds_as_thick_as_in_a_300_micron_tube():
    """With 45% red cells, blood in a 40 micron tube is 1.92 times as thick as its plasma, and in
    a 300 micron tube 2.97 times: a ratio of 0.65, close to the 60% that Fahraeus and Lindqvist
    measured. The fit's own formula for 45% is the general one at H = 0.45."""
    narrow, wide = quantity("40 um"), quantity("300 um")
    thin, thick = (blood_viscosity_at_normal_hematocrit(d) for d in (narrow, wide))
    return (
        exact("1.92") < thin < exact("1.93")
        and exact("2.97") < thick < exact("2.98")
        and exact("0.6") < thin / thick < exact("0.7")
        and fahraeus_lindqvist(thin, narrow, exact("0.45"))
        and fahraeus_lindqvist(thick, wide, exact("0.45"))
    )


@theorem
def blood_is_thinnest_in_a_tube_about_as_wide_as_a_red_cell():
    """With 45% red cells the apparent viscosity is 1.25 times the plasma's at 7 microns, below
    both 4.07 at 3.3 microns, where the cells must squeeze through one by one, and 1.92 at 40
    microns. In the widest tube measured it is 3.2, blood's viscosity in bulk."""
    at = blood_viscosity_at_normal_hematocrit
    least = at(quantity("7 um"))
    return (
        exact("1.24") < least < exact("1.26")
        and exact("4.06") < at(quantity("3.3 um")) < exact("4.08")
        and least < at(quantity("40 um"))
        and exact("3.19") < at(quantity("1978 um")) < exact("3.2")
    )


@theorem
def plasma_alone_has_the_plasmas_viscosity_and_the_fit_is_held_to_its_data():
    """With no red cells the blood is plasma, of relative viscosity 1, in any tube. Tubes
    narrower than 3.3 microns or wider than 1978, and flows more than 90% red cells, are outside
    the measurements, and the law refuses them."""
    law = fahraeus_lindqvist
    d = quantity("40 um")
    return (
        agrees(relative_blood_viscosity(d, exact(0)), exact(1))
        and law(exact(1), d, exact(0))
        and not law.applies(exact(1), quantity("2 um"), exact("0.45"))
        and not law.applies(exact(1), quantity("3 mm"), exact("0.45"))
        and not law.applies(exact(1), d, exact("0.95"))
    )


# ---------------------------------------------------------------------------------------------
# The friction of a full pipe: the Darcy factor, laminar and turbulent (Colebrook and Moody).
# ---------------------------------------------------------------------------------------------
_COLEBROOK = (
    "Colebrook, Turbulent flow in pipes, with particular reference to the transition region"
    " between the smooth and rough pipe laws, J. Inst. Civ. Eng. 11, 133 (1939),"
    " doi:10.1680/ijoti.1939.13150, as written in Wikipedia, Darcy friction factor formulae,"
    " https://en.wikipedia.org/wiki/Darcy_friction_factor_formulae, read on 2026-12-28; charted"
    " by Moody, Friction factors for pipe flow, Trans. ASME 66, 671 (1944), doi:10.1115/1.4018140"
)
_TEN = log(10)


def _plain_number(x):
    """Whether `x` is a number with no unit, and not True or False."""
    if isinstance(x, bool):
        return False
    try:
        return (x * quantity("1 m") / quantity("1 m")).dimension == quantity("1").dimension
    except ChemError, TypeError, AttributeError:
        return False


def darcy_friction(drop, diameter, density, speed):
    """f = (pressure drop per length) D / (rho V^2 / 2): the pipe's friction, with no unit."""
    return drop * diameter / (density * speed**2 / 2)


def colebrook_side(friction, reynolds, roughness):
    """-2 log10(e / 3.7 D + 2.51 / (Re sqrt f)), which Colebrook sets equal to 1 / sqrt f.

    `roughness` is the height of the bumps over the width of the pipe, e / D.
    """
    return -2 * log(roughness / exact("3.7") + exact("2.51") / (reynolds * sqrt(friction))) / _TEN


def colebrook_friction(reynolds, roughness):
    """The Darcy factor f that solves Colebrook's equation, with a bound that holds the root.

    Putting x = 1 / sqrt f back into the right side, g(x), 40 times from x = 8 gives a guess y.
    The root is then bracketed: g falls as x grows, so x - g(x) only rises, and if it is below
    zero at y - e and above zero at y + e, with e a billionth of y, the root is between them.
    Both signs are checked with bounded arithmetic, and the answer is the bracket, as f.
    """
    if not (_plain_number(reynolds) and _plain_number(roughness)):
        raise ChemError("the Reynolds number and the roughness are numbers with no unit")
    if not (reynolds > 4000 and roughness >= 0):
        raise ChemError("Colebrook needs a Reynolds number above 4000 and a roughness from 0 up")
    guess = exact(8)
    for _ in range(40):
        guess = colebrook_side(1 / guess**2, reynolds, roughness)
    middle_ = guess.value
    reach = middle_ * exact("1e-9")

    def miss(x):
        return x - colebrook_side(1 / x**2, reynolds, roughness)

    try:
        bracketed = middle_ > 1 and miss(middle_ - reach) < 0 < miss(middle_ + reach)
    except ChemError:
        bracketed = False
    if not bracketed:
        raise ChemError("Colebrook's equation did not settle for this pipe")
    return 1 / Quantity.bounded(middle_, pi.dimension, reach) ** 2


def _turbulent_and_full(friction, reynolds, roughness):
    """The friction factor is above zero, the Reynolds number is above 4000, and the roughness,
    as a share of the width, is not below zero."""
    return (
        all(_plain_number(x) for x in (friction, reynolds, roughness))
        and friction > 0
        and reynolds > 4000
        and roughness >= 0
    )


@law(when=_turbulent_and_full, source=_COLEBROOK)
def colebrook(friction, reynolds, roughness):
    """1 / sqrt f = -2 log10(e / 3.7 D + 2.51 / (Re sqrt f)), for a full pipe in turbulent flow.

    The friction factor is above zero, the Reynolds number is above 4000, and the roughness,
    as a share of the width, is not below zero. Approximate: an empirical fit to smooth and
    rough pipes, to 10%, the accuracy Moody gave his chart for rough pipes (5% for smooth ones,
    as quoted on the page). Between Re 2300 and 4000 the flow is neither laminar nor turbulent
    and no formula holds; below 2300 the factor is 64 / Re whatever the roughness.
    """
    return abs(friction / colebrook_friction(reynolds, roughness) - 1) < exact("0.1")


@theorem
def a_laminar_pipe_has_a_friction_factor_of_64_over_its_reynolds_number():
    """Hagen and Poiseuille's flow, with V the mean speed, gives f Re = 64 for any pipe.

    Here water in a pipe 1 cm across with a drop of 10 Pa/m. Colebrook does not apply.
    """
    radius, drop = quantity("5 mm"), quantity("10 Pa/m")
    viscosity, density = quantity("1 mPa s"), quantity("1000 kg/m^3")
    speed = pipe_flow(radius, drop, viscosity) / (pi * radius**2)
    friction = darcy_friction(drop, 2 * radius, density, speed)
    reynolds = _fluids.reynolds(density, speed, 2 * radius, viscosity)
    return (
        agrees(friction * reynolds, exact(64))
        and reynolds < 2300
        and not colebrook.applies(friction, reynolds, exact(0))
    )


@theorem
def a_smooth_pipe_at_a_hundred_thousand_has_a_factor_of_0_018():
    """Colebrook gives 0.0180 for a smooth pipe at Re = 1e5, within 2% of Blasius' 0.3164 Re^-1/4.

    Blasius is a fit for smooth pipes up to Re = 1e5, quoted on the same page.
    """
    found = colebrook_friction(exact(100_000), exact(0))
    blasius = exact("0.3164") / sqrt(sqrt(exact(100_000)))
    return (
        exact("0.0179") < found < exact("0.0181")
        and abs(found / blasius - 1) < exact("0.02")
        and colebrook(exact("0.018"), exact(100_000), exact(0))
        and not colebrook(exact("0.021"), exact(100_000), exact(0))
    )


@theorem
def rough_pipes_stop_caring_about_the_reynolds_number():
    """With bumps a hundredth of the width, Re = 1e6 and 1e8 give factors within 1% of each other.

    Both are within 1% of the fully rough 1 / (2 log10(3.7 D / e))^2 = 0.0379, which Colebrook's
    equation falls to as 2.51 / (Re sqrt f) vanishes. A smooth pipe keeps falling: 0.0116 at
    1e6 against 0.0180 at 1e5.
    """
    rough = exact("0.01")
    fully = 1 / (2 * log(exact("3.7") / rough) / _TEN) ** 2
    near, far = (colebrook_friction(exact(r), rough) for r in (10**6, 10**8))
    smooth = colebrook_friction(exact(10**6), exact(0))
    return (
        abs(near / far - 1) < exact("0.01")
        and abs(far / fully - 1) < exact("0.01")
        and exact("0.0378") < fully < exact("0.0380")
        and exact("0.0115") < smooth < exact("0.0117")
    )


@theorem
def colebrook_is_for_turbulent_full_pipes():
    """A Reynolds number of 3000, a roughness below zero, or a factor with a unit is refused."""
    f = exact("0.03")
    return (
        not colebrook.applies(f, exact(3000), exact(0))
        and not colebrook.applies(f, exact(10_000), exact("-0.001"))
        and not colebrook.applies(quantity("0.03 m"), exact(10_000), exact(0))
        and not colebrook.applies(exact(0), exact(10_000), exact(0))
        and not colebrook.applies(f, True, exact(0))
    )
