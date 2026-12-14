"""A pendulum, moved step by step under gravity, against the formulas for its period."""

# Gravity at the surface of the Earth, as set by convention, and the library's
# laws of motion.
gravity = use("constants").standard_gravity
mechanics = use("mechanics")
oscillations = use("oscillations")

# A pendulum 1 m long, with a bob of 1 kg on the end.
length, bob = quantity("1 m"), quantity("1 kg")


def swing(start, steps=400):
    """Let go at an angle, and return the period and the speed at the lowest point.

    Each step uses the pull at its middle (leapfrog). The bob reaches the bottom after a
    quarter of a period, part of the way through the last step.
    """
    # The formula only picks the size of a step, so that about 400 steps reach
    # the bottom. The period itself is counted from the steps.
    step = oscillations.pendulum_period(length, gravity, start) / (4 * steps - 2)
    step = Quantity(step.value, step.dimension)

    # The bob starts at rest, at the angle it is let go from.
    angle, turning, time = start, quantity("0 s^-1"), quantity("0 s")

    # Step until the bob passes the lowest point. Each second, gravity changes
    # how fast it turns by g / length times sin(angle).
    while angle > 0:
        before = angle
        middle = angle + turning * step / 2
        turning = _tidy(turning - gravity / length * sin(middle) * step)
        angle = _tidy(middle + turning * step / 2)
        time = time + step

    # The last step went past the bottom. Take off the part of it that came
    # after, along a straight line between the angles at its two ends, and swing
    # four quarters to get the period.
    late = -angle / (before - angle) * step
    return 4 * (time - late), abs(turning) * length


def _tidy(q):
    """Keep the middle value only: the steps themselves are a far larger error than rounding."""
    return Quantity(q.value, q.dimension)


# Let go at 0.05, 0.5, 1, and 2 radians from the bottom: from a small swing to
# one of about 115 degrees. Each gives a period and a speed at the bottom.
starts = [exact(start) for start in ("0.05", "0.5", "1", "2")]
found = {start: swing(start) for start in starts}


@theorem
def steps_agree_with_the_exact_period():
    """For every swing, the stepped period is within 0.01% of Gauss's formula.

    The formula holds for a swing of any size below half a turn, so it is
    checked here against motion that never used it but to choose a step.
    """
    return all(
        abs(period / oscillations.pendulum_period(length, gravity, start) - 1) < exact("0.0001")
        for start, (period, _) in found.items()
    )


@theorem
def the_simple_formula_works_only_for_small_swings():
    """2 pi sqrt(length / gravity) is right at 0.05 radians, and 30% short at 2."""
    # The stepped periods for the smallest swing and the widest.
    small, wide = found[starts[0]][0], found[starts[-1]][0]
    simple = 2 * pi * sqrt(length / gravity)
    return (
        oscillations.small_pendulum(small, length, gravity, starts[0])
        and not oscillations.small_pendulum.applies(wide, length, gravity, starts[-1])
        and wide > simple * exact("1.3")
    )


@theorem
def height_turns_into_speed():
    """What the bob loses in height it gains in motion, whatever the path."""
    # The energy of motion at the bottom, over the work gravity did on the way
    # down, is 1 within 0.01%. The bob falls by length times (1 - cos(start)).
    return all(
        abs(
            mechanics.kinetic_energy(bob, speed)
            / mechanics.work(bob * gravity, length * (1 - cos(start)))
            - 1
        )
        < exact("0.0001")
        for start, (_, speed) in found.items()
    )


# Prints:
#
#     let go at 0.05 rad: 2.0067 s per swing, 0.157 m/s at the bottom
#     let go at 0.50 rad: 2.0382 s per swing, 1.550 m/s at the bottom
#     let go at 1.00 rad: 2.1395 s per swing, 3.003 m/s at the bottom
#     let go at 2.00 rad: 2.6663 s per swing, 5.270 m/s at the bottom
#
@main
def let_the_pendulum_go():
    """Prints the period and the speed at the bottom of each swing, as the steps
    found them.
    """
    for start, (period, speed) in found.items():
        print(
            f"let go at {float(start):.2f} rad: {float(period.value):.4f} s per swing, "
            f"{float(speed.value):.3f} m/s at the bottom"
        )
