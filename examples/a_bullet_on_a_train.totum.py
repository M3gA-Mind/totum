"""A bullet fired forward on a fast train never moves faster than light, for every two speeds.

Einstein's question: if a train moves at nearly the speed of light, and someone on it fires a
bullet forward at nearly the speed of light, does the bullet pass light? Galileo would add the two
speeds. The Lorentz transformation of `spacetime` adds them as (u + v) / (1 + u v / c^2), and that
stays below c whenever both speeds do. The speeds are unknown, so this is a proof for every pair
and not a test of a few.

A train at exactly c is refused: `spacetime.gamma` raises an error, as nothing with mass gets there.
"""

_spacetime = use("spacetime")
_c = use("constants").speed_of_light


@theorem
def a_bullet_fired_on_a_fast_train_never_passes_light():
    """Any two speeds between -c and c add up to a speed between -c and c."""
    # The speed of the bullet on the train, and of the train on the ground.
    bullet, train = unknown("u", "m/s"), unknown("v", "m/s")
    with given(
        bullet < _c,
        bullet > -_c,
        train < _c,
        train > -_c,
        example=[bullet == _c * exact("3/5"), train == _c * exact("3/5")],
    ):
        seen_from_the_ground = _spacetime.add_speeds(bullet, train)
        return show(seen_from_the_ground < _c) and show(seen_from_the_ground > -_c)


# Prints:
#
#     train at 0.9 c, bullet at 0.9 c on it: 180/181 c from the ground
@main
def fire_the_bullet():
    """Print how fast a bullet at nine tenths of c, on a train at nine tenths of c, goes."""
    speed = _spacetime.add_speeds(_c * exact("9/10"), _c * exact("9/10")) / _c
    print(f"train at 0.9 c, bullet at 0.9 c on it: {speed.value} c from the ground")
