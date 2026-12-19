"""Light shone forward from a train moves at exactly c, whatever the speed of the train.

Einstein's second postulate is that light has one speed for everyone. In `spacetime` it is not
assumed again here: adding the speed of the train to c with the Lorentz transformation gives c back,
for every speed of the train below c.
"""

_spacetime = use("spacetime")
_c = use("constants").speed_of_light


@theorem
def a_torch_on_a_train_sends_light_at_light_speed():
    """Light from a torch on a train at any speed below c moves at c, seen from the ground."""
    # The speed of the train on the ground.
    train = unknown("v", "m/s")
    with given(train < _c, train > -_c, example=[train == _c * exact("3/5")]):
        return show(_spacetime.add_speeds(_c, train) == _c)


# Prints:
#
#     light from a train at 0.99 c: 1 c from the ground
@main
def shine_the_torch():
    """Print how fast light from a train at 0.99 c moves, seen from the ground."""
    speed = _spacetime.add_speeds(_c, _c * exact("99/100")) / _c
    print(f"light from a train at 0.99 c: {speed} c from the ground")
