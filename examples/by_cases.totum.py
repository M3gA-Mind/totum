"""Facts that are so for one reason in some cases, and for another in the rest.

Each theorem here has an `if` on numbers that nobody has chosen. It is run once for each way through
it, with the side that this way took given, and it has to hold on each. So it holds in every case.
"""

# Numbers that nobody has chosen. A theorem about them holds for every value
# they can take, and `above=0` says that a stiffness is always above zero.
_stiffness = unknown("k", "N/m", above=0)
_stretch = unknown("x", "m")
_one, _other = unknown("a", "m"), unknown("b", "m")
_far, _speed = unknown("s", "m"), unknown("v", "m/s")
_push, _least = unknown("p", "m s^-2"), unknown("w", "m/s")
_force, _way, _more = unknown("F", "N"), unknown("d", "m"), unknown("e", "m")


@theorem
def a_rope_never_pushes():
    """A rope pulls back when it is stretched, and does nothing when it is slack."""
    # Hooke's law while the rope is stretched, and no force at all while it is
    # slack. The checker runs each side of this `if` by itself.
    force = -_stiffness * _stretch if _stretch > 0 else 0 * _stiffness * _stretch

    # The force is never forwards, and it always points against the stretch.
    return show(force <= 0) and show(force * _stretch <= 0)


@theorem
def the_larger_of_two_is_their_mean_and_half_their_gap():
    """Whichever of the two is larger. `max` asks, so it takes cases as an `if` does."""
    larger = max(_one, _other)
    return show(larger == (_one + _other) / 2 + abs(_one - _other) / 2)


@theorem
def a_steady_push_never_turns_a_body_against_it():
    """What is pushed forwards never gets slower, and what is pushed backwards never gets faster.

    The push is fixed, so its side holds at every moment. A side about the speed would be about
    the start only.
    """
    # How the body moves: its place changes at its speed, and its speed at the
    # push.
    motion = [(_far, _speed), (_speed, _push)]

    # Forwards, a speed that starts at least `w` stays at least `w`; backwards,
    # one that starts at most `w` stays at most `w`.
    if _push >= 0:
        return lasts(motion, always=[], never_falls=[_speed >= _least])
    return lasts(motion, always=[], never_falls=[-_speed >= -_least])


@theorem
def work_is_at_most_force_times_way_in_size():
    """One claim, shown where the force is forwards and where it is not. So it holds for both."""
    claim = _force * _way <= abs(_force) * abs(_way)

    # The same claim on both sides of the `if`: `abs` is easy to work with once
    # the sign is known.
    if _force >= 0:
        return show(claim)
    return show(claim)


@theorem
def so_it_is_for_two_ways_in_a_row():
    """What was shown by cases has no side left in it, so it can be used for any formula."""
    # Two ways one after the other make one longer way, `d + e`.
    both = _way + _more

    # The theorem above, with `d + e` put in for `d`, is the one step this proof
    # needs.
    lemma = work_is_at_most_force_times_way_in_size.where([(_way, both)])
    return show(_force * both <= abs(_force) * abs(both), using=[lemma])


# Prints:
#
#     theorem 'a_rope_never_pushes': rests on nothing but its own numbers
#         path: 'x > 0'
#         path: '- x >= 0'
#     theorem 'a_steady_push_never_turns_a_body_against_it': rests on assumptions
#         at the start: 'v - w >= 0'
#         taken as fixed, having no rate: p, w
#         at the start: '- v + w >= 0'
#         path: 'p >= 0'
#         path: '- p > 0'
@main
def say_which_paths_were_taken():
    """Prints what two of the theorems rest on, and the paths through their `if`
    that they took.
    """
    print(a_rope_never_pushes.evidence)
    print(a_steady_push_never_turns_a_body_against_it.evidence)
