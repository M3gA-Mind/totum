"""A swimmer that only opens and closes its shell ends each stroke where it began.

In thick fluid, where inertia counts for nothing, how far a swimmer moves depends on the shape it
is in and not on how fast it changes shape. A scallop has one hinge, so it has one shape number,
and closing retraces opening backwards. Purcell called this the scallop theorem: such a swimmer
gets nowhere, however hard it beats (E. M. Purcell, "Life at low Reynolds number", Am. J. Phys.
45, 3, 1977).

Here the hinge angle q runs from Q down to 0, one stroke. The swimmer's speed is taken to be a
fixed rate k times how far the hinge is from the middle of its range, which is the simplest speed
that changes sign halfway. Over the stroke the place x is shown to come back to where it started,
by `returns`, which adds up the speed over the stroke and asks for that sum to be zero. Nothing
here says how far the swimmer wanders inside the stroke, only where it is at the end of one.
"""

# The hinge angle, how far the swimmer has gone, how fast it swims per unit of angle, and the
# angle the stroke starts from. All are plain numbers: the point is the shape of the stroke.
_hinge, _place = unknown("q"), unknown("x")
_rate, _opening = unknown("k"), unknown("Q")

# One stroke: the hinge closes steadily, and the swimmer's speed changes sign at the halfway
# angle Q / 2, going one way while the shell is wide and the other while it is narrow.
_STROKE = [(_hinge, -1), (_place, -_rate * (_hinge - _opening / 2))]


@theorem
def a_stroke_gets_nowhere() -> bool:
    """The swimmer is back where it began at the end of a stroke, whatever k and Q are."""
    with given(
        _rate > 0,  # it does swim
        _opening > 0,  # the shell does open
        example=[_rate == 1, _opening == 2, _hinge == 2, _place == 0],
    ):
        return returns(_place == 0, _STROKE, cycles=_hinge, by=_opening)


# Prints:
#
#     A scallop's stroke gets it nowhere, whatever k and Q are.
@main
def scallop() -> None:
    """Say what the theorem shows."""
    print("A scallop's stroke gets it nowhere, whatever k and Q are.")
