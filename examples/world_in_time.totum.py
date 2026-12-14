"""Grains of sand sink through whirling water: a world with a clock, followed there and back.

The water is followed cell by cell. The flow around each grain is far finer than a cell, so an
equation stands in for it: the drag of Stokes. A grain this small also forgets a push within a
quarter of a millisecond. So there is no need to follow that either. It goes where the water goes,
and sinks through it at a steady speed. This lets the world tick a hundred times more slowly, and
the program checks that it makes no difference.
"""

# The library's laws of moving bodies, of water, of flowing water in cells, and
# of slow flow.
bodies = use("moving_bodies")
fluids = use("fluids")
flowing = use("flowing_fluid")
viscous = use("viscous_flow")

# A square tank 16 mm on a side, and a grain of sand 20 micrometres (um) in
# radius. Sand is 2650 kg per cubic metre; the water is at 20 degrees Celsius,
# as in `fluids`.
side = quantity("16 mm")
radius = quantity("20 um")
sand, water_ = quantity("2650 kg/m^3"), fluids.water_density
room = 4 * pi / 3 * radius**3
g = use("constants").standard_gravity
pull = room * (sand - water_) * g  # The weight, less that of the water it displaces.

# By Stokes, the drag on a creeping ball is its speed times 6 pi times the
# viscosity and radius. A grain sinks at the speed where that drag balances the
# pull.
strength = viscous.slow_drag(fluids.water_viscosity, radius, quantity("1 m/s")) / quantity("1 m/s")
sinking = pull / strength

# The equation holds only for a grain that creeps, and this one does.
assert viscous.stokes_drag(pull, water_, fluids.water_viscosity, radius, sinking)


def swirl(x, y):
    """Four whirls, which turn left and right in turns at up to 5 mm/s."""
    # The water flows along the lines where this stays the same: one wave of
    # sine across the tank.
    turn = 2 * pi / side
    return quantity("5 mm/s") / turn * sin(turn * x) * sin(turn * y)


def stream(world_, place):
    """How fast the water moves at a place."""
    return flowing.speed_at(world_.water, place)


@rule
def grains_go_along(world_):
    """A grain moves with the water around it, and sinks through that at a steady speed."""
    # Only the grains, whose things are bodies, move this way. The water has
    # rules of its own.
    rates = {}
    for name, one in world_.things.items():
        if one.name == "body":
            along, up = stream(world_, one.place)
            rates[name] = {"place": (along, up - sinking)}
    return rates


@rule
def grains_are_pulled_down(world_):
    """Gravity pulls a grain down, and the water it displaces holds it up a little."""
    # Nothing sideways, and downwards the pull over the mass of the grain.
    down = (0 * g, -pull / (room * sand))
    return {name: {"velocity": down} for name, one in world_.things.items() if one.name == "body"}


def tank(tick):
    """The whirling water, with three grains in it that move with the water."""
    # A world whose clock ticks at `tick`, with the water in 8 by 8 cells, each
    # 2 mm wide.
    made = world(tick).add(
        "water",
        flowing.fluid((8, 8), side / 8, water_, fluids.water_viscosity, swirl=swirl),
    )
    for name, x, y in (
        ("left", "2 mm", "12 mm"),
        ("middle", "7 mm", "9 mm"),
        ("right", "13 mm", "5 mm"),
    ):
        # Each grain starts with the speed of the water where it is, less its
        # sinking.
        place = quantity(x), quantity(y)
        along, up = stream(made, place)
        made = made.add(name, bodies.body(room * sand, place, (along, up - sinking)))
    return made.let(flowing.flows)


# The world with the equation: it ticks every 10 ms, and the grains go where the
# water goes.
start = tank(quantity("10 ms")).let(grains_go_along)
grains = "left", "middle", "right"


@theorem
def the_equation_gives_what_following_each_push_gives():
    """With every push on the grains followed, which takes a tick of 0.1 ms, they end up at the
    same places to within a thousandth of the way they went.
    """
    # The same tank, but every push on each grain is followed: gravity,
    # buoyancy, and drag.
    time = quantity("10 ms")
    pushed = tank(quantity("0.1 ms")).let(
        bodies.moves, grains_are_pulled_down, bodies.drags(strength, stream)
    )
    slow, quick = pushed.after(time), start.after(time)

    # The gap between the two ways must be less than a thousandth of the way the
    # grain went.
    for name in grains:
        (x, y), (x2, y2), (x0, y0) = (w.things[name].place for w in (slow, quick, start))
        if not sqrt((x - x2) ** 2 + (y - y2) ** 2) * 1000 < sqrt((x - x0) ** 2 + (y - y0) ** 2):
            return False
    return True


@theorem
def the_whole_tank_goes_back_to_the_start():
    """Friction has slowed the water, but the world remembers where it has been."""
    # A second forwards and a second back is exactly where it began, not merely
    # near it.
    return start.after(quantity("1 s")).before(quantity("1 s")) == start


# Prints:
#
#     each grain sinks at 1.44 mm/s through the water
#     Places are in mm from the lower left corner.
#       time   fastest water               left          middle           right
#         0 s   4.50 mm/s          (2.00, 12.00)    (7.00, 9.00)   (13.00, 5.00)
#      500 ms   3.89 mm/s          (2.22, 12.64)    (5.91, 7.98)   (13.15, 3.37)
#         1 s   3.36 mm/s          (2.67, 12.85)    (4.41, 7.35)   (12.36, 2.15)
#     1500 ms   2.90 mm/s          (3.11, 12.74)    (3.00, 6.53)   (11.22, 1.49)
#         2 s   2.50 mm/s          (3.41, 12.39)    (2.25, 5.31)   (10.22, 1.07)
#         0 s   4.50 mm/s          (2.00, 12.00)    (7.00, 9.00)   (13.00, 5.00)
#
@main
def follow_the_grains():
    """Prints where each grain is every half second, and then at the start
    again.
    """
    print(f"each grain sinks at {float(sinking.value * 1000):.2f} mm/s through the water")
    print("Places are in mm from the lower left corner.")
    print("  time   fastest water   " + "".join(f"{name:>16}" for name in grains))

    # Places are kept in metres, so a thousand times one is in mm. The last row
    # goes back to 0 s.
    for time in ("0 s", "500 ms", "1 s", "1500 ms", "2 s", "0 s"):
        now = start.at(quantity(time))
        places = (tuple(float(x.value * 1000) for x in now.things[name].place) for name in grains)
        shown = "".join(f"{f'({x:.2f}, {y:.2f})':>16}" for x, y in places)
        fastest = float(now.water.flow.fastest.value * 500)
        print(f"{time:>7}   {fastest:.2f} mm/s       {shown}")
