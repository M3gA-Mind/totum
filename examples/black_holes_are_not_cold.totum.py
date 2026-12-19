"""Black holes are warm, and must shine: Hawking's first view, shown wrong from the laws alone.

In 1973 Bardeen, Carter and Hawking proved that black holes obey laws like those of heat, with the
pull at the edge in place of temperature and the area of the edge in place of entropy. They wrote
that this was only a likeness: a black hole takes in everything and gives out nothing, so its
temperature is zero (Commun. Math. Phys. 31, 161). Bekenstein disagreed. A year later Hawking
showed that black holes do shine (Nature 248, 30, 1974).

This program takes only two laws, and shows that the view of 1973 breaks them:

- the first law of black holes, from Einstein's gravity: dM = k dA / (8 pi), for a hole without
  turn, whose edge has area A = 16 pi M^2 and pull k = 1 / (4 M), with G = c = 1;
- the second law of heat: the entropy of the world never goes down.

If a black hole had no entropy, dropping a box of hot gas into it would take the box's entropy out
of the world, so the hole needs an entropy. Its edge is the only thing that never shrinks, so take
any entropy eta A with eta above zero. Then the first law gives it a temperature above zero, and
a warm body that only takes in heat breaks the second law in a colder room. So it must shine.

What this does not give is the number eta. That needs quantum fields near the edge, which
`hawking_radiation.totum.py` takes from Hawking's paper of 1975. Pi is an unknown above 3 here, so
the proofs hold for any number in its place, and so for pi itself.
"""

_holes = use("rotating_black_holes")
_solar = use("stars").solar_mass

# Pi, which the proofs never need to know exactly.
_pi = unknown("pi", above=3)


def _area(mass_):
    """The area of the edge of a hole without turn, with G = c = 1."""
    return 16 * _pi * mass_**2


def _pull(mass_):
    """The pull at its edge, as measured from far away."""
    return 1 / (4 * mass_)


@theorem
def the_first_law_of_black_holes_holds_for_every_mass():
    """Adding mass dM grows the edge so that dM = k dA / (8 pi), and the pull k is above zero."""
    # The mass of the hole.
    mass_ = unknown("M", above=0)
    grows = change(_area(mass_), [(mass_, 1)])
    return show(_pull(mass_) * grows / (8 * _pi) == 1) and show(_pull(mass_) > 0)


@theorem
def an_entropy_makes_a_black_hole_warm():
    """With entropy eta A, for any eta above zero, the hole has a temperature k / (8 pi eta) > 0.

    Temperature is how much energy it takes to add a unit of entropy: T = dM / dS.
    """
    # The mass of the hole, and how much entropy each unit of area of its edge holds.
    mass_, eta = unknown("M", above=0), unknown("eta", above=0)
    gained = eta * change(_area(mass_), [(mass_, 1)])
    warmth = 1 / gained
    return show(warmth == _pull(mass_) / (8 * _pi * eta)) and show(warmth > 0)


@theorem
def a_warm_hole_that_never_shines_breaks_the_second_law():
    """In a room colder than the hole, a hole that only takes in heat lowers the world's entropy.

    Heat Q leaves the room, which loses Q / T_room of entropy, and enters the hole, which gains
    only Q / T_hole. With T_room below T_hole the world loses entropy, so the hole must give out
    heat.
    """
    # The mass of the hole, its entropy per area, the heat it takes in, and the room's temperature.
    mass_, eta = unknown("M", above=0), unknown("eta", above=0)
    heat, room = unknown("Q", above=0), unknown("T_room", above=0)
    hole = _pull(mass_) / (8 * _pi * eta)
    with given(
        room < hole,
        example=[_pi == exact("22/7"), mass_ == 1, eta == 1, heat == 1, room == exact("1/1000")],
    ):
        return show(heat / hole - heat / room < 0)


# Prints:
#
#     a black hole of one sun: 61.7 billionths of a kelvin, not zero
@main
def take_its_temperature():
    """Print the temperature that Hawking found in 1974 for a black hole of one sun."""
    warmth = _holes.temperature(_solar) / quantity("1 K")
    billionths = float(warmth.value * 10**9)
    print(f"a black hole of one sun: {billionths:.1f} billionths of a kelvin, not zero")
