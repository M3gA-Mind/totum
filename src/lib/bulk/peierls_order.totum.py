"""A cold square sheet of Ising spins is ordered: Peierls' count of the walls that undo it.

Take a sheet of spins of +1 or -1 whose edge is held at +1. For the spin at the middle to be -1,
there must be a closed wall, made of dual edges (the lines between neighbours), that goes round it
and has -1 inside. Turning every spin inside the wall over removes the wall, and takes away one
factor u = e^(-2J/kT) for each unit of its length L. So the chance of a given wall is at most
u^L (Peierls). The walls that go round the middle are closed paths that do not meet themselves.
Each has L at least 4 and even. There are at most L 3^(L-1) of them of length L: one of its vertical
edges crosses the line from the middle to the right, at one of at most L/2 places and going up or
down, and from there each of the other L - 1 steps has at most 3 ways to go. With r = 9 u^2, adding
up u^L times that over L = 4, 6, 8, ... gives

    chance(middle spin is -1) <= (2/3) r^2 (2 - r) / (1 - r)^2

and so the mean of the middle spin is at least 1 - 2 times that. It does not depend on the size of
the sheet, so it holds for the sheet that never ends.

What the code proves, and what it does not. The sum is proved for any number of terms, by induction
(`counted_geometric_sum`), and `certificates.py` checks the steps again. The walls of each length
are counted by going through them, for L up to 10, in `lattice_walls`, and held to L 3^(L-1). The
bound is held to every state of a 3 by 3 sheet with its edge at +1, and to Yang's order from
`lined_up_spins`, which it must stay under. The step "turning the spins inside a wall over takes
away u^L" and the bound on the count for every L are the argument above: the code does not prove
them. This program bounds the mean of the middle spin. For the mean product of two spins,
see `ising_low_temp_correlation` in `statistical_mechanics`. This bound applies up to u = 1/5
(kT about 1.24 J), and the sheet orders up to kT about 2.27 J.
"""

_ising = use("lined_up_spins")
_walls = use("lattice_walls")


def peierls_sum(u):
    """The most that the chance of a -1 in the middle can be: (2/3) r^2 (2 - r) / (1 - r)^2, with
    r = 9 u^2. It needs u above 0 and r below 1."""
    if not (u > 0 and 9 * u**2 < 1):
        raise ChemError(f"u = e^(-2J/kT) must be above 0 and below 1/3: it is {u}")
    r = 9 * u**2
    return exact(2) / 3 * r**2 * (2 - r) / (1 - r) ** 2


def order_floor(u):
    """The least that the mean of the middle spin can be: 1 minus twice the Peierls sum."""
    return 1 - 2 * peierls_sum(u)


def cold_enough(value, coupling, temperature):
    """The sheet is cold: u = e^(-2J/kT) is at most 1/5, so kT is at most 1.24 J."""
    if not (temperature > 0 * temperature and coupling > 0 * coupling):
        return False
    return _ising.bond_ratio(coupling, temperature) <= exact("1/5")


@law(
    when=cold_enough,
    source=(
        "Peierls, Math. Proc. Camb. Phil. Soc. 32, 477 (1936), doi:10.1017/S0305004100019174; "
        "Griffiths, Phys. Rev. 136, A437 (1964), doi:10.1103/PhysRev.136.A437"
    ),
)
def order_at_least_peierls_floor(value, coupling, temperature):
    """The mean of the middle spin of a square sheet, with its edge held at +1, is at least
    1 - (4/3) r^2 (2 - r) / (1 - r)^2, where r = 9 e^(-4J/kT).

    It is a lower bound by Peierls' count of walls, and not a value: it is 0.31 where u = 1/5.
    """
    return value >= order_floor(_ising.bond_ratio(coupling, temperature))


def _middle_is_down(u):
    """Go through the 512 states of a 3 by 3 sheet held at +1 at its edge: the chance that the
    middle spin is -1."""
    down, total = exact(0), exact(0)
    for state in range(512):
        spin = {(x, y): 1 - 2 * ((state >> (3 * y + x)) & 1) for x in range(3) for y in range(3)}
        # The edge is +1: a spin outside the 3 by 3 is 1.
        unlike = 0
        for x in range(-1, 4):
            for y in range(-1, 4):
                for dx, dy in ((1, 0), (0, 1)):
                    a, b = (x, y), (x + dx, y + dy)
                    inside = [p for p in (a, b) if 0 <= p[0] < 3 and 0 <= p[1] < 3]
                    if not inside:
                        continue
                    sa, sb = spin.get(a, 1), spin.get(b, 1)
                    unlike += sa != sb
        weight = u**unlike
        total += weight
        if spin[(1, 1)] == -1:
            down += weight
    return down / total


_r, _first = unknown("r"), unknown("first")


@theorem
def the_sum_of_walls_for_any_length_stays_under_the_closed_form():
    """(1 - r)^2 times the sum of (k + 1) r^k stays at most 1, after any number of terms.

    Peierls' sum is (2/3) times r times that sum, less (2/3) r, as 2k 3^(2k-1) u^(2k) is
    (2/3) k r^k for L = 2k, with r = 9 u^2. So it is at most (2/3) r^2 (2 - r) / (1 - r)^2. The
    checker proves the sum for every r from 0 up to 1, and every number of terms.
    """
    with given(_r >= 0, _r < 1, _first >= 0):
        return counted_geometric_sum(_r, 1)


_u = unknown("u")


@theorem
def the_floor_is_above_three_tenths_for_every_u_up_to_one_fifth():
    """With r = 9 u^2, 1 - (4/3) r^2 (2 - r) / (1 - r)^2 is at least 3/10 for u in (0, 1/5]."""
    with given(_u > 0, _u <= exact("1/5")):
        r = 9 * _u**2
        # Multiplied by 3 (1 - r)^2, which is above 0, so no division is left.
        return show(21 * (1 - r) ** 2 >= 40 * r**2 * (2 - r))


@theorem
def a_three_by_three_sheet_held_at_plus_never_passes_the_bound():
    """Going through all 512 states, the chance of -1 in the middle is under the sum, and the sum
    itself is at most (2/3) r^2 (2 - r) / (1 - r)^2, for u = 1/10, 1/6, and 1/5."""
    return all(
        _middle_is_down(u) <= peierls_sum(u) for u in (exact("1/10"), exact("1/6"), exact("1/5"))
    )


@theorem
def the_floor_stays_under_yangs_order_as_it_must():
    """Yang's exact order of the endless sheet is above the floor, at u = 1/20 to 1/5."""
    return all(
        _ising.magnetization(u) > order_floor(u)
        for u in (exact("1/20"), exact("1/10"), exact("1/6"), exact("1/5"))
    )


@theorem
def the_floor_is_a_law_for_the_cold_sheet_and_not_beyond():
    """Yang's order obeys it at 10 meV and 100 K. A value below the floor does not, and above
    kT = 1.24 J the law does not apply."""
    j, cold = quantity("10 meV"), quantity("100 K")
    order = _ising.magnetization(_ising.bond_ratio(j, cold))
    return (
        order_at_least_peierls_floor(order, j, cold)
        and not order_at_least_peierls_floor(exact("0.1"), j, cold)
        and not order_at_least_peierls_floor.applies(order, j, quantity("200 K"))
        and order_at_least_peierls_floor.applies(order, j, quantity("130 K"))
    )
