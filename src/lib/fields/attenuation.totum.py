"""Light through something that takes it in, one thin slab after another.

Each slab of a medium removes the same share of the light that reaches it. That one rule gives
everything here: the light left falls as e to the minus the optical depth, depths of slabs add,
and a lamp that is dimmed by a depth is fainter by 5 / ln(100) magnitudes for each unit of it. The
same few lines hold for dust between stars, a dye in a flask, or X-rays in lead, so other programs
use them and do not write them again.

Left out: light that is scattered back into the beam, and a medium that changes with depth in a way
that depends on the light itself (a strong laser that bleaches what it crosses). The optical depth
is then not a number that adds up.
"""

# A magnitude is 2.5 log10 of a ratio of light, so 5 / ln(100) of them is one unit of depth.

_counting = use("counting")


def optical_depth(per_volume, area, distance):
    """How many e-folds the light falls: things per volume, their area each, and the length.

    `per_volume * distance` is a column, the number of things per area along the way.
    """
    _counting.no_truth_values(per_volume=per_volume, area=area, distance=distance)
    depth = per_volume * area * distance
    if not depth >= 0:
        raise ChemError(f"a medium cannot make light grow, so its depth is not below zero: {depth}")
    return depth


def column_depth(column, area):
    """The optical depth of a column (things per area along the path), each with this area."""
    return optical_depth(column, area, 1)


def share_left(depth):
    """The share of light that is still on its way after this optical depth (Beer and Lambert)."""
    if not depth >= 0:
        raise ChemError(f"a medium cannot make light grow, so its depth is not below zero: {depth}")
    return exp(-depth)


def depth_of_share(share):
    """The optical depth that leaves this share of the light, above 0 and at most 1."""
    if not 0 < share <= 1:
        raise ChemError(f"a share of light is above 0 and at most 1: it is {share}")
    return -log(share)


def magnitudes_lost(depth):
    """How many magnitudes fainter a lamp looks behind this optical depth: 5 depth / ln(100)."""
    if not depth >= 0:
        raise ChemError(f"a medium cannot make light grow, so its depth is not below zero: {depth}")
    return 5 * depth / log(exact(100))


def depth_of_magnitudes(magnitudes):
    """The optical depth that makes a lamp this many magnitudes fainter."""
    _counting.no_truth_values(magnitudes=magnitudes)
    if not magnitudes >= 0:
        raise ChemError(
            f"a medium cannot make a lamp brighter, so it loses no less than 0: {magnitudes}"
        )
    return magnitudes * log(exact(100)) / 5


@theorem
def depths_of_slabs_add_and_so_do_their_magnitudes():
    """Two slabs leave the product of their shares, and lose the sum of their magnitudes, whatever
    their depths.

    A share is e to the minus a depth, so e^-(a+b) is e^-a times e^-b. The magnitudes are
    5 / ln(100) times the depth, which is linear, so they add. The log of 100 is kept as a name with
    no digits, and the claim holds for every depth above zero.
    """
    a, b = unknown("a", above=0), unknown("b", above=0)
    both = a + b
    return (
        show(exp(-both) == exp(-a) * exp(-b))
        and show(5 * both / exact_log(100) == 5 * a / exact_log(100) + 5 * b / exact_log(100))
        and show(exp(-a) < 1)
        and show(exp(-a) > 0)
    )


@theorem
def a_thin_slab_removes_the_same_share_at_any_depth():
    """The rate at which the light falls is minus the light itself, at every depth.

    This is the rule that the formula comes from: if the light left is f(t) = e^-t, then df/dt is
    -f, so the share removed by the next slab does not depend on how much has gone before.
    """
    t = unknown("t", above=0)
    return show(change(exp(-t), [(t, 1)]) == -exp(-t))


@theorem
def a_deeper_medium_always_leaves_less_light():
    """For any two depths, the larger leaves a smaller share and loses more magnitudes."""
    a, b = unknown("a", above=0), unknown("b", above=0)
    with given(a > b):
        return show(exp(-a) < exp(-b)) and show(5 * a / exact_log(100) > 5 * b / exact_log(100))


@theorem
def a_hundredfold_dimming_is_five_magnitudes_and_a_depth_of_4_6():
    """Five magnitudes are a factor of 100 by the definition of magnitudes, and ln(100) = 4.605."""
    depth = depth_of_share(exact("1/100"))
    return (
        abs(magnitudes_lost(depth) - 5) < exact("1e-12")
        and abs(depth - exact("4.605170186")) < exact("1e-9")
        and abs(share_left(depth_of_magnitudes(exact(5))) - exact("0.01")) < exact("1e-12")
    )


@theorem
def a_medium_cannot_make_light_grow():
    """A depth below zero is refused, and so is a share above 1."""

    def refused(call):
        try:
            call()
        except ChemError:
            return True
        return False

    return (
        refused(lambda: share_left(exact(-1)))
        and refused(lambda: magnitudes_lost(exact(-1)))
        and refused(lambda: depth_of_share(exact(2)))
        and refused(lambda: depth_of_magnitudes(exact(-1)))
    )
