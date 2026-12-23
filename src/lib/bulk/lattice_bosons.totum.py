"""Bosons on a lattice: when hopping wins, and when the on-site cost locks them in place.

Cold atoms in an optical lattice hop between wells at a rate t and pay U for every pair that shares
a well, which is the Bose-Hubbard model: H = -t sum(b_i^dag b_j + h.c.) + (U/2) sum n(n-1)
- mu sum n. Nothing in it is hard to write down and almost nothing in it can be solved, but one
question has an exact answer within mean-field theory: for which U, t and mu does the gas sit still
with a whole number of atoms in every well?

The answer is a set of lobes in the plane of mu/zt against U/zt, one for each filling. Inside a
lobe the gas is a Mott insulator, with a gap and no superfluid order; outside it the atoms spread
out and the order parameter is nonzero. The lobe for filling n reaches down to U/zt = 2n + 1 +
2 sqrt(n(n+1)), about 5.83 for one atom a well, and below that coupling no amount of tuning the
chemical potential will stop the hopping. The boundary itself is where the cost of a little
superfluid order vanishes, and that condition is a rational equation, so this program states it
exactly and never takes a square root.
"""

_INSULATOR = (
    "D. van Oosten, P. van der Straten and H. T. C. Stoof, Quantum phases in an optical lattice, "
    "Phys. Rev. A 63, 053601 (2001), arXiv:cond-mat/0011108, section III.B: the second-order "
    "coefficient a_2(g, U/zt, mu/zt), the lobe edges mu_pm, and the critical coupling "
    "U_c/zt = 2g + 1 + sqrt((2g+1)^2 - 1) ~ 5.83 for g = 1"
)
_MODEL = (
    "M. P. A. Fisher, P. B. Weichman, G. Grinstein and D. S. Fisher, Boson localization and the "
    "superfluid-insulator transition, Phys. Rev. B 40, 546 (1989), "
    "doi:10.1103/PhysRevB.40.546, the model and its lobes; for the cold-atom realisation, "
    "D. Jaksch, C. Bruder, J. I. Cirac, C. W. Gardiner and P. Zoller, Cold bosonic atoms in "
    "optical lattices, Phys. Rev. Lett. 81, 3108 (1998), doi:10.1103/PhysRevLett.81.3108"
)


def _plain(x):
    """A number with no unit: an int, an exact fraction, or a quantity of plain dimension. Both
    U/zt and mu/zt are ratios, so neither carries a unit, and a square root of one is a quantity.
    """
    if isinstance(x, bool):
        return False
    if isinstance(x, Quantity):
        return x.dimension == pi.dimension
    return isinstance(x, int | type(exact(1)))


def _whole_filling(filling):
    """A whole number of atoms a well, at least one."""
    return _plain(filling) and filling == int(filling) and int(filling) >= 1


def well_energy(coupling, chemical, filling):
    """U n(n - 1)/2 - mu n in units of zt: what one well costs with n atoms in it.

    The hopping does not appear: this is the part of the Bose-Hubbard energy that a single well
    carries, and the lobes are what is left of it once the hopping is added to first order.
    """
    return coupling * exact(filling) * (exact(filling) - 1) / 2 - chemical * exact(filling)


def order_parameter_weight(coupling, chemical, filling):
    """g/(mu - U(g - 1)) + (g + 1)/(U g - mu), the two terms of a_2 with the sign taken out.

    The second-order cost of a little superfluid order on a well holding g atoms is
    a_2 = 1 - this weight, so the weight is below 1 inside the lobe, above 1 outside it, and
    exactly 1 at the edge. Both of its denominators are above zero inside the lobe, which is what
    the range of the law below asks for, so the weight itself is above zero and the comparison with
    1 is a comparison of two positive numbers.
    """
    lower = chemical - coupling * (exact(filling) - 1)
    upper = coupling * exact(filling) - chemical
    return exact(filling) / lower + (exact(filling) + 1) / upper


def lobe_tip_coupling_check(coupling, filling):
    """U^2 - 2(2g + 1) U + 1, which vanishes exactly at the tip of lobe g.

    The tip is at U = 2g + 1 + 2 sqrt(g(g+1)), a number that is not exact, so the condition is
    written as the polynomial it is a root of. The other root, 2g + 1 - 2 sqrt(g(g+1)), is the
    reciprocal of the first and lies below 1, where the lobe picture does not hold.
    """
    return coupling**2 - 2 * (2 * exact(filling) + 1) * coupling + 1


def _a_well_with_a_coupling(coupling, filling):
    """The filling is a whole number of at least one atom a well and the coupling is above 1, which
    every lobe tip is.
    """
    return _plain(coupling) and _whole_filling(filling) and coupling > 1


@law(when=_a_well_with_a_coupling, source=_INSULATOR)
def a_mott_lobe_reaches_down_to_this_coupling(coupling, filling):
    """The Mott lobe of filling g closes at U/zt = 2g + 1 + 2 sqrt(g(g+1)), the root above 1 of
    U^2 - 2(2g + 1)U + 1.

    Below that coupling the lobe does not exist at all: whatever the chemical potential, the atoms
    hop and the gas is a superfluid. The number is mean-field and so too small - Monte Carlo puts
    the first transition nearer 29.3 in three dimensions - but it is exact within the theory that
    gives it, and it is the number the cold-atom experiments are set up against.

    A filling of no atoms is refused, there being no lobe to close, and so is a coupling at or
    below 1: the polynomial's other root is the reciprocal of the tip and means nothing here.
    """
    return agrees(coupling**2 + 1, 2 * (2 * exact(filling) + 1) * coupling)


def _a_point_inside_the_plane(coupling, chemical, filling):
    """The filling is whole and at least one, the coupling is above 1, and the chemical potential
    is strictly between the two energies at which a well would change its count, U(g-1) and U g.
    """
    if not (_plain(coupling) and _plain(chemical) and _whole_filling(filling)):
        return False
    return (
        coupling > 1
        and coupling * (exact(filling) - 1) < chemical
        and chemical < coupling * exact(filling)
    )


@law(when=_a_point_inside_the_plane, source=_INSULATOR)
def the_lobe_edge_is_where_order_costs_nothing(coupling, chemical, filling):
    """The edge of the Mott lobe of filling g is where a little superfluid order costs nothing:
    g/(U(g - 1) - mu) + (g + 1)/(mu - U g) + 1 = 0, with U and mu in units of zt.

    Written here as the weight g/(mu - U(g-1)) + (g+1)/(U g - mu) reaching 1, which is the same
    equation with both denominators turned the right way up. Solving it for mu gives the two
    edges, mu_pm = (U(2g - 1) - 1)/2 pm sqrt(U^2 - 2U(2g+1) + 1)/2, which meet at the tip.

    A chemical potential outside the range (U(g-1), U g) is refused: there the well would rather
    hold a different number of atoms, and this lobe's expansion is not the one to use.
    """
    return agrees(order_parameter_weight(coupling, chemical, filling), 1)


@theorem
def the_first_lobe_closes_at_five_point_eight_three():
    """The published tip of the first lobe, U/zt = 5.83, is a root of U^2 - 6U + 1, and the second
    and third lobes close at 9.90 and 13.93, each a root of its own polynomial.

    They climb by about 4 per atom a well: an extra atom in every well needs a sharply stronger
    interaction to be held there, because the hopping has more pairs to gain by.
    """
    first = 3 + 2 * sqrt(exact(2))
    second = 5 + 2 * sqrt(exact(6))
    third = 7 + 4 * sqrt(exact(3))
    return (
        agrees(lobe_tip_coupling_check(first, 1) + first, first)
        and a_mott_lobe_reaches_down_to_this_coupling(first, 1)
        and a_mott_lobe_reaches_down_to_this_coupling(second, 2)
        and a_mott_lobe_reaches_down_to_this_coupling(third, 3)
        and not a_mott_lobe_reaches_down_to_this_coupling(first, 2)
        and abs(first - exact("5.83")) < exact("0.01")
        and abs(second - exact("9.90")) < exact("0.01")
        and abs(third - exact("13.93")) < exact("0.01")
    )


@theorem
def the_two_edges_of_a_lobe_meet_at_its_tip_and_part_above_it():
    """At the tip of the first lobe the two edges coincide at mu/zt = (U - 1)/2 = 2.414, and both
    are roots of the same condition; at the stronger coupling U/zt = 10 they have parted to 1.298
    and 7.702, so the insulator then holds over a range of chemical potential more than six wide.

    That width is the Mott gap, and it is what an experiment measures: the lobe is a plateau of
    exactly one atom a well that survives a change in the chemical potential.
    """
    tip = 3 + 2 * sqrt(exact(2))
    meeting = (tip - 1) / 2
    spread = sqrt(exact(41)) / 2
    low, high = exact("9/2") - spread, exact("9/2") + spread
    return (
        agrees(order_parameter_weight(tip, meeting, 1), 1)
        and agrees(order_parameter_weight(exact(10), low, 1), 1)
        and agrees(order_parameter_weight(exact(10), high, 1), 1)
        and abs(meeting - exact("2.414")) < exact("0.001")
        and abs(low - exact("1.2984")) < exact("0.001")
        and abs(high - exact("7.7016")) < exact("0.001")
        and the_lobe_edge_is_where_order_costs_nothing(exact(10), low, 1)
        and the_lobe_edge_is_where_order_costs_nothing(exact(10), high, 1)
        and high - low > exact(6)
        and agrees((low + high) / 2, exact("9/2"))
    )


@theorem
def inside_the_lobe_order_costs_something_and_outside_it_pays():
    """Halfway up the first lobe at U/zt = 10, in the middle of the gap, a little superfluid order
    costs something: a_2 is above zero. Just outside the edges it is below zero, so the order grows
    and the gas is a superfluid, which is the lobe as a statement about a sign.
    """
    inside = 1 - order_parameter_weight(exact(10), exact("4.5"), 1)
    below = 1 - order_parameter_weight(exact(10), exact("1.2"), 1)
    above = 1 - order_parameter_weight(exact(10), exact("7.8"), 1)
    return inside > 0 and below < 0 and above < 0


@theorem
def one_well_pays_for_every_pair_it_holds():
    """A well holding n atoms pays U for each of the n(n-1)/2 pairs in it: nothing for one atom,
    one U for two, three for three and six for four. The chemical potential takes n mu back, so at
    mu = U(n - 1) the well is indifferent between n and n + 1 atoms, which is where a lobe ends.
    """
    coupling = exact(10)
    costs = [well_energy(coupling, 0, n) / coupling for n in (1, 2, 3, 4)]
    indifferent = well_energy(coupling, coupling, 1) == well_energy(coupling, coupling, 2)
    return costs == [exact(0), exact(1), exact(3), exact(6)] and indifferent


@theorem
def an_empty_well_and_a_chemical_potential_out_of_its_range_are_refused():
    """There is no lobe for no atoms a well, no tip at a coupling of 1 or below, and the expansion
    about a well of g atoms says nothing at a chemical potential that would empty or fill it.
    """
    tip = 3 + 2 * sqrt(exact(2))
    return (
        a_mott_lobe_reaches_down_to_this_coupling.applies(tip, 1)
        and not a_mott_lobe_reaches_down_to_this_coupling.applies(tip, 0)
        and not a_mott_lobe_reaches_down_to_this_coupling.applies(exact(1), 1)
        and not a_mott_lobe_reaches_down_to_this_coupling.applies(tip, exact("3/2"))
        and not a_mott_lobe_reaches_down_to_this_coupling.applies(quantity("1 m"), 1)
        and the_lobe_edge_is_where_order_costs_nothing.applies(exact(10), exact("4.5"), 1)
        and not the_lobe_edge_is_where_order_costs_nothing.applies(exact(10), exact("-1"), 1)
        and not the_lobe_edge_is_where_order_costs_nothing.applies(exact(10), exact(12), 1)
    )
