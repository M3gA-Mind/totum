"""While its energy is at most 0, a body with spin h is at least h^2 / (2 mu) away, by a lemma.

The lemma is `spin_and_energy_keep_a_distance` of `central_pulls`.

`central_pulls` keeps one lemma about numbers. Spin squared is at most `r^2` times speed squared,
which with an energy of at most `e` and a pull `mu / r` gives `l2 <= 2 e r^2 + 2 mu r`. Here the
energy is at most 0, so `l2 <= 2 mu r`: the distance is at least `l2 / (2 mu)`. That is a bound from
below, not a distance that the body reaches. It holds at one moment, for the numbers given.

Nothing here is measured. The spins and pulls in `@main` are made up to show the size of the bound.
"""

central = use("central_pulls")

# A body at distance r with speed squared s, spin squared l2, and a pull mu / r.
r, s = unknown("r", above=0), unknown("s")
l2, mu = unknown("l2", above=0), unknown("mu", above=0)


@theorem
def a_body_with_spin_and_no_spare_energy_is_at_least_so_far_away():
    """Given l2 <= r^2 s and s / 2 - mu / r <= 0, then l2 <= 2 mu r: r is at least l2 / (2 mu).

    It is about one moment, with those two things given there, and says nothing of how the body
    moves.
    """
    with given(l2 <= r**2 * s, s / 2 - mu / r <= 0):
        here = central.spin_and_energy_keep_a_distance.where(
            [
                (central.l2_spin, l2),
                (central.r_far, r),
                (central.s_fast, s),
                (central.mu_pull, mu),
                (central.e_top, 0),
            ]
        )
        return show(l2 <= 2 * mu * r, using=[here])


# Prints:
#
#     Pull mu = 2. While its energy is at most 0,
#     a body with spin h is at least h^2 / 4 away:
#     h = 1: 1/4
#     h = 2: 1
#     h = 3: 9/4
@main
def how_near_at_least():
    """The least distance for three spins, as exact numbers."""
    pull = exact(2)
    print(f"Pull mu = {pull}. While its energy is at most 0,")
    print("a body with spin h is at least h^2 / 4 away:")
    for h in (exact(1), exact(2), exact(3)):
        print(f"h = {h}: {h**2 / (2 * pull)}")
