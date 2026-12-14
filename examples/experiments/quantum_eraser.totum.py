"""Stripes that a marked path removes, and that sorting the photons by their partners brings back.

Photons were made in pairs. One of each pair went through two slits, with a plate in front of each
that shook its light in its own way. So the light told which slit it had passed, and the stripes
were gone. Then its partner, far away, was sent through a filter that cannot tell the two marks
apart. Among the photons whose partner passed, the stripes were back. It made no difference if the
partner was found later (Walborn, Terra Cunha, Padua, and Monken, Phys. Rev. A 65, 033818, 2002).

The paper shows its results as graphs, and gives no sizes of the stripes. So what is compared here
is what it says in words: stripes, or none, or stripes in the opposite places.
"""

# Library programs: how clear stripes are, and square roots of fractions.
decoherence = use("decoherence")
m = use("matrices")

# A photon is described by how much it shakes along two directions, a and b. A pair either shakes
# along a and b, or along b and a, and nothing says which.
half = m.root(1 / 2)
pair = {("a", "b"): half, ("b", "a"): half}

# The plates. One delays light along a by a quarter of a wave, and the other light along b.
delays = {1: {"a": turn(1 / 4), "b": turn(0)}, 2: {"a": turn(0), "b": turn(1 / 4)}}


def waves(place, plates, filter_):
    """The amplitudes to find the first photon at a place, for each way that it can shake there.

    `place` is counted in stripes. The partner shakes along the filter, at a share of a whole turn
    from a. The two directions that the first is measured in are a quarter turn apart.
    """
    # For each way the pair shakes: the partner passes the filter with its share
    # along `other`, and the first goes through either slit, the second `place`
    # turns behind, with its plate's delay. Amplitudes for the same direction of
    # the first photon add up; the two directions do not mix.
    found = {}
    for (one, other), size in pair.items():
        through = turn(filter_).re if other == "a" else turn(filter_).im
        for slit, way in ((1, turn(0)), (2, turn(place))):
            mark = delays[slit][one] if plates else turn(0)
            x = size * half * through * way * mark
            found[one] = found.get(one, turn(0) * 0) + x
    return found


def clicks(place, plates, *filters):
    """The chance at a place, given in stripes, with the partner behind any of these filters."""
    return sum(x.probability for f in filters for x in waves(place, plates, f).values())


# Eight places, evenly spread over one stripe.
everywhere = [exact(k) / 8 for k in range(8)]
both = (0, 1 / 4)  # Two filters at a right angle: a partner surely passes one of them.


def pattern(plates, *filters):
    """The clicks at eight places over one stripe."""
    return [clicks(place, plates, *filters) for place in everywhere]


def clearness(line):
    """How clear stripes are, from 0 to 1."""
    return decoherence.visibility(max(line), min(line))


@theorem
def two_slits_make_stripes():
    """Without plates, the darkest places are fully dark."""
    return clearness(pattern(False, *both)) == 1


@theorem
def a_mark_is_enough_to_remove_them():
    """Nobody has to look at the mark. The plates do not bend the light, or make it weaker."""
    marked = pattern(True, *both)
    return clearness(marked) == 0 and sum(marked) == sum(pattern(False, *both))


@theorem
def a_filter_on_the_partner_brings_them_back():
    """Along one axis of the plates it gives stripes, and along the other the opposite ones.

    Then the first photon is known to shake along a plate's axis, where a plate only delays it. So
    its light looks the same behind both slits, and the mark is gone.
    """
    one, other = (pattern(True, f) for f in both)
    return (
        clearness(one) == 1 == clearness(other)
        and abs(one.index(max(one)) - other.index(max(other))) == 4
    )


@theorem
def both_filters_together_have_no_stripes():
    """So nothing has changed for all photons taken together, whoever filters what far away."""
    one, other, marked = (pattern(True, *f) for f in (both[:1], both[1:], both))
    return [a + b for a, b in zip(one, other, strict=True)] == marked


@theorem
def a_filter_halfway_leaves_the_mark():
    """Then light from the two slits goes round in opposite ways, and tells them apart.

    In between, the stripes are as clear as |cos 2 f|, for a filter turned by f from an axis. For
    such pairs, equation 16 of the paper is 1/2 + [1/2 - sin^2 f] sin(delta), where delta counts the
    place. The bracket is cos(2 f) / 2, and stripes are as clear as twice that.
    """
    return clearness(pattern(True, 1 / 8)) == 0 and all(
        clearness(pattern(True, f)) == abs(turn(2 * f).re) for f in (1 / 24, 1 / 12, 1 / 6, 5 / 12)
    )


def partner_first(place, filter_):
    """The same chance in two steps: the partner is found, and only then does the first pass."""
    left = {"a": half * turn(filter_).im, "b": half * turn(filter_).re}  # What that leaves of it.

    # The chance that the partner passes, and the state that the first is left
    # in, made whole.
    chance = sum(x.probability for x in left.values())
    one = {kind: x / m.best_root(chance) for kind, x in left.items()}

    # That state then meets both slits and their plates.
    after = [
        (x * half * delays[1][kind] + x * half * turn(place) * delays[2][kind]).probability
        for kind, x in one.items()
    ]
    return chance * sum(after)


@theorem
def it_does_not_matter_which_photon_is_found_first():
    """Finding the partner first leaves the other in a state of its own, which then meets the slits.

    The chances are the same as for both at once. The paper moved the partner's detector further
    away, so that it was found later, and saw the same stripes.
    """
    return all(
        partner_first(place, f) == clicks(place, True, f)
        for place in everywhere
        for f in (*both, 1 / 8, 1 / 12)
    )


# Prints:
#
#     no plates                 #*:. .:*#*:. .:*#*:. .:*#*:. .:*#*:. .:*
#     plates mark the slit      ########################################
#     partner behind one filter :. .:*#*:. .:*#*:. .:*#*:. .:*#*:. .:*#*
#     partner behind the other  :*#*:. .:*#*:. .:*#*:. .:*#*:. .:*#*:. .
#
@main
def mark_and_erase():
    """Draw the stripes without plates, with them, and sorted by filter."""
    cases = (
        ("no plates", False, both),
        ("plates mark the slit", True, both),
        ("partner behind one filter", True, both[:1]),
        ("partner behind the other", True, both[1:]),
    )

    # Marks from dark to bright. Each line is scaled to its brightest place and
    # repeats 5 stripes.
    marks = " .:*#"
    for name, plates, filters in cases:
        line = pattern(plates, *filters)
        top = max(line)
        print(f"{name:26}" + "".join(marks[round(float(x / top) * 4)] for x in line) * 5)
