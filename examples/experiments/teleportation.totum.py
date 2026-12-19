"""The first teleportation: how light shakes, moved from one photon to another (Innsbruck, 1997).

Photon 1 shakes in some way that nobody needs to know. Photons 2 and 3 are an entangled pair, which
surely shake in opposite ways. Photons 1 and 2 meet at a half-silvered mirror. If they leave on
different sides, they were opposite too. So photon 3, which never met photon 1, now shakes like it.

This follows the photons one by one through the mirror. Nothing is said about teleportation, only
that photons are bosons. The numbers are from Bouwmeester and others, Nature 390, 575 (1997), and
arXiv 1901.11004, which has the same text.
"""

# The laws this experiment rests on, each a program in the library.
source("bouwmeester-1997", "Bouwmeester and others, Nature 390, 575 (1997)", year=1997)

constants = use("constants")
light = use("quantum_light")
m = use("matrices")

# The root of 1/2, exact, so that the claims below can say `==`.
half = m.root(1 / 2)

# Ways to shake, as amplitudes along two directions, and the way that is opposite to each.
kinds = {
    "+45": ((half, half), (half, -half)),
    "-45": ((half, -half), (half, half)),
    # `turn(0)` is the amplitude 1, and times 0 it is an exact 0.
    "0": ((turn(0), turn(0) * 0), (turn(0) * 0, turn(0))),
    "90": ((turn(0) * 0, turn(0)), (turn(0), turn(0) * 0)),
    "circular": ((half, half * turn(1 / 4)), (half, half * turn(-1 / 4))),
}


def clicks(sent, sought, together):
    """The chance that both detectors behind the mirror click, and photon 3 is found as sought.

    Beams are numbered by side of the mirror (0 or 1), by direction (0 or 1), and by moment (0 or
    1). `together` says whether photons 1 and 2 arrive in the same moment. Photon 3 is kept apart,
    as the direction that photon 2 does not have. That is the pair: 01 less 10.
    """
    # Photon 2 arrives in moment 0, with photon 1, or in moment 1, too late to
    # meet it.
    moment = 0 if together else 1
    state = {}

    # Every way that photons 1 and 2 can shake. Photon 1 enters on side 0 and
    # photon 2 on side 1. Its amplitude: photon 1's for this way, times the
    # pair's, times photon 3's for `sought`.
    for first in (0, 1):
        for second in (0, 1):
            beams = [0] * 8
            beams[4 * 0 + 2 * first] += 1
            beams[4 * 1 + 2 * second + moment] += 1
            third = 1 - second
            size = sent[first] * half * (-1) ** second * sought[third].conjugate
            key = tuple(beams)
            state[key] = state.get(key, turn(0) * 0) + size

    # The mirror joins each beam on side 0 with the same beam on side 1.
    for kind in range(4):
        state = light.mirror(state, 1 / 2, kind, 4 + kind)

    # Both detectors click when one photon leaves on each side.
    return sum(x.probability for beams, x in state.items() if sum(beams[:4]) == 1 == sum(beams[4:]))


# The visibility of the dip in the clicks for the wrong direction: most less least, over most plus
# least. The paper does not define it, but says that it is "directly the degree of polarization" of
# photon 3. That is right less wrong, over right plus wrong. The two are the same if the clicks for
# the right direction stay as they are, as figure 3 of the paper has it, since far from the dip both
# directions click equally often. From the table, 68(1)% of the clicks had been subtracted, which
# came from other pairs.
# These are the measurements. What the photons do in `clicks` is the prediction.
source = "bouwmeester-1997"
table = {
    "+45": measured("0.63(2)", source),
    "-45": measured("0.64(2)", source),
    "0": measured("0.66(2)", source),
    "90": measured("0.61(2)", source),
    "circular": measured("0.57(2)", source),
}

# The same for +45 and 90 degrees, when a fourth photon had to click too. Nothing was subtracted.
clean = measured("0.70(3)", source)


@theorem
def the_third_photon_shakes_as_the_first_did():
    """For each of five ways to shake. The detectors for the opposite way never click.

    Both detectors at the mirror click in a quarter of cases, whatever was sent. In the others
    photon 3 is left in another state, and this experiment does not use them.
    """
    # Photon 3 sought as it was sent, and as the opposite, with photons 1 and 2
    # together.
    return all(
        clicks(sent, sent, True) == 1 / 4 and clicks(sent, opposite, True) == 0
        for sent, opposite in kinds.values()
    )


@theorem
def photons_that_miss_each_other_move_nothing():
    """If one comes later, both directions are found equally often, in a quarter of cases each.

    So when the delay is changed, the clicks fall to nothing for the wrong way, and stay for the
    right one. That is figure 3 of the paper.
    """
    return all(
        clicks(sent, sought, False) == 1 / 4
        for sent, other in kinds.values()
        for sought in (sent, other)
    )


@theorem
def the_moment_is_set_by_the_filters():
    """Photons of 788 nm in a band of 4 nm are about 520 fs long, and the laser pulse is 200 fs.

    So the clicks cannot tell which photon came from where. The rule is the square of the wavelength
    over the band and the speed of light. The exact number depends on the shape of the filter.
    """
    # The wavelength, the band, and the length of the pulse are from the paper.
    length = quantity("788 nm") ** 2 / quantity("4 nm") / constants.speed_of_light
    return abs(length / quantity("520 fs") - 1) < exact("0.01") and length > 2 * quantity("200 fs")


@theorem
def the_real_dips_were_not_complete():
    """All would be 1 if photons 1 and 2 could never be told apart, and none of them was.

    The pulse is not far shorter than the photons, so some could be. Where the rest was lost, the
    paper does not say.
    """
    # Each measured dip, against the 1 that photons which cannot be told apart
    # would give.
    return all(dip < 1 for dip in (*table.values(), clean))


def wrong_clicks(dip):
    """What is left of the clicks for the wrong way, next to those far from the dip."""
    return (1 - dip) / (1 + dip)


def right_share(dip):
    """How often photon 3 is found as sent, if the clicks for the right way stay as they are."""
    return 1 / (1 + wrong_clicks(dip))


@theorem
def a_dip_is_a_degree_of_polarization():
    """With this meaning of visibility, the share that is right is halfway from it to 1."""
    # Tried on dips from none to a full one, among them two of those measured.
    return all(right_share(v) == (1 + v) / 2 for v in (0, 1 / 4, exact("0.63"), exact("0.70"), 1))


def look_and_tell(axis):
    """How often the best one can do without a pair is right: look along an axis, and tell."""
    chances = []

    # Each of six ways to shake is sent, as often as any other.
    for name in ("+45", "-45", "0", "90", "circular", "other circular"):
        sent = kinds["circular"][1] if name == "other circular" else kinds[name][0]

        # The chance that the photon passes each of the two ways along the axis.
        seen = [
            sum((a.conjugate * b for a, b in zip(way, sent, strict=True)), turn(0) * 0).probability
            for way in kinds[axis]
        ]
        chances.append(sum(p * p for p in seen))  # It is seen so, and what is sent on is found so.
    return sum(chances) / len(chances)


@theorem
def it_beats_looking_and_telling():
    """Whoever looks at photon 1 and sends word is right in 2/3 of cases, and they were in 81%.

    The 81% rests on the table, from which 68% of the clicks had been subtracted. Without that there
    are only +45 and 90 degrees, and the share is 85%.

    It is the average over three pairs of opposite ways to shake, and it is the same for each of
    the axes tried here. That nothing at all does better is quoted (Massar and Popescu, Phys. Rev.
    Lett. 74, 1259, 1995). The opposite circular light was not tried, and is taken to be as good.
    """
    # The best that looking can do, along three axes. Then the measured share
    # that is right, from the five dips, with the circular one counted twice for
    # the opposite circular light.
    looks = [look_and_tell(axis) for axis in ("+45", "0", "circular")]
    found = right_share((sum(table.values()) + table["circular"]) / 6)
    return (
        looks == [2 / 3] * 3
        and found > 2 / 3
        and agrees(found, exact("0.81"))
        and agrees(right_share(clean), exact("0.85"))
    )


# Prints:
#
#     clicks for the wrong way, next to those when the photons miss each other
#       +45       ideal 0.00   measured 0.23
#       -45       ideal 0.00   measured 0.22
#       0         ideal 0.00   measured 0.20
#       90        ideal 0.00   measured 0.24
#       circular  ideal 0.00   measured 0.27
#     without a pair, right in 67%
#     teleported, right in     85%
#
@main
def move_a_photon():
    """Print the wrong clicks, predicted and measured, and the shares right."""
    print("clicks for the wrong way, next to those when the photons miss each other")
    for name, dip in table.items():
        sent, opposite = kinds[name]

        # The prediction: the clicks for the wrong way, over those when the
        # photons miss each other.
        ideal = clicks(sent, opposite, True) / clicks(sent, opposite, False)
        print(
            f"  {name:9} ideal {float(ideal):.2f}   measured {float(wrong_clicks(dip).value):.2f}"
        )
    print(f"without a pair, right in {float(look_and_tell('0')):.0%}")
    print(f"teleported, right in     {float(right_share(clean).value):.0%}")
