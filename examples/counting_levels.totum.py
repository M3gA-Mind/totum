"""A search for laws about how many levels a flat molecule can have, and what became of them.

`searching_graphs` guesses at energies. This program counts instead: levels above 1, between -1 and
1, and at zero. Counts are whole numbers, so every guess is decided and none is left open.

The guesses are tried on every way to link up to 6 atoms, and on six larger molecules that were
found by hunting for trouble. For seven that are left an AI wrote proofs, which no mathematician has
checked. They are the six laws of `flat_molecules`. Others held through a long hunt and have no
proof. The story is told in `docs/research/flat-molecules`.
"""

# The library's laws of flat molecules, in the model of Huckel: it counts their
# levels, and lists every small molecule to try a guess on.
_flat = use("flat_molecules")


def _numbers(count, links):
    """What the guesses may speak of."""
    # A level is the energy of a place that shared electrons can be. In steps
    # from atom to atom, a double bond has its levels at -1 and +1.
    return {
        "atoms": count,
        "links": len(links),
        "bonds": _flat.double_bonds(count, links),
        "high": _flat.high_levels(count, links),
        "low": _flat.low_levels(count, links),
        "weak": _flat.weak_levels(count, links),
        "zero": _flat.levels_at_zero(count, links),
    }


def _molecule(text):
    """Atoms and links from text such as "0-1 1-2"."""
    # The atoms are numbered from 0, so there is one more of them than the
    # largest number.
    links = [tuple(int(atom) for atom in link.split("-")) for link in text.split()]
    return max(max(link) for link in links) + 1, links


# Found by hunting among larger molecules. Heawood's graph broke a guess of `searching_graphs`, and
# each of the others breaks one here that all smaller ones obey.
_hunted = {
    "Heawood's graph": _flat.heawood,
    "a ring of seven": _flat.ring(7),
    "nine atoms": _molecule("0-6 0-7 1-6 2-7 3-7 4-8 5-8 6-8"),
    "ten atoms": _molecule("0-5 0-6 1-6 1-7 2-7 2-9 3-8 3-9 4-8 5-9"),
    # One of only three with 16 atoms that break `links <= zero + 3 * bonds + 1`. All 1,375,630
    # with 2 to 15 atoms obey it.
    "sixteen atoms": _molecule(
        "0-6 0-9 0-10 1-7 1-10 1-11 2-8 2-12 2-13 3-12 3-13 3-15 4-13 4-14 4-15 5-14 "
        "6-9 6-10 7-11 7-14 8-12 8-15 9-11"
    ),
    "22 atoms": _molecule(
        "0-7 0-12 0-14 1-8 1-13 1-16 2-9 2-14 2-15 3-10 3-16 3-17 4-11 4-19 4-21 5-18 "
        "5-19 5-20 6-19 6-20 6-21 7-12 7-14 8-13 8-16 9-15 9-18 10-17 10-18 11-20 11-21 "
        "12-15 13-17"
    ),
}


@question(
    # No atom can be in two double bonds.
    holds=["2 * bonds <= atoms"],
    # A ring of four has two levels at zero, although two double bonds leave no atom over.
    fails=["zero + 2 * bonds <= atoms"],
)
def counted_levels():
    """How do the links and double bonds of a flat molecule limit where its levels lie?"""
    # Every way to link up to 6 atoms, each named by its links, and then the
    # hunted molecules.
    cases = {}
    for count, links in _flat.skeletons(6):
        if links:  # an atom on its own is no molecule, and it breaks one law that is open
            cases[" ".join(f"{a}-{b}" for a, b in links)] = _numbers(count, links)
    return cases | {name: _numbers(*molecule) for name, molecule in _hunted.items()}


def guesses():
    """Every guess of a few simple shapes. They are written down before any is tried."""
    # 4 kinds of level, 4 constants, and 12 shapes: 4 * 4 * 12 = 192 guesses.
    for levels in ("high", "low", "weak", "zero"):
        for b in range(4):
            yield f"{levels} <= bonds + {b}"
            yield f"3 * {levels} <= atoms + 2 * bonds + {b}"
            yield f"links <= {levels} + 3 * bonds + {b}"
            for a in (1, 2, 3):
                for c in (0, 1, 2):
                    yield f"{a} * {levels} + {c} * bonds <= links + {b}"


# Each guess, and what became of it, is kept in a file beside this program.
# Opening it judges every guess in it again.
tried = record(counted_levels, "counting_levels.jsonl")

# These two were known for trees, which are molecules without rings.
_KNOWN_FOR_TREES = ("3 * zero <= links + 3", "2 * zero + bonds <= links + 2")

# Each of these follows from a law of `flat_molecules`, with its proof in `docs/research`.
_PROVED = (
    "3 * high <= links + 1",
    "weak + bonds <= links + 1",
    "2 * weak <= links + 2",
    "3 * zero <= links + 3",
    "2 * zero + bonds <= links + 2",
)

# These follow too, but only if a theorem of 2025 is right: https://arxiv.org/abs/2502.13139
_PROVED_FROM_A_THEOREM = ("high <= bonds", "low <= bonds")

# These held in every case and through the long hunt below, and nobody has a
# proof of them.
_OPEN = (
    "zero <= bonds + 1",
    "3 * weak <= atoms + 2 * bonds",
    "links <= 3 * bonds + high",
    "links <= 3 * bonds + low",
    "links <= 3 * bonds + weak",
)

# What the open ones survived.
_HUNT = (
    "every way to link 2 to 17 atoms, all molecules of 18, 20, and 22 atoms with three links each, "
    "all trees to 22 atoms, and 150 climbs toward a counterexample"
)


@theorem
def the_hunt_was_needed():
    """Each of these is true for every molecule with up to 6 atoms, and false for a larger one."""
    # Each guess, and the larger molecule that the question finds breaking it.
    broken_by = {
        "3 * low <= links + 1": "a ring of seven",
        "weak <= bonds + 1": "nine atoms",
        "low + 2 * bonds <= links + 3": "ten atoms",
        "links <= zero + 3 * bonds + 1": "sixteen atoms",
        "links <= zero + 3 * bonds + 2": "22 atoms",
    }
    return all(counted_levels.judge(claim).case == case for claim, case in broken_by.items())


# Prints:
#
#     192 claims tried: 92 rejected, 0 undecided, 100 hold
#
#     Broken only by a larger molecule:
#       3 * low <= 1 + links: a ring of seven
#       bonds + 2 * low <= 2 + links: ten atoms
#       2 * bonds + low <= 3 + links: ten atoms
#       weak <= 1 + bonds: nine atoms
#       links <= 3 * bonds + zero: sixteen atoms
#       links <= 1 + 3 * bonds + zero: sixteen atoms
#       links <= 2 + 3 * bonds + zero: 22 atoms
#
#     Proved by an AI, and not checked by a mathematician:
#       3 * high <= links + 1
#       weak + bonds <= links + 1
#       2 * weak <= links + 2
#       3 * zero <= links + 3
#       2 * zero + bonds <= links + 2
#
#     The same, and resting on the theorem of arXiv 2502.13139, which is taken as given:
#       high <= bonds
#       low <= bonds
#
#     Open:
#       zero <= bonds + 1
#       3 * weak <= atoms + 2 * bonds
#       links <= 3 * bonds + high
#       links <= 3 * bonds + low
#       links <= 3 * bonds + weak
#
@main
def search_and_say_what_is_left():
    """Tries every guess, notes what is known of those that hold, and prints
    what became of them.
    """
    for guess in guesses():
        tried.try_claim(guess)

    # Each proved law was searched for with two web search engines, and not
    # found there. Two of them were known already, but only for trees.
    for claim in _PROVED + _PROVED_FROM_A_THEOREM:
        where = "two web search engines"
        if claim in _KNOWN_FOR_TREES:
            where += ", except for trees: https://doi.org/10.1016/j.laa.2004.10.024"
        tried.note(claim, "not found", where=where, on="2026-12-10")
    for claim in _OPEN:
        tried.note(claim, "survived", attempt=_HUNT)

    # The tally, then the guesses that only a hunted molecule could break.
    print(tried)
    print()
    print("Broken only by a larger molecule:")
    for entry in tried:
        if entry.verdict.case in _hunted:
            print(f"  {entry.verdict.claim}: {entry.verdict.case}")
    print()

    # What became of those that held.
    print("Proved by an AI, and not checked by a mathematician:")
    for claim in _PROVED:
        print(f"  {claim}")
    print()
    print("The same, and resting on the theorem of arXiv 2502.13139, which is taken as given:")
    for claim in _PROVED_FROM_A_THEOREM:
        print(f"  {claim}")
    print()
    print("Open:")
    for claim in _OPEN:
        print(f"  {claim}")
