"""A small search for laws about flat carbon molecules, which keeps every guess and its fate.

Draw only the links between atoms, at most three for each, and `conjugation` gives the levels of
the electrons that the whole molecule shares. This program guesses laws about them, tries each on
every way to link up to 6 atoms, and on one graph with 14 that was chosen to be difficult. What
became of each guess is in `searching_graphs.jsonl`, beside this file.

Nothing that it finds is new, and it says so. It shows how to search without fooling yourself. The
search that went on from here is `counting_levels`.
"""

# `conjugation` gives the levels of the shared electrons for a drawing of links,
# and `flat_molecules` lists every such drawing up to a number of atoms.
_electrons = use("conjugation")
_flat = use("flat_molecules")

# Every drawing with up to this many atoms is a case.
_LARGEST = 6


def _numbers(count, links):
    """What the guesses may speak of. The unit of energy is one step from atom to atom."""
    levels = _electrons.levels_of(_electrons.linked(count, links))
    return {
        "atoms": count,
        "links": len(links),
        # An end is an atom with just one link.
        "ends": sum(sum(a in link for link in links) == 1 for a in range(count)),
        # How far all electrons lie below atoms on their own, with one electron for each atom.
        "energy": -_electrons.total_energy(levels, count),
        # How far the middle of the levels is from zero, where a lone electron would be.
        "middle": max(
            # Where the bounds of the two overlap, the one that reaches higher holds the maximum.
            (abs(levels[(count - 1) // 2]), abs(levels[count // 2])),
            key=lambda level: level.most,
        ),
    }


@question(
    # McClelland, https://doi.org/10.1063/1.1674889, proved this one in 1971.
    holds=["energy**2 <= 2 * atoms * links"],
    # Three atoms in a row have energy 2.83 and not 4.
    fails=["energy >= 2 * links"],
)
def shared_electrons():
    """How do the atoms and links of a flat molecule limit the energy of its shared electrons?"""
    cases = {
        " ".join(f"{a}-{b}" for a, b in links): _numbers(count, links)
        for count, links in _flat.skeletons(_LARGEST)
        if links
    }

    # One more case, with 14 atoms, chosen because it is difficult.
    cases["Heawood's graph"] = _numbers(*_flat.heawood)
    return cases


def guesses():
    """Every guess of a few simple shapes. They are written down before any is tried."""
    sizes = ("atoms", "links", "ends")

    # The first is McClelland's bound. The rest are straight lines in one size,
    # in halves.
    yield "energy**2 <= 2 * atoms * links"
    for a in range(1, 5):
        yield f"middle <= {a} / 2"
        for size in sizes:
            for b in range(-2, 3):
                yield f"energy <= {a} / 2 * {size} + {b}"
                yield f"energy >= {a} / 2 * {size} + {b}"


# Each guess, and what became of it, is kept in this file beside the program.
tried = record(shared_electrons, "searching_graphs.jsonl")


@theorem
def small_graphs_can_mislead():
    """The middle is at most 1 for every graph here but one, whose middle is the root of 2.

    That one is the only exception among all graphs, which took until 2025 to prove:
    https://arxiv.org/abs/2502.13139
    """
    # Every case but Heawood's graph has its middle at 1 or below, and the
    # search says so too.
    small = [case for case in shared_electrons.cases if case != "Heawood's graph"]
    verdict = shared_electrons.judge("middle <= 1")
    largest = shared_electrons.cases["Heawood's graph"]["middle"]
    return (
        all(shared_electrons.cases[case]["middle"] <= 1 for case in small)
        and verdict.case == "Heawood's graph"
        and agrees(largest, sqrt(2))
    )


def _is_tight(claim):
    """Whether the two sides are equal in some case, so that no smaller number would do."""
    return shared_electrons.judge(str(claim).replace("<=", "<")).fate == "rejected"


# Prints:
#
#     125 claims tried: 92 rejected, 0 undecided, 33 hold
#     10 to 12 of those hold when the numbers are dealt out at random
#
#     middle <= 1: by Heawood's graph, where middle = 1.414213562 ± 3.8e-10
#
#     These hold, and are exact for some molecule:
#       energy**2 <= 2 * atoms * links: holds in all 49 cases
#       2 + atoms <= 2 * energy: holds in all 49 cases
#       2 + links <= 2 * energy: holds in all 49 cases
#       2 + ends <= 2 * energy: holds in all 49 cases
#       energy <= 2 + links: holds in all 49 cases
#       ends <= energy: holds in all 49 cases
#       2 + energy <= 2 * atoms: holds in all 49 cases
#       energy <= 2 * links: holds in all 49 cases; known already, from Caporossi and others 1999, https://doi.org/10.1021/ci9801419
#
@main
def search_and_say_what_is_left():
    """Try every guess, and print what holds and what luck explains."""
    for guess in guesses():
        tried.try_claim(guess)
    tried.note(
        "energy <= 2 * links",
        "known",
        where="Caporossi and others 1999, https://doi.org/10.1021/ci9801419",
    )
    print(tried)

    # The guesses that held in every case.
    left = [entry for entry in tried if entry.verdict.fate == "holds"]

    # One shuffle is one draw of luck, so look at several.
    lucky = []
    for seed in range(10):
        by_chance = shared_electrons.shuffled(seed)
        lucky.append(sum(by_chance.judge(e.verdict.claim).fate == "holds" for e in left))
    print(f"{min(lucky)} to {max(lucky)} of those hold when the numbers are dealt out at random")
    print()
    print("middle <= 1:", tried["middle <= 1"].verdict.why)
    print()

    # A bound that some molecule meets exactly could not be made any tighter.
    print("These hold, and are exact for some molecule:")
    for entry in left:
        if _is_tight(entry.verdict.claim):
            print(f"  {entry}")
