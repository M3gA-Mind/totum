"""A search for forces that make two bodies keep a rhythm, and what became of the guesses.

`invented_forces` describes the forces. A rhythm is a beat that paths near it are drawn to or pushed
from. A part of a force is a twist if a mirror would change it. The guesses say how many rhythms a
force can have for its parts. Random forces agreed with the first ones, and it took a climb to find
the forces here that break them. The story is told in `docs/research/invented-forces`.
"""

from totum import *

_invented = use("invented_forces")
_force = _invented.force

_steady = (-2, 1)
_two = _force(
    {"1": exact("-2.9799"), "u": exact("-4.01"), "uu": -1, "ww": 2},
    {"w": exact("-2.0301"), "uu": 1, "uw": 3},
)
# Leonov and Kuznetsov found four rhythms under this force: https://doi.org/10.1142/S0218127413300024
# Three of them go around u = 0 and w = 0, and fences show them here. The last goes around another
# steady pair, and no fence was found that fits around it. So that one is taken from the paper.
_four = _force(
    {"w": 1, "uu": 2, "uw": 1, "ww": -1},
    {"u": exact("-437.5"), "w": exact("0.003"), "uu": -10, "uw": exact("4.7"), "ww": exact("0.4")},
)
_FROM_A_PAPER = "a force with three shown here, and a fourth in a paper"
# Each force, with a steady pair, where fences around it go, and how many edges they have.
_fenced = {
    "a spring with drag": (_force({"1": -4, "u": -1}), (0, 2), ("1", "2"), 40),
    "a drag that turns around": (_invented.turning_drag, (0, 2), ("1", "2.5"), 200),
    "two parts": (
        _force(sideways={"w": -2, "uu": exact("3/2")}),
        (exact("-4/7"), exact("4/7")),
        ("0.25", "0.35"),
        100,
    ),
    "a neighbour of one_twist": (_two, (exact("-2.01"), 1), ("0.5", "1.5", "2.355"), 200),
    "three_rhythms": (_invented.three_rhythms, _steady, ("0.1", "0.4", "1.1", "2"), 200),
    _FROM_A_PAPER: (_four, (0, 0), ("0.7", "2.5", "6", "12"), 500),
}


def _numbers(one, rhythms):
    return {
        "parts": len(one.along) + len(one.sideways),
        "sideways": len(one.sideways),
        "twists": len(_invented.twists(one)),
        "rhythms": rhythms,
    }


@question(holds=["twists <= parts"], fails=["rhythms <= 0"])
def invented_forces():
    """How many rhythms can two bodies have, for the parts of the force between them?

    This counts the rhythms that fences show, with one from a paper and one from a theorem. There
    may be more.
    """
    cases = {}
    for name, (one, centre, starts, count) in _fenced.items():
        shown = _invented.rhythms_shown(one, centre, [exact(start) for start in starts], count)
        cases[name] = _numbers(one, shown + (name == _FROM_A_PAPER))
    # The rhythm of `three_beats` is a circle, as a theorem in the library shows.
    return cases | {"three_beats": _numbers(_invented.three_beats, 1)}


_SHAPES = [(much, more) for much in (1, 2, 3) for more in (0, 1)]


def guesses():
    """Every guess of one shape. They are written down before any is tried."""
    yield from (f"rhythms <= {most}" for most in range(1, 5))
    for number in ("parts", "sideways", "twists"):
        yield from (f"rhythms <= {much} * {number} + {more}" for much, more in _SHAPES)


tried = record(invented_forces, "inventing_forces.jsonl")


def tightest(number):
    """The guesses about this number that are left, without those that follow from another."""
    left = [
        shape
        for shape in _SHAPES
        if tried[f"rhythms <= {shape[0]} * {number} + {shape[1]}"].verdict.fate == "holds"
    ]
    for much, more in left:
        if not any((a, b) != (much, more) and a <= much and b <= more for a, b in left):
            yield tried[f"rhythms <= {much} * {number} + {more}"].verdict.claim


# Prints:
#
#     22 claims tried: 9 rejected, 0 undecided, 13 hold
#
#     Broken by:
#       rhythms <= 1: a neighbour of one_twist
#       rhythms <= 2: three_rhythms
#       rhythms <= 3: a force with three shown here, and a fourth in a paper
#       rhythms <= sideways: a drag that turns around
#       rhythms <= 2 * sideways: a drag that turns around
#       rhythms <= 3 * sideways: a drag that turns around
#       rhythms <= twists: a neighbour of one_twist
#       rhythms <= 1 + twists: three_rhythms
#       rhythms <= 2 * twists: three_rhythms
#
#     Left, and not proved:
#       rhythms <= 4, which others have guessed for a long time
#       rhythms <= parts
#       rhythms <= 1 + sideways
#       rhythms <= 1 + 2 * twists
#       rhythms <= 3 * twists
#
@main
def search_and_say_what_is_left():
    for guess in guesses():
        tried.try_claim(guess)
    tried.note(
        "rhythms <= 4", "known", where="a conjecture: https://doi.org/10.1142/S0218127413300024"
    )
    print(tried)
    print()
    print("Broken by:")
    for entry in tried:
        if entry.verdict.fate == "rejected":
            print(f"  {entry.verdict.claim}: {entry.verdict.case}")
    print()
    print("Left, and not proved:")
    print("  rhythms <= 4, which others have guessed for a long time")
    for number in ("parts", "sideways", "twists"):
        for claim in tightest(number):
            print(f"  {claim}")
