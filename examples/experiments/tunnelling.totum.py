"""Electrons crossing a gap that they do not have the energy to cross.

A scanning tunnelling microscope holds a sharp needle just above a metal. The current across
the gap changes so fast with distance that it can feel single atoms.
"""

from totum import *

electron = use("particles").electron
wells = use("wells")

# Electrons at the top of a typical metal need about 4.5 eV more to leave it. Model the gap
# as a flat barrier of that height above them.
height, energy = quantity("9 eV"), quantity("4.5 eV")


def current(gap):
    """The chance that an electron that reaches the gap turns up on the other side."""
    return wells.tunnelling_chance(energy, height, gap, electron.mass)


angstrom = quantity("0.1 nm")
atom_height = 2 * angstrom
needle = 5 * angstrom

# Scan the needle across a surface with two atoms lying on it.
surface = [0, 0, 1, 0, 0, 0, 1, 0, 0]
scan = [current(needle - bump * atom_height) for bump in surface]

over_atom = scan[2]
crossed = sample({"across": over_atom, "back": 1 - over_atom}, 10_000, seed=1).count("across")


@theorem
def an_angstrom_changes_the_current_almost_tenfold():
    """Better still, the drop is the same at each step, once the gap is wide."""
    drops = [current(n * angstrom) / current((n + 1) * angstrom) for n in (5, 6, 7)]
    return all(8 < drop < 9 for drop in drops)


@theorem
def atoms_stand_out():
    """Over an atom, the current is more than 50 times larger."""
    over = [c for c, bump in zip(scan, surface, strict=True) if bump]
    beside = [c for c, bump in zip(scan, surface, strict=True) if not bump]
    return all(high > 50 * low for high in over for low in beside)


@theorem
def a_ball_never_gets_through():
    """A gram, with the same share of the energy it needs, meets a wall 1 mm thick."""
    ball, step = quantity("1 g"), quantity("1 mm")
    top = quantity("1 uJ")
    doublings = sqrt(2 * ball * (top / 2)) / use("constants").reduced_planck * step
    return doublings > exact("1e20")


@theorem
def about_one_electron_in_170_crosses_above_an_atom():
    expected = 10_000 * over_atom
    return 55 < expected < 62 and abs(crossed - expected) < 4 * sqrt(expected)


# Prints:
#
#     49 of 10000 electrons crossed the gap above an atom
#     surface: __o___o__
#     current: 1 1 77 1 1 1 77 1 1
#
@main
def scan_a_surface():
    print(f"{crossed} of 10000 electrons crossed the gap above an atom")
    print("surface:", "".join("o" if bump else "_" for bump in surface))
    print("current:", " ".join(f"{float((c / scan[0]).value):.0f}" for c in scan))
