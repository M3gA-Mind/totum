"""Electrons that keep their spin as they tunnel: Julliere's magnetoresistance.

A magnetic tunnel junction is two ferromagnets with a thin insulator between them. Turning
one magnet round changes how well the junction conducts. In Julliere's model (1975) an electron
keeps its spin as it tunnels, and the chance of tunnelling is the same for every state, so each
spin carries a current in proportion to the states it leaves and the states it can enter. With N
and n the majority and minority densities of states of each magnet at the Fermi level,

    G parallel ∝ N₁ N₂ + n₁ n₂,    G antiparallel ∝ N₁ n₂ + n₁ N₂,

and with the spin polarization P = (N - n) / (N + n) of each magnet,

    TMR = (G parallel - G antiparallel) / G antiparallel = 2 P₁ P₂ / (1 - P₁ P₂).

The ratio (G parallel - G antiparallel) / G parallel = 2 P₁ P₂ / (1 + P₁ P₂) is also used.
Žutić, Fabian and Das Sarma, Rev. Mod. Phys. 76 (2004) 323, arXiv:cond-mat/0405528, give both
as equations (1) and (2) and the conductances after them. The model takes no account of bias,
temperature, spin flips in the barrier, or a barrier that favours some states, as crystalline
MgO does. Which polarization a measurement sees is itself in question, so P is taken as given.
"""

_FRACTION = type(exact(1))

_JULLIERE_SOURCE = (
    "Žutić, Fabian and Das Sarma, Spintronics: Fundamentals and applications, Rev. Mod. Phys. 76 "
    "(2004) 323, arXiv:cond-mat/0405528, equations (1) and (2), after Julliere, Phys. Lett. A 54 "
    "(1975) 225"
)


def _exact(value, what):
    """The value, if it is an exact plain number."""
    if isinstance(value, bool) or not isinstance(value, (int, _FRACTION)):
        raise ChemError(f"{what} must be an exact number such as exact('1/2'), not {value!r}")
    return value


def spin_polarization(majority, minority):
    """P = (N - n) / (N + n), from the majority and minority densities of states at the Fermi level.

    Both densities are in the same unit, which cancels, and neither may be below zero.
    """
    majority = _exact(majority, "the majority density of states")
    minority = _exact(minority, "the minority density of states")
    if majority < 0 or minority < 0:
        raise ChemError("a density of states cannot be below zero")
    if majority + minority == 0:
        raise ChemError("a magnet with no states at the Fermi level carries no current")
    return exact(majority - minority) / (majority + minority)


def julliere_tmr(first, second):
    """2 P₁ P₂ / (1 - P₁ P₂), the change in conductance over the antiparallel conductance.

    Each polarization is between -1 and 1. Two half-metals lined up against each other (P₁ P₂ = 1)
    are refused: the antiparallel junction then carries no current at all.
    """
    first, second = (
        _exact(first, "the first polarization"),
        _exact(second, "the second polarization"),
    )
    if not (-1 <= first <= 1 and -1 <= second <= 1):
        raise ChemError("a spin polarization lies between -1 and 1")
    if first * second == 1:
        raise ChemError(
            "two half-metals turned against each other carry no current: TMR is infinite"
        )
    return 2 * first * second / (1 - first * second)


def junction_magnetoresistance(first, second):
    """2 P₁ P₂ / (1 + P₁ P₂), the change in conductance over the parallel conductance."""
    first, second = (
        _exact(first, "the first polarization"),
        _exact(second, "the second polarization"),
    )
    if not (-1 <= first <= 1 and -1 <= second <= 1):
        raise ChemError("a spin polarization lies between -1 and 1")
    if first * second == -1:
        raise ChemError("two half-metals of opposite polarization carry no current when parallel")
    return 2 * first * second / (1 + first * second)


def _two_magnets_that_conduct(majority1, minority1, majority2, minority2):
    """No density of states is below zero, and current flows both parallel and antiparallel."""
    values = (majority1, minority1, majority2, minority2)
    return (
        all(not isinstance(v, bool) and isinstance(v, (int, _FRACTION)) for v in values)
        and all(v >= 0 for v in values)
        and majority1 * majority2 + minority1 * minority2 > 0
        and majority1 * minority2 + minority1 * majority2 > 0
    )


@law(when=_two_magnets_that_conduct, source=_JULLIERE_SOURCE)
def julliere(majority1, minority1, majority2, minority2):
    """Spin-conserving tunnelling gives TMR = 2 P₁ P₂ / (1 - P₁ P₂) and JMR = 2 P₁ P₂ / (1 + P₁ P₂).

    No density of states is below zero, and current flows both parallel and antiparallel. The
    two-current conductances N₁ N₂ + n₁ n₂ and N₁ n₂ + n₁ N₂ are worked out from the densities, and
    both ratios of them must equal the formulas in the polarizations. Refused: two half-metals
    (no minority states) turned against each other, which carry no current antiparallel.
    """
    parallel = majority1 * majority2 + minority1 * minority2
    antiparallel = majority1 * minority2 + minority1 * majority2
    first = spin_polarization(majority1, minority1)
    second = spin_polarization(majority2, minority2)
    return exact(parallel - antiparallel) / antiparallel == julliere_tmr(first, second) and (
        exact(parallel - antiparallel) / parallel == junction_magnetoresistance(first, second)
    )


@theorem
def two_magnets_with_half_their_spins_one_way_give_two_thirds():
    """P₁ = P₂ = 1/2 (three majority states to one minority) gives TMR = 2/3 and JMR = 2/5.

    The two-current sums give 10 parallel against 6 antiparallel: (10 - 6) / 6 = 2/3.
    """
    return (
        spin_polarization(3, 1) == exact("1/2")
        and julliere(3, 1, 3, 1)
        and julliere_tmr(exact("1/2"), exact("1/2")) == exact("2/3")
        and junction_magnetoresistance(exact("1/2"), exact("1/2")) == exact("2/5")
    )


@theorem
def opposite_polarizations_give_a_negative_magnetoresistance():
    """A magnet with more minority states at the Fermi level turns the sign of TMR round.

    The review names magnetite, with P below zero and TMR below zero. Here P₁ = 1/2 and
    P₂ = -1/3 give TMR = (-1/3) / (7/6) = -2/7. Two half-metals turned against each other are
    refused, since no current flows.
    """
    return (
        julliere(3, 1, 1, 2)
        and julliere_tmr(exact("1/2"), exact("-1/3")) == exact("-2/7")
        and julliere(1, 0, 3, 1)
        and not julliere.applies(1, 0, 1, 0)
    )
