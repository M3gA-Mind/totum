"""What it costs to forget a bit, and what knowing one can pay for.

Erasing a bit of a memory in a heat bath at temperature T takes at least k T ln 2 of work on
average (Landauer): the rise in free energy from two equally likely states to one. A measurement
that learns I nats lets a cycle in one bath give out at most k T I on average (Sagawa and Ueda),
which is the second law when nothing is learned. Works here are in units of k T, as the
experiments give them, and the bounds are on means over many runs.
"""

from totum.numbers.units import as_quantity as _as_quantity

_canonical = use("canonical_ensemble")
_constants = use("constants")

# Where the measured numbers below come from.
use("sources")

_PLAIN = (0,) * 7


def landauer_work(temperature, bits=1):
    """The least work to erase this many bits of a memory at a temperature: bits k T ln 2. It is
    the rise in Helmholtz energy from two equal states to one, from the canonical ensemble."""
    zero = quantity("0 J")
    one, two = ([zero] * states for states in (1, 2))
    rise = _canonical.helmholtz(one, temperature) - _canonical.helmholtz(two, temperature)
    return bits * rise


def _plain(value):
    """Whether a value is a plain number, exact or measured."""
    number = _as_quantity(value)
    return number is not None and number.dimension == _PLAIN


def _at_least(work, bound):
    """Whether a work, with its errors, reaches up to a bound."""
    return (_as_quantity(work - bound)).most >= 0


def _work_and_bits(work, bits):
    """The work is a plain number, a multiple of k T, and the bits are not below zero."""
    return _plain(work) and _plain(bits) and bits >= 0


@law(
    when=_work_and_bits,
    source=(
        "Landauer, Irreversibility and heat generation in the computing process, IBM J. Res. "
        "Dev. 5, 183 (1961), doi:10.1147/rd.53.0183"
    ),
)
def erasing_costs_kt_ln2_a_bit(work, bits):
    """The mean work to erase some bits of a memory in contact with a bath at temperature T is at
    least k T ln 2 for each bit erased.

    Approximate: the work is a mean over many erasures, and a single one can cost less. The
    memory begins with each value equally likely and ends in one known value; a protocol that
    does not lose the bit (bits zero) can cost as little as nothing in the slow limit.
    """
    return _at_least(work, bits * log(2))


def _work_change_and_information(work, free_energy_change, information):
    """The work, the free energy change, and the information are plain numbers, multiples of k T
    and nats, and the information is not below zero."""
    return _plain(work) and _plain(free_energy_change) and _plain(information) and information >= 0


@law(
    when=_work_change_and_information,
    source=(
        "Sagawa and Ueda, Second law of thermodynamics with discrete quantum feedback control, "
        "Phys. Rev. Lett. 100, 080403 (2008), eq. 14, arXiv:0710.0956"
    ),
)
def information_pays_for_work(work, free_energy_change, information):
    """The mean work done on a system in one bath, measured and steered by what was learned, is at
    least its rise in free energy less k T times the mutual information the measurement gave.

    Approximate: it bounds the mean over many runs at one temperature; without a measurement it
    is the second law, and with an error-free one the information is the entropy of the outcomes.
    """
    return _at_least(work, free_energy_change - information)


# A colloidal bead in a feedback trap at room temperature (Jun, Gavrilov and Bechhoefer 2014,
# Table I): the mean work of slow cycles, extrapolated to an infinitely slow one, in units of k T.
# A cycle that erases one bit, and a control cycle with the same moves that keeps it.
_bead_erasing = measured("0.71(3)", "jun-2014")
_bead_keeping = measured("0.05(3)", "jun-2014")

# One electron in a box of two metal islands (Koski et al. 2014): measuring which island it is on
# gives one bit, and steering by it extracts on average 0.75 k T ln 2 a cycle. With no measurement
# half the cycles fail and the cycle costs 1.55 k T ln 2. No uncertainty is printed: one unit of
# the last digit.
_electron_with_bit = -measured("0.75(1)", "koski-2014") * log(2)
_electron_without = measured("1.55(1)", "koski-2014") * log(2)


@theorem
def erasing_a_bit_costs_its_free_energy():
    """k T ln 2 is the rise in free energy from two equal states to one: 2.87e-21 J at 300 K."""
    temperature = quantity("300 K")
    work = landauer_work(temperature)
    return agrees(work, _constants.boltzmann * temperature * log(2)) and quantity(
        "2.870e-21 J"
    ) < work < quantity("2.872e-21 J")


@theorem
def a_bead_erases_a_bit_at_landauers_price():
    """The erasing cycle approaches 0.71 k T, which agrees with ln 2 = 0.69; the cycle that keeps
    the bit approaches 0.05 k T, which would be too cheap to erase one. Fewer than no bits are
    refused."""
    law = erasing_costs_kt_ln2_a_bit
    return (
        law(_bead_erasing, 1)
        and agrees(_bead_erasing, log(2), within=exact("0.1"))
        and law(_bead_keeping, 0)
        and not law(_bead_keeping, 1)
        and not law.applies(_bead_erasing, -1)
    )


@theorem
def one_bit_of_information_pays_for_less_than_one_bit_of_work():
    """The electron cycle gives out 0.75 k T ln 2 for one bit of information, and could give out
    no more than k T ln 2; without the bit it costs work, as the second law says. Erasing is the
    case with no information and a rise of k T ln 2 in free energy."""
    law = information_pays_for_work
    bit = log(2)
    return (
        law(_electron_with_bit, 0, bit)
        and not law(_electron_with_bit, 0, 0)
        and law(_electron_without, 0, 0)
        and law(_bead_erasing, bit, 0)
        and not law.applies(0, 0, -1)
    )
