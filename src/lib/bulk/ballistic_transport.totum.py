"""Ballistic transport: conduction through a channel too short for an electron to collide in.

When a conductor is narrower and shorter than the distance between collisions, electrons cross it
as waves in a waveguide. Each mode of the guide at the Fermi energy carries a conductance 2 e^2 / h,
the conductance quantum, times the chance that an electron in it gets through (Landauer;
Beenakker and van Houten 1991, eq. 3.10a):

    G = (2 e^2 / h) (T_1 + T_2 + ... + T_N)

The 2 counts the two spins. A constriction whose modes are each fully open or fully shut conducts
in steps of 2 e^2 / h as it widens (van Wees et al. 1988; Wharam et al. 1988).
"""

# Other programs of the library, which this one builds on.
_constants = use("constants")
_e, _h = _constants.elementary_charge, _constants.planck

# Where the measured numbers below come from.
use("sources")

conductance_quantum = 2 * _e**2 / _h
"""The conductance of one fully open mode with two spins, 2 e^2 / h. It is exact in SI units."""


def _chances(transmissions):
    """Refuse anything but a list or tuple of one or more transmissions."""
    if not isinstance(transmissions, tuple | list) or not transmissions:
        raise ChemError("give the transmissions of the modes as a list of one or more numbers")
    return tuple(transmissions)


def conductance(transmissions):
    """The conductance of a channel whose modes get through with these chances."""
    return conductance_quantum * sum(_chances(transmissions), exact(0))


def _chances_from_zero_to_one(measured_conductance, transmissions):
    """The conductance is not below zero, and there is at least one mode, each with a chance of
    getting through from 0 to 1."""
    return (
        isinstance(transmissions, tuple | list)
        and len(transmissions) > 0
        and measured_conductance >= 0 * conductance_quantum
        and all(0 <= t <= 1 for t in transmissions)
    )


@law(
    when=_chances_from_zero_to_one,
    source=(
        "Landauer, IBM J. Res. Dev. 1, 223 (1957); Beenakker and van Houten, Quantum transport "
        "in semiconductor nanostructures, Solid State Phys. 44, 1 (1991), eq. 3.10a, "
        "arXiv:cond-mat/0412664"
    ),
)
def conductance_sums_the_modes(measured_conductance, transmissions):
    """The conductance of a channel agrees with 2 e^2 / h times the sum of the chances that an
    electron gets through each of its modes, `conductance`.

    Approximate: it holds for electrons that keep their phase across the channel, at a small
    voltage and a low temperature, and between two wide leads. Its errors are those of the
    measurements, as the formula itself is exact under those conditions.
    """
    return agrees(measured_conductance, conductance(transmissions))


# A one-atom contact of aluminium, broken in a vacuum at low temperature (Scheer et al. 1997,
# as shown by Agrait et al. 2003, Fig. 57). Its conductance was measured in the normal state.
# The chances of its three modes were fitted, each free, to its current against voltage in the
# superconducting state, which depends on each mode on its own, not only on their sum. The review
# gives no uncertainties: one unit of the last digit.
_aluminium_conductance = measured("0.807(1)", "agrait-2003") * conductance_quantum
_aluminium_modes = (
    measured("0.405(1)", "agrait-2003"),
    measured("0.202(1)", "agrait-2003"),
    measured("0.202(1)", "agrait-2003"),
)
# The best fit with a single mode, which leaves the curve's shape unexplained.
_aluminium_one_mode = (measured("0.652(1)", "agrait-2003"),)


@theorem
def one_open_mode_conducts_77_microsiemens():
    """2 e^2 / h is 77.48 microsiemens, so a fully open mode alone has 12.9 kilohms."""
    one = conductance([1])
    return quantity("77.480 uS") < one < quantity("77.481 uS") and quantity(
        "12906.4 ohm"
    ) < 1 / one < quantity("12906.5 ohm")


@theorem
def an_aluminium_atom_conducts_through_three_modes():
    """Three modes with chances 0.405, 0.202, and 0.202 add up to 0.809, and the contact
    conducts 0.807 times 2 e^2 / h. The best single mode, 0.652, falls short."""
    return conductance_sums_the_modes(
        _aluminium_conductance, _aluminium_modes
    ) and not conductance_sums_the_modes(_aluminium_conductance, _aluminium_one_mode)


@theorem
def a_widening_constriction_conducts_in_steps():
    """With one, two, and three modes fully open and the rest shut, the conductance is one, two,
    and three times 2 e^2 / h."""
    return all(
        conductance([1] * open_ + [0] * (4 - open_)) == open_ * conductance_quantum
        for open_ in (1, 2, 3)
    )


@theorem
def a_chance_outside_zero_to_one_is_refused():
    """A mode cannot pass more than all electrons, nor fewer than none."""
    law = conductance_sums_the_modes
    one = conductance_quantum
    return law.applies(one, [1]) and not (
        law.applies(one, [exact("1.2")]) or law.applies(one, [exact("-0.1")])
    )
