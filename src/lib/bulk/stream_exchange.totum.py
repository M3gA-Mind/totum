"""Effectiveness of ideal parallel-flow and counterflow heat exchangers.

The two streams have equal, constant heat-capacity rates, a constant overall conductance per
length, no heat loss to the surroundings, and enter at fixed temperatures. The number of transfer
units is conductance times length divided by a stream's heat-capacity rate. In this equal-rate
case, the counterflow effectiveness is NTU / (1 + NTU); the parallel-flow effectiveness is
(1 - exp(-2 NTU)) / 2. These results are for the ideal exchanger model.
"""


def counterflow_fraction(ntu):
    """Ideal counterflow effectiveness for equal heat-capacity rates and positive NTU."""
    return ntu / (1 + ntu)


def _positive_ntu(ntu, effectiveness):
    """The exchanger has positive length and conductance, so its NTU is positive."""
    return ntu > 0


@law(
    when=_positive_ntu,
    over=(unknown("NTU"), unknown("effectiveness")),
    source=(
        "Lienhard and Lienhard, A Heat Transfer Textbook, 6th ed., §3.3, eq. (3.21), "
        "equal-capacity limit"
    ),
)
def counterflow_effectiveness(ntu, effectiveness):
    """For equal heat-capacity rates, counterflow effectiveness is NTU / (1 + NTU)."""
    return effectiveness * (1 + ntu) == ntu


@theorem
def two_transfer_units_give_two_thirds_in_counterflow():
    """Check a valid instance and refuse the zero-length boundary of the range."""
    return (
        counterflow_effectiveness(2, exact("2/3"))
        and counterflow_fraction(exact(2)) == exact("2/3")
        and not counterflow_effectiveness.applies(0, 0)
    )
