"""Compare ideal parallel-flow and counterflow heat exchange for two generic streams.

The streams have equal constant heat-capacity rates, constant conductance, and no heat loss to
their surroundings. The exact profiles have a positive hot-to-cold temperature gap at every point.
Counterflow effectiveness follows the sourced equal-rate exchanger law; parallel-flow
effectiveness is below one half. The sample uses NTU = 2 and exact rational inlet normalization.
This is the heat-transfer analogue of the [balanced exchanger problem](https://api.problemsoflife.xyz/api/catalog/gills-run-water-against-blood/problem.totum.py).
"""

exchange = use("stream_exchange")

ntu = unknown(
    "number of transfer units",
    above=0,
    role="parameter",
    description="conductance times exchanger length divided by one stream's heat-capacity rate",
)
position = unknown(
    "position",
    between=(0, 1),
    role="parameter",
    description="fraction of exchanger length measured in the direction of the receiving stream",
)
counterflow = unknown(
    "counterflow effectiveness",
    role="derived",
    description="share of the inlet temperature difference transferred in counterflow",
    definition=exchange.counterflow_fraction(ntu),
)
counterflow_hot = unknown(
    "counterflow hot temperature",
    role="derived",
    description="hot stream temperature, scaled to a unit inlet gap",
    definition=1 - counterflow * (1 - position),
)
counterflow_cold = unknown(
    "counterflow cold temperature",
    role="derived",
    description="receiving stream temperature at this position in counterflow",
    definition=counterflow * position,
)
parallel_gap = unknown(
    "parallel flow temperature gap",
    role="derived",
    description="hot minus cold temperature at this position in parallel flow",
    definition=exp(-2 * ntu * position),
)
parallel_hot = unknown(
    "parallel flow hot temperature",
    role="derived",
    description="hot stream temperature at this position in parallel flow",
    definition=(1 + parallel_gap) / 2,
)
parallel_cold = unknown(
    "parallel flow cold temperature",
    role="derived",
    description="receiving stream temperature at this position in parallel flow",
    definition=(1 - parallel_gap) / 2,
)
outlet = [ntu == 2, position == 1]


@theorem
def the_counterflow_balance_holds_at_every_position():
    """The fraction transferred by this position follows from the constant counterflow gap."""
    return show(counterflow_cold * (1 + ntu * position) == ntu * position * counterflow_hot)


@theorem
def parallel_flow_never_transfers_half_the_inlet_gap():
    """At each position along the exchanger the receiving stream remains below one half."""
    return show(parallel_cold < exact("1/2"))


@theorem
def counterflow_preserves_the_temperature_order():
    """The counterflow streams keep their positive temperature gap along the exchanger."""
    return show(counterflow_hot > counterflow_cold)


@theorem
def parallel_flow_preserves_the_temperature_order():
    """The modeled parallel-flow gap remains positive along the exchanger."""
    return show(parallel_hot > parallel_cold)


@theorem(example=outlet)
def the_counterflow_outlet_receives_two_thirds():
    """The exact sample with two transfer units exceeds the parallel-flow bound."""
    with given(ntu == 2, position == 1, example=outlet):
        return show(counterflow_cold == exact("2/3"))


# Prints:
#
#     Two generic streams enter with a normalized temperature gap of 1 and NTU = 2.
#     Parallel flow transfers less than 1/2 of the inlet gap.
#     Counterflow transfers exactly 2/3 of the inlet gap.
#     The model has equal heat-capacity rates, constant conductance, and no outside heat loss.
@main
def compare_two_ideal_streams():
    """Evaluate one exact rational exchanger case after the all-positive-NTU claims are checked."""
    number = exact(2)
    amount = exchange.counterflow_fraction(number)
    print("Two generic streams enter with a normalized temperature gap of 1 and NTU = 2.")
    print("Parallel flow transfers less than 1/2 of the inlet gap.")
    print(f"Counterflow transfers exactly {amount} of the inlet gap.")
    print(
        "The model has equal heat-capacity rates, constant conductance, and no outside heat loss."
    )
