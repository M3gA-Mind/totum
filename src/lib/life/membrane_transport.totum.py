"""Bounds for a membrane gate and monotonicity of the constant-field voltage.

The gate equation is the one used for m, h and n by Hodgkin and Huxley (1952),
https://doi.org/10.1113/jphysiol.1952.sp004764. The voltage uses the monovalent
Goldman-Hodgkin-Katz equation, as reviewed by Alvarez and Latorre (2017),
https://pmc.ncbi.nlm.nih.gov/articles/PMC5688357/. Permeabilities are held fixed.
"""

_constants = use("constants")
_counting = use("counting")


def gate_rate(open_fraction, opening, closing):
    """The Hodgkin-Huxley gate rate for nonnegative opening and closing rates."""
    _counting.no_truth_values(open_fraction=open_fraction, opening=opening, closing=closing)
    return opening * (1 - open_fraction) - closing * open_fraction


def ghk_voltage(outside_cations, inside_cations, outside_anions, inside_anions, temperature):
    """Inside minus outside voltage in the monovalent constant-field model.

    Each concentration argument is already summed over its ion group with each
    concentration weighted by its permeability. Both sums inside the ratio and
    the absolute temperature are positive. Anions enter with their sides reversed.
    """
    _counting.no_truth_values(
        outside_cations=outside_cations,
        inside_cations=inside_cations,
        outside_anions=outside_anions,
        inside_anions=inside_anions,
        temperature=temperature,
    )
    numerator = outside_cations + inside_anions
    denominator = inside_cations + outside_anions
    return _constants.gas_constant * temperature / _constants.faraday * log(numerator / denominator)


@theorem
def gates_stay_between_zero_and_one():
    """A gate starting in [0, 1] stays there, even as its nonnegative rates change."""
    gate = unknown("gate", role="state", description="open fraction")
    weight = unknown("weight", role="state", description="positive integrating factor")
    opening = unknown("opening", "s^-1", role="state", description="opening rate")
    closing = unknown("closing", "s^-1", role="state", description="closing rate")
    opening_change = unknown("opening change", "s^-2", description="arbitrary opening rate change")
    closing_change = unknown("closing change", "s^-2", description="arbitrary closing rate change")
    zero_rate = quantity("0 s^-1")
    zero_change = quantity("0 s^-2")
    # Multiplying both the open and closed fractions by the same positive factor
    # leaves their signs unchanged. Their weighted derivatives are nonnegative.
    return lasts(
        [
            (gate, gate_rate(gate, opening, closing)),
            (weight, (opening + closing) * weight),
            (opening, opening_change),
            (closing, closing_change),
        ],
        always=[weight > 0],
        never_falls=[weight * gate >= 0, weight * (1 - gate) >= 0],
        throughout=[opening >= zero_rate, closing >= zero_rate],
        so=[gate >= 0, gate <= 1],
        example=[
            gate == 0,
            weight == 1,
            opening == zero_rate,
            closing == zero_rate,
            opening_change == zero_change,
            closing_change == zero_change,
        ],
    )


@theorem
def ghk_voltage_follows_the_weighted_concentrations():
    """A positive weighted increment raises voltage on the numerator side and lowers it
    on the denominator side, at fixed positive temperature. This includes any single
    ion with positive permeability, and reversing the side reverses its effect.
    """
    temperature = unknown("T", "K", role="parameter", description="absolute temperature")
    numerator = unknown("numerator", role="parameter", description="scaled numerator sum")
    denominator = unknown("denominator", role="parameter", description="scaled denominator sum")
    increment = unknown("increment", role="parameter", description="scaled weighted increment")
    with given(temperature > quantity("0 K"), numerator > 0, denominator > 0, increment > 0):
        voltage = ghk_voltage(numerator, denominator, 0, 0, temperature)
        return (
            show(ghk_voltage(numerator + increment, denominator, 0, 0, temperature) > voltage)
            and show(ghk_voltage(numerator, denominator, 0, increment, temperature) > voltage)
            and show(ghk_voltage(numerator, denominator + increment, 0, 0, temperature) < voltage)
            and show(ghk_voltage(numerator, denominator, increment, 0, temperature) < voltage)
        )


@theorem
def a_gate_at_each_boundary_moves_inward():
    """At a closed gate only opening contributes, and at an open gate only closing contributes."""
    opens, closes = quantity("2 s^-1"), quantity("3 s^-1")
    return gate_rate(0, opens, closes) == opens and gate_rate(1, opens, closes) == -closes
