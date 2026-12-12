"""If each part of one side is larger than its part of the other, so is the whole.

The prover adds up facts that are given, each times a product of names. That does not find
`(b + d) * (d + f) * (f + b) >= (a + c) * (c + e) * (e + a)`, which a person sees at once: each sum is
larger, and none is below zero. Bigger term by term reads how the two sides were written, shows each
part by itself, and gives those parts to the proof. Each one is shown as any claim is, and the
second checker takes them as it takes a claim that `using` shows first.
"""

from chemlean import *

a, b, c, d, e, f = (unknown(name) for name in "abcdef")


@theorem
def a_product_of_sums_is_larger_when_each_sum_is():
    """Three sums at once. Nothing is said of the order of the sums, only of their parts."""
    with given(a >= 0, a <= b, c >= 0, c <= d, e >= 0, e <= f):
        return show((a + c) * (c + e) * (e + a) <= (b + d) * (d + f) * (f + b))


@theorem
def a_power_of_a_sum_is_larger_when_the_sum_is():
    """A square of a sum, times another sum."""
    with given(a >= 0, a <= b, c >= 0, c <= d, e >= 0, e <= f):
        return show((a + c) ** 2 * (c + e) <= (b + d) ** 2 * (d + f))


@theorem
def a_quotient_is_larger_when_its_top_is_and_its_bottom_is_smaller():
    """The parts of the bottom are above zero, so that nothing is divided by zero."""
    with given(a >= 0, a <= b, c > 0, c <= d, e > 0, e <= f):
        return show((a + 1) * (c + 1) / (f + 1) <= (b + 1) * (d + 1) / (e + 1))


# Prints:
#
#     theorem 'a_product_of_sums_is_larger_when_each_sum_is': rests on assumptions
#         given: 'a >= 0'
#         given: '- a + b >= 0'
#         given: 'c >= 0'
#         given: '- c + d >= 0'
#         given: 'e >= 0'
#         given: '- e + f >= 0'
#     theorem 'a_power_of_a_sum_is_larger_when_the_sum_is': rests on assumptions
#         given: 'a >= 0'
#         given: '- a + b >= 0'
#         given: 'c >= 0'
#         given: '- c + d >= 0'
#         given: 'e >= 0'
#         given: '- e + f >= 0'
#     theorem 'a_quotient_is_larger_when_its_top_is_and_its_bottom_is_smaller': rests on assumptions
#         given: 'a >= 0'
#         given: '- a + b >= 0'
#         given: 'c > 0'
#         given: '- c + d >= 0'
#         given: 'e > 0'
#         given: '- e + f >= 0'
@main
def say_what_each_claim_rests_on():
    print(a_product_of_sums_is_larger_when_each_sum_is.evidence)
    print(a_power_of_a_sum_is_larger_when_the_sum_is.evidence)
    print(a_quotient_is_larger_when_its_top_is_and_its_bottom_is_smaller.evidence)
