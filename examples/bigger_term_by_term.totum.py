"""If each part of one side is larger than its part of the other, so is the whole.

The prover adds up facts that are given, each times a product of names, and tries up to four facts
multiplied. That does not find `(b + d)**3 * (f + d)**3 >= (a + c)**3 * (e + c)**3`, which a person
sees at once: each sum is larger, and none is below zero. Bigger term by term reads how the two
sides were written, shows each part by itself, and gives those parts to the proof. Each one is
shown as any claim is, and the second checker takes them as it takes a claim that `using`
shows first.
"""

# Six unknown numbers. Each theorem holds for every value they can take.
a, b, c, d, e, f = (unknown(name) for name in "abcdef")


@theorem
def a_product_of_cubed_sums_is_larger_when_each_sum_is():
    """Two sums, each cubed. Nothing is said of their order, only of their parts."""
    # Each part on the left is at least 0, and at most its part on the right.
    with given(a >= 0, a <= b, c >= 0, c <= d, e >= 0, e <= f):
        return show((a + c) ** 3 * (e + c) ** 3 <= (b + d) ** 3 * (f + d) ** 3)


@theorem
def a_quotient_is_larger_with_a_larger_top_and_smaller_bottom():
    """The parts of the bottom are above zero, so that nothing is divided by zero."""
    # The top grows from left to right, and the bottom shrinks.
    with given(a >= 0, a <= b, c > 0, c <= d, e > 0, e <= f):
        return show((a + 1) * (c + 1) / (f + 1) <= (b + 1) * (d + 1) / (e + 1))


# Prints:
#
#     theorem 'a_product_of_cubed_sums_is_larger_when_each_sum_is': rests on assumptions
#         given: 'a >= 0'
#         given: '- a + b >= 0'
#         given: 'c >= 0'
#         given: '- c + d >= 0'
#         given: 'e >= 0'
#         given: '- e + f >= 0'
#     theorem 'a_quotient_is_larger_with_a_larger_top_and_smaller_bottom': rests on assumptions
#         given: 'a >= 0'
#         given: '- a + b >= 0'
#         given: 'c > 0'
#         given: '- c + d >= 0'
#         given: 'e > 0'
#         given: '- e + f >= 0'
@main
def say_what_each_claim_rests_on():
    """Print the facts that each theorem was given, and so rests on."""
    print(a_product_of_cubed_sums_is_larger_when_each_sum_is.evidence)
    print(a_quotient_is_larger_with_a_larger_top_and_smaller_bottom.evidence)
