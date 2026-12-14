"""Claims that need a product of three or four given facts, shown without any help.

A proof is a list of parts that are not below zero. When the plain search fails, it multiplies the
given facts by each other, up to four at once, and offers each product as one more fact. Each
product comes with its own proof, made of the facts that it is the product of, so a written proof
needs nothing that a smaller one does not.
"""

# Six unknown numbers. A theorem about them must hold for every value they could
# take.
a, b, c, d, e, f = (unknown(name) for name in "abcdef")


@theorem
def a_cube_of_what_is_not_below_zero_is_not_below_zero():
    """From a >= b: (a - b)^3 >= 0. Without the products, it had to be shown in two steps."""
    # The proof multiplies the fact a - b >= 0 by itself three times.
    with given(a >= b):
        return show((a - b) ** 3 >= 0)


@theorem
def three_gaps_that_are_not_negative_have_a_product_that_is_not():
    """From a >= b, c >= d, e >= f: (a - b)(c - d)(e - f) >= 0, and above 0 if all are."""
    with given(a > b, c > d, e > f):
        return show((a - b) * (c - d) * (e - f) > 0)


@theorem
def a_gap_and_the_square_of_another():
    """From a >= b and c >= d: (a - b)^2 (c - d) >= 0."""
    with given(a >= b, c >= d):
        return show((a - b) ** 2 * (c - d) >= 0)


# Prints:
#
#     theorem 'a_cube_of_what_is_not_below_zero_is_not_below_zero': rests on assumptions
#         given: 'a - b >= 0'
@main
def say_what_the_first_one_rests_on():
    """Print what the first theorem rests on: only the fact given."""
    print(a_cube_of_what_is_not_below_zero_is_not_below_zero.evidence)
