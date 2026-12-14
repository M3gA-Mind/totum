"""A sum of any number of terms, with a bound: a geometric sum, and the tail of a power series.

`geometric_sum` and `power_series_tail` write the steps and the claims of `repeats`, so each bound holds
after any number of terms, and the second checker takes it. Nothing here is a limit.

The tail is of `sum a_k x^k` with `|x| <= s` and `|a_k| <= C q^k`, where `q = 1 / rho`. After any number of
terms of the series, from term 0, what is added is at most `C / (1 - q s)`, if `q s < 1`.
"""

from chemlean import *

ratio, first = unknown("ratio"), unknown("first")
x, s, q, c, a = unknown("x"), unknown("s"), unknown("q"), unknown("C"), unknown("a")


@theorem
def a_geometric_sum_is_at_most_the_first_term_over_one_less_the_ratio():
    with given(ratio >= 0, ratio < 1, first >= 0):
        return geometric_sum(ratio, first)


@theorem
def the_terms_of_a_power_series_add_up_to_at_most_c_over_one_less_q_s():
    with given(s >= 0, q >= 0, q * s < 1, -s <= x, x <= s, c >= 0):
        return power_series_tail(x, s, q, c, a, example=[x == 0, s == 0, q == 0, c == 0, a == 0])


# Prints:
#
#     x = 1/2, a_k = 2^k: terms below C / (1 - q s) = 2 / (1 - 1) ... see the numbers
@main
def add_up_a_series():
    point, rho, bound = exact("1/2"), exact("4"), exact("3")
    shrink = 1 / rho
    total, power, coefficient_bound = exact("0"), exact("1"), bound
    for _ in range(12):
        total, power = total + coefficient_bound * power, point * power
        coefficient_bound = shrink * coefficient_bound
    print(f"after 12 terms: {total}, and never more than {bound / (1 - shrink * abs(point))}")
