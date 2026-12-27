---
description: Where the bounds on the chance of at least one event hold.
---
# Chance ranges

These laws bound the chance that at least one of several events happens. The [range catalog](../ranges.md) describes how Totum checks their ranges. A case outside a range is an error and not `False`. A chance of 3/2, for example, is refused and is not told that it fails the bound.

| Law | Program | Holds when |
| --- | --- | --- |
| `at_most_the_sum` | `probability` | There is at least one event, and every chance given lies between 0 and 1. |
| `at_most_the_expected_count` | `probability` | The chance lies between 0 and 1, and the expected count is not negative. |
| `ratio_of_level_gaps` | `random_matrices` | A Dyson index of 0, 1, 2 or 4 and a ratio of gaps that is a plain number not below zero. |
