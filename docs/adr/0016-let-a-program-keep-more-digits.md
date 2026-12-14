# 16. Let a program keep more digits

- **Status:** Accepted
- **Date:** 2026-12-10

## Context

[ADR 7](0007-hold-inexact-numbers-as-balls.md) gives each inexact number 160 bits, about 48 digits. That is far
more than measurements need. It is too little where rounding errors grow: following three bodies
through close encounters loses digits with every one of them, and one such path needed 800 bits. A program
like that had to leave Totum's numbers and do its own arithmetic in whole numbers, with its own proof
that the bounds hold. [The audit of error bounds](../research/formal-science/error-bounds-audit.md) also found
comparisons that only rounding leaves open.

## Decision

- `with digits(n):` keeps `n` significant digits of every inexact number worked out in the block. `n` is from 48
  to 3000. The series in `functions.py` were argued up to 2^12 terms, and 3000 digits need fewer.
- It is a block and not a property of each number. A formula from the library then works with more digits
  without knowing it, and no number has to say which of two precisions wins.
- **No bound may rely on how long a ball is.** Adding two numbers of very different size used to drop the smaller,
  because no ball had over 161 bits. A longer one would have been dropped while it still mattered, and the
  bound would have been wrong without any error. The size is now looked at.
- `pi` is worked out to as many digits as are kept where it is used.
- **A program is always checked with 48 digits,** whoever uses it. Its result is shared, so it cannot
  depend on who came first.
- A body of `interacting_bodies` keeps the numbers it is given. They are rounded when it is followed, to as
  many digits as are kept then. Rounding in `body` made even the energy of an exact start inexact.

We decided against doubling the digits until a comparison is settled, as Arb's users do. It repeats the whole
calculation, hides how much that costs, and never ends if the two are equal.

## Consequences

- More digits never make a result more right, because rounding was already in the bound. They make the bound
  tighter, if rounding is what widens it. A bound from a measurement stays as wide as it was.
- A number made outside the block keeps its old bound. So does one that a library program remembers from an
  earlier call, or defines as a constant.
- `digits(100)` without `with` does nothing.
- The digits belong to the whole process. A second thread that changes them can leave the wrong number behind for
  the first. The bounds still hold, and nothing in Totum starts threads.
- A generator that pauses inside such a block leaves the digits changed for whoever asked it. The
  bounds still hold.
