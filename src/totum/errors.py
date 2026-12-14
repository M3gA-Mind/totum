"""The errors a program can raise."""


class ChemError(Exception):
    """Something chemically or notationally wrong in a program.

    Totum raises it for any input it cannot read or must refuse: a float, an unknown unit, an
    unbalanced reaction, a case outside a law's range. Its message says what to change. The
    `totum` command reports it as `file:line: error: message`. Catch it to test that a refusal
    happens; it is the base of `TheoremError`.
    """


class TheoremError(ChemError):
    """A theorem that does not hold: it returned `False`, or something other than a bool.

    `@theorem` raises it on the spot, and the `totum` command reports it with the line.
    """


class UnstatedError(ChemError):
    """Two molecules may be the same, but only one drawing says which way round its atoms are."""
