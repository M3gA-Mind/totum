"""The errors a program can raise."""


class ChemError(Exception):
    """Something chemically or notationally wrong in a program."""


class TheoremError(ChemError):
    """A theorem that does not hold."""


class UnstatedError(ChemError):
    """Two molecules may be the same, but only one drawing says which way round its atoms are."""
