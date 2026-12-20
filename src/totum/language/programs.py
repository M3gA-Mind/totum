"""Where a program starts: `@main`."""

from collections.abc import Callable
from dataclasses import dataclass
from inspect import signature

from totum.algebra.markov import (
    finite_state_projection_certificate as finite_state_projection_certificate,
)
from totum.errors import ChemError


@dataclass(frozen=True)
class Main:
    """Where a program starts when it is run, rather than used by another.

    `@main` gives one of these. It holds the function and its name and docstring, and is not
    called for you by anything but the `totum` command.
    """

    name: str
    statement: str
    start: Callable[[], object]


def main(start: Callable[[], object]) -> Main:
    """Mark the function that a program starts from. A program has at most one.

    `totum` calls it last, once everything else in the program has been checked and holds.
    It is not called when another program builds on this one with `use`:

        @main
        def weigh_water():
            print(describe(water))
    """
    if signature(start).parameters:
        raise ChemError(f"'{start.__name__}' is where the program starts, so it takes no arguments")
    return Main(start.__name__, (start.__doc__ or "").strip(), start)
