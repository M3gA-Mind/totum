"""What a reaction uses up never runs out, nor does an epidemic, nor does a cup cool past the room.

By mass action, A + B -> C goes at a rate `k a b`. As `a` shrinks, so does the rate at which it
shrinks, so `a` comes nearer and nearer to zero and never reaches it. The same holds of those who
can still catch a disease, and of those who have it, and of how much warmer a cup is than the room
that it cools in. The theorems hold for every rate constant and every amount at the start that is
above zero.
"""

# How much of A, B and C there is, in moles per litre, and the rate constant
# `k`, which is above zero. None of them has a value: the theorems hold for all
# of them.
_a, _b, _c = unknown("a", "mol/L"), unknown("b", "mol/L"), unknown("c", "mol/L")
_k = unknown("k", "L/mol/s", above=0)

# By mass action, the reaction goes at `k a b`. Each pair below is an amount and
# its rate of change: A and B are used up at that rate, and C is made at it.
_flow = _k * _a * _b
_reaction = [(_a, -_flow), (_b, -_flow), (_c, _flow)]


@theorem
def no_reactant_of_a_reaction_runs_out():
    """While A + B -> C goes on, there is some A and some B left, and C does not go below zero.

    The change of `a` is `-k a b`, which is `a` times `-k b`. So `a` is what it was at the start,
    times e to the sum of `-k b` over the time so far, and that is above zero.
    """
    return lasts(_reaction, always=[_a > 0, _b > 0], never_falls=[_c >= 0])


@theorem
def no_part_of_an_epidemic_goes_below_zero():
    """In the SIR model, those who can catch it, who have it, and who are over it, stay above zero.

    `S` changes at `-beta S I`, and `I` at `beta S I - gamma I`: each is itself times a share.
    `R` gains `gamma I`, which is above zero while `I` is.
    """
    # The three groups, and how fast the disease spreads and how fast people get
    # over it.
    can, has, over = unknown("S"), unknown("I"), unknown("R")
    spread, heal = unknown("beta", above=0), unknown("gamma", above=0)
    rates = [(can, -spread * can * has), (has, spread * can * has - heal * has), (over, heal * has)]
    return lasts(rates, always=[can > 0, has > 0], never_falls=[over >= 0])


@theorem
def coffee_is_never_colder_than_the_room():
    """By Newton's law of cooling, a cup at `T` in a room at `room` cools at `-k (T - room)`.

    That is the gap times `-k`, so the gap closes more slowly as it shrinks, and never closes. No
    term of the change has `T - room` in it, so the search found the share `-k`.
    """
    # The temperature of the cup and of the room, in kelvin, and how fast the
    # cup cools.
    hot, room = unknown("T", "K"), unknown("room", "K")
    k = unknown("k", "s^-1", above=0)
    return lasts([(hot, -k * (hot - room))], always=[hot - room > 0])


# Prints:
#
#     A + B -> C, from 1 mol/L of each, with k = 1 L/mol/s:
#     after 1 s, a = 0.5 mol/L
#     after 3 s, a = 0.25 mol/L
#     after 99 s, a = 0.01 mol/L
@main
def follow_one_reaction():
    """With as much B as A, `a` changes at `-k a^2`, so it is `a0 / (1 + k a0 t)`: never zero."""
    # One mole per litre of each to start with, and k = 1 L/mol/s.
    molar = quantity("1 mol/L")
    first, k = molar, quantity("1 L/mol/s")
    print("A + B -> C, from 1 mol/L of each, with k = 1 L/mol/s:")
    for seconds in [1, 3, 99]:
        # The amount left halves by 1 s and quarters by 3 s, but never gets to
        # zero.
        left = first / (1 + k * first * quantity(f"{seconds} s"))
        print(f"after {seconds} s, a = {left / molar} mol/L")
