"""Exact decimal printing of numbers and their error bounds, without going through floats."""

from fractions import Fraction


def _number(value: Fraction, error: Fraction) -> str:
    """Print a number to ten digits. A printed error also covers the digits left out."""
    text, shown = _digits(value, 10, up=False)
    if not error:
        return text
    error += abs(value - shown)
    return f"{text} ± {printed(error, 2, up=True)}"


def printed(value: Fraction, digits: int, *, up: bool = False) -> str:
    """Print a number to `digits` significant digits, like `f"{x:.{digits}g}"`, but exactly.

    A `float` runs out below about 1e-308 and above about 1e308, where it would print 0 or
    raise `OverflowError`, and it rounds before it prints. This works on the fraction itself, so
    it prints any size. It rounds to the nearest digit, and halves to the even one, or with
    `up` always away from zero, which is how a bound is printed so that it is never too small.
    """
    return _digits(value, digits, up=up)[0]


def _digits(value: Fraction, digits: int, *, up: bool) -> tuple[str, Fraction]:
    """The text of `printed`, and the exact number that the text stands for."""
    if not value:
        return "0", Fraction(0)
    sign = -1 if value < 0 else 1
    size = abs(value)
    # The exponent of the leading digit: 10**power <= size < 10**(power + 1).
    # It is guessed from the number of bits, as Python does not write very long numbers as text, and
    # 0.30103 is the logarithm of 2. Then it is corrected until it is right.
    power = (size.numerator.bit_length() - size.denominator.bit_length()) * 30103 // 100000
    while size < Fraction(10) ** power:
        power -= 1
    while size >= Fraction(10) ** (power + 1):
        power += 1
    scaled = size / Fraction(10) ** (power - digits + 1)
    whole = -(-scaled.numerator // scaled.denominator) if up else round(scaled)
    if whole == 10**digits:
        whole //= 10
        power += 1
    shown = sign * Fraction(whole) * Fraction(10) ** (power - digits + 1)
    kept = str(whole).rstrip("0")
    # The same layout as the `g` format: fixed from 1e-4 up to `digits` digits, else scientific.
    if -4 <= power < digits:
        if power < 0:
            body = "0." + "0" * (-power - 1) + kept
        elif len(kept) <= power + 1:
            body = kept + "0" * (power + 1 - len(kept))
        else:
            body = kept[: power + 1] + "." + kept[power + 1 :]
    else:
        body = kept[0] + ("." + kept[1:] if len(kept) > 1 else "")
        body += f"e{'-' if power < 0 else '+'}{abs(power):02d}"
    return ("-" if sign < 0 else "") + body, shown
