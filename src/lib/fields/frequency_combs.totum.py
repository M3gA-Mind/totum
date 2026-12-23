"""A ruler for the frequency of light: the comb of lines of a train of short pulses.

A laser that sends out a short pulse every 1 / f_r seconds has a spectrum of sharp lines f_r
apart: the Fourier series of a periodic train. The light inside each pulse is a wave whose crests
slip against the pulse's envelope by the same phase from one pulse to the next, dispersion in
the laser being what makes it slip. That shifts every line by the same offset f_CE, the slip per
pulse over 2 pi, times f_r, so that the line of whole number m is at f_m = m f_r + f_CE (Hansch).
Both f_r and f_CE are radio frequencies that a counter and a clock can measure, and m a whole
number that a wavemeter fixes, so the comb carries the clock's accuracy up to light. A comb
that spans an octave measures its own offset: double a line from its red end, and its beat with
the line of twice the number at the blue end is f_CE (the f-2f self-reference).

Approximate: a train of pulses that repeats exactly, with a steady slip; the noise of a real
laser widens each line.
"""

use("sources")

_HANSCH = (
    "Hansch, Nobel lecture, Passion for precision, Rev. Mod. Phys. 78, 1297 (2006), "
    "https://www.nobelprize.org/uploads/2018/06/hansch-lecture.pdf, pp. 156-157: f_m = m f_r "
    "+ f_CE, and the f-2f measurement of f_CE; Cundiff and Ye, Rev. Mod. Phys. 75, 325 (2003), "
    "doi:10.1103/RevModPhys.75.325"
)


def comb_line(number, repetition, offset):
    """The frequency of the line of whole number m: m f_r + f_CE."""
    return number * repetition + offset


def offset_from_slip(slip, repetition):
    """The offset that a phase slip per pulse gives: f_CE = slip f_r / (2 pi), for a slip from 0
    up to 2 pi; a whole turn more is the same comb, one line along."""
    return slip * repetition / (2 * pi)


def self_reference_beat(number, repetition, offset):
    """The beat of the doubled line m with the line 2 m: 2 f_m - f_2m, which is f_CE."""
    return 2 * comb_line(number, repetition, offset) - comb_line(2 * number, repetition, offset)


def nearest_line(frequency, repetition, offset):
    """The whole number of the line nearest to `frequency`: what a wavemeter has to fix, which
    it can if it is right to better than half the spacing."""
    return round(((frequency - offset) / repetition).value)


def _a_line_of_the_comb(frequency, number, repetition, offset):
    """The number is a whole number above zero, the spacing is above zero, and the offset is from
    zero up to, and not including, one spacing.

    Between two lines there is no light: half a number is no line. An offset of a whole spacing
    or more is the same comb with its lines numbered again, so it is kept below one."""
    return (
        isinstance(number, int)
        and not isinstance(number, bool)
        and number > 0
        and repetition > 0 * repetition
        and 0 * repetition <= offset < repetition
    )


@law(when=_a_line_of_the_comb, source=_HANSCH)
def comb_lines(frequency, number, repetition, offset):
    """The line of whole number m of a pulse train is at m f_r + f_CE."""
    return agrees(frequency, comb_line(number, repetition, offset))


@theorem
def every_line_slips_by_the_same_phase_from_pulse_to_pulse():
    """Over one period 1 / f_r the wave of line m turns by 2 pi (m + f_CE / f_r): the whole turns
    differ from line to line, and what is left, 2 pi f_CE / f_r, is the same for all. So the train
    repeats with its carrier slipped by that phase, and the slip gives back the offset."""
    repetition, offset = quantity("1 GHz"), quantity("200 MHz")
    period = 1 / repetition
    slip = 2 * pi * offset / repetition
    turns = [phase(2 * pi * comb_line(m, repetition, offset) * period) for m in (1, 2, 7, 400000)]
    shared = phase(slip)
    return all(agrees(t.re, shared.re) and agrees(t.im, shared.im) for t in turns) and agrees(
        offset_from_slip(slip, repetition), offset
    )


@theorem
def doubling_the_red_end_beats_with_the_blue_end_at_the_offset():
    """For an octave-spanning comb, 2 f_m - f_2m is f_CE at every m: the offset is measured with no
    other reference. With the offset set to zero the lines are whole multiples of f_r."""
    repetition, offset = quantity("250 MHz"), quantity("35 MHz")
    return (
        all(self_reference_beat(m, repetition, offset) == offset for m in (1, 1000, 1500000))
        and self_reference_beat(1500000, repetition, 0 * offset) == 0 * offset
        and comb_lines(comb_line(1500000, repetition, offset), 1500000, repetition, offset)
    )


@theorem
def a_wavemeter_good_to_half_a_spacing_finds_the_line():
    """A light at line m of a 1 GHz comb, read by a wavemeter 400 MHz off, still points to m; the
    count and the beat then give its frequency to the clock's accuracy. An octave from 375 to
    750 THz holds 375,000 lines, the several hundred thousand of Hansch's lecture. Half a number
    is refused: there is no line between two lines."""
    repetition, offset = quantity("1 GHz"), quantity("190 MHz")
    m = 616000
    light = comb_line(m, repetition, offset)
    law = comb_lines
    return (
        nearest_line(light + quantity("400 MHz"), repetition, offset) == m
        and nearest_line(light - quantity("400 MHz"), repetition, offset) == m
        and (quantity("750 THz") - quantity("375 THz")) / repetition == 375000
        and law(light, m, repetition, offset)
        and not law.applies(light, exact("616000.5"), repetition, offset)
    )


@theorem
def hydrogen_measured_twice_with_a_comb_has_not_moved():
    """The 1S-2S line of hydrogen (F = 1 to F' = 1), measured against a cesium clock through a comb
    in 1999 and in 2003: 2 466 061 102 474 880(46) Hz and 2 466 061 102 474 851(34) Hz. They agree:
    29 Hz apart, less than the errors, a part in 10^14 of the line."""
    then = measured("2466061102474880(46) Hz", "hansch-nobel-2005")
    now = measured("2466061102474851(34) Hz", "hansch-nobel-2005")
    return agrees(then, now) and abs(then - now).value < 60
