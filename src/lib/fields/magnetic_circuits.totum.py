"""Magnetic circuits: flux in iron and gaps, worked like current in a circuit (Hopkinson's law).

The magnetomotive force N I plays the part of the voltage, the flux that of the current, and the
reluctance l / (mu A) that of the resistance, so reluctances add in series and in parallel. A ring
of iron with a gap holds nearly all its reluctance in the gap, and the energy there gives the pull
of an electromagnet. The analogy stops in two places. A reluctance holds a field and spends no
power, whereas a resistor turns its current into heat. And iron's permeability changes with the
field, so the reluctance is not constant, and the law is given a range below saturation.
"""

from fractions import Fraction

from totum import *

use("sources")

_mu0 = use("constants").vacuum_permeability
_magnetism = use("magnetism")
_coils = use("coils")
_electromagnetism = use("electromagnetism")

_ROUND = Quantity.bounded(exact(1), pi.dimension, exact("1e-9"))
_SHARE = exact("3/4")


def _like(value, unit):
    """Whether `value` is a quantity (or an unknown) in this unit, such as "1 m"."""
    return isinstance(value, Quantity | Unknown) and value.dimension == quantity(unit).dimension


def _need(name, value, unit):
    """Refuse a value that is not a quantity in this unit, such as "1 m", or not above zero."""
    if isinstance(value, bool) or not _like(value, unit):
        raise ChemError(f"the {name} must be a quantity like {unit}, above zero: it is {value!r}")
    if not value > 0 * value:
        raise ChemError(f"the {name} must be above zero: it is {value}")


def _count(name, value):
    """Refuse a value that is not a plain number above zero (a number of turns, or a ratio)."""
    if isinstance(value, bool) or not (isinstance(value, int | Fraction) or _like(value, "1")):
        raise ChemError(f"the {name} must be a number above zero, without a unit: it is {value!r}")
    if not value > 0:
        raise ChemError(f"the {name} must be above zero: it is {value}")


def reluctance(length, permeability, area):
    """The reluctance of a uniform piece: its length over its permeability times its area."""
    _need("length", length, "1 m")
    _need("permeability", permeability, "1 H/m")
    _need("area", area, "1 m^2")
    return length / (permeability * area)


def in_series(*parts):
    """Reluctances that carry one flux, one after another, add."""
    if not parts:
        raise ChemError("give at least one reluctance to add in series")
    for i, part in enumerate(parts):
        _need(f"reluctance {i + 1}", part, "1 H^-1")
    return sum(parts[1:], parts[0])


def in_parallel(*parts):
    """Reluctances that share one magnetomotive force: their reciprocals add."""
    if not parts:
        raise ChemError("give at least one reluctance to add in parallel")
    for i, part in enumerate(parts):
        _need(f"reluctance {i + 1}", part, "1 H^-1")
    return 1 / sum((1 / part for part in parts[1:]), 1 / parts[0])


def gapped_ring_reluctance(iron_length, relative_permeability, gap, area):
    """A ring of iron with one air gap: the iron, then the gap, in series, with one area."""
    _count("relative_permeability", relative_permeability)
    iron = reluctance(iron_length, relative_permeability * _mu0, area)
    return in_series(iron, reluctance(gap, _mu0, area))


def fringing_factor(gap, area, window):
    """McLyman's factor for the extra flux round a gap: 1 + gap / sqrt(area) * ln(2 window / gap).

    It multiplies the area of the gap. From R. Kasikowski, Arch. Elect. Eng. 72 (2023) 677,
    equation 6, who credits McLyman: a fit for single-gap cores, in which `window` is the height
    of the winding window. It needs a window of at least twice the gap, else it is below one.
    """
    _need("gap", gap, "1 m")
    _need("area", area, "1 m^2")
    _need("window", window, "1 m")
    if not window >= 2 * gap:
        raise ChemError(f"the window must be at least twice the gap: it is {window}, the gap {gap}")
    return 1 + gap / sqrt(area) * log(2 * window / gap)


def fringed_ring_reluctance(iron_length, relative_permeability, gap, area, window):
    """A ring of iron with one air gap whose area is made larger by fringing (`fringing_factor`)."""
    _count("relative_permeability", relative_permeability)
    iron = reluctance(iron_length, relative_permeability * _mu0, area)
    fringed = reluctance(gap, _mu0, area) / fringing_factor(gap, area, window)
    return in_series(iron, fringed)


def inductance(turns, reluctance_):
    """A coil on a magnetic circuit has N^2 over the reluctance as its inductance."""
    _count("turns", turns)
    _need("reluctance", reluctance_, "1 H^-1")
    return turns**2 / reluctance_


def pull(flux, area):
    """The pull across a gap of a flux through an area: B^2 A / (2 mu0), with B = flux / area.

    The sign of the flux does not matter, as the pull is the same either way.
    """
    if isinstance(flux, bool) or not _like(flux, "1 T m^2"):
        raise ChemError(f"the flux must be a quantity like 1 T m^2: it is {flux!r}")
    _need("area", area, "1 m^2")
    return flux**2 / (2 * _mu0 * area)


# Laws


def _unsaturated(mmf, flux, length, permeability, area, saturation):
    """The flux density is below three quarters of the density where the material saturates."""
    return (
        _like(mmf, "1 A")
        and _like(flux, "1 T m^2")
        and _like(length, "1 m")
        and _like(permeability, "1 H/m")
        and _like(area, "1 m^2")
        and _like(saturation, "1 T")
        and length > 0 * length
        and permeability > 0 * permeability
        and area > 0 * area
        and abs(flux) < _SHARE * saturation * area
    )


@law(
    when=_unsaturated,
    source=(
        "Wikipedia, Magnetic circuit, https://en.wikipedia.org/wiki/Magnetic_circuit "
        "(Hopkinson's law)"
    ),
)
def hopkinson(mmf, flux, length, permeability, area, saturation):
    """The magnetomotive force along a uniform piece is its flux times its reluctance.

    This is Ampere's law (H l = N I) with B = mu H and flux = B A. It holds while the permeability
    is a constant, which it is not near saturation. The range is a flux density below three
    quarters of the saturation one given, which for iron (2.15 T) is about 1.6 T. Beyond it,
    the real flux is smaller than the law says, as the theorem for ferrite N27 shows.
    """
    return agrees(mmf, flux * reluctance(length, permeability, area))


def _gapped(mmf, flux, iron_length, relative_permeability, gap, area):
    """A ring with a gap: quantities of the right units, and the iron above one."""
    return (
        _like(mmf, "1 A")
        and _like(flux, "1 T m^2")
        and _like(iron_length, "1 m")
        and _like(gap, "1 m")
        and _like(area, "1 m^2")
        and area > 0 * area
        and iron_length > 0 * iron_length
        and gap > 0 * gap
        and isinstance(relative_permeability, int | Fraction)
        and not isinstance(relative_permeability, bool)
        and relative_permeability > 1
    )


def _thin_gap(mmf, flux, iron_length, relative_permeability, gap, area):
    """The gap is at most one sixteenth of the root of the area, and the iron is above one."""
    return (
        _gapped(mmf, flux, iron_length, relative_permeability, gap, area) and 256 * gap**2 <= area
    )


def _fringed(mmf, flux, iron_length, relative_permeability, gap, area, window):
    """The gap is between one seventieth and one sixteenth of the square root of the area, the
    window is at least four gaps high, and the iron is above one."""
    return (
        _gapped(mmf, flux, iron_length, relative_permeability, gap, area)
        and _like(window, "1 m")
        and window >= 4 * gap
        and 256 * gap**2 <= area
        and 4900 * gap**2 >= area
    )


@law(when=_thin_gap)
def gapped_ring_floor(mmf, flux, iron_length, relative_permeability, gap, area):
    """The flux through a ring of iron with a gap is not below the mmf over iron plus gap.

    This is a lower bound, not an equality: fringing and leakage only add paths for flux, so the
    real flux is higher, by 13% to 23% for the ferrite pot cores in the theorem. It has no upper
    bound. It is held within the bounds of the data, and the range is the largest gap tried.
    """
    ideal = mmf / gapped_ring_reluctance(iron_length, relative_permeability, gap, area)
    return flux > ideal


@law(when=_fringed)
def gapped_ring(mmf, flux, iron_length, relative_permeability, gap, area, window):
    """The flux through a ring of iron with a gap is the mmf over iron plus fringed gap.

    The reluctance of the gap is divided by McLyman's factor (`fringing_factor`), the gap's area
    made larger by the flux that bulges out of it. Approximate: to 12%. The ferrite pot cores
    P22/13/I and P18/11 with gaps from 1/59 to 1/16 of the root of the area are 2% to 7% off
    (middle values), and the sheets' own tolerances of 3% to 5% add to that: 12%. At smaller
    gaps the data stop supporting it: at 1/100 (85 um) the law is 12% off, and at 1/82 (80 um) 7%
    off with a bound of 7%, too wide to say whether it holds, so the range stops at 1/70. What
    may cause the excess is the nominal gap (1 um is 1% of 85 um) and ground faces that do not
    touch in full, which add a gap, but nothing here tells them apart. A wrong factor of two, or
    a missing gap, fails.
    """
    ideal = mmf / fringed_ring_reluctance(iron_length, relative_permeability, gap, area, window)
    return abs(flux - ideal) * 100 <= 12 * abs(ideal)


def _a_coil_on_a_circuit(henries, turns, reluctance_):
    """The turns and the reluctance are above zero."""
    return turns > 0 and reluctance_ > 0 * reluctance_


@law(when=_a_coil_on_a_circuit)
def inductance_from_reluctance(henries, turns, reluctance_):
    """A coil's inductance is its turns squared over the reluctance of its circuit."""
    return agrees(henries, inductance(turns, reluctance_))


def _narrow_pull(force, flux, area, gap):
    """The gap is at most one fiftieth of the square root of the area, so the field is even."""
    return (
        _like(force, "1 N")
        and _like(flux, "1 T m^2")
        and _like(area, "1 m^2")
        and _like(gap, "1 m")
        and area > 0 * area
        and gap > 0 * gap
        and 2500 * gap**2 <= area
    )


@law(when=_narrow_pull)
def electromagnet_pull(force, flux, area, gap):
    """The pull across a gap is B^2 A / (2 mu0): the energy of the field there, as the gap grows."""
    return agrees(force, pull(flux, area))


# Raw physics: the magnetic scalar potential on a grid, solved by conjugate gradients.

_ONE = 10**20


def _grid_flux(mmf, depth, cell, side, leg, gap, mu_r):
    """Flux in the leg beside the gap of a square ring, found from the magnetic potential on a grid.

    The ring is flat: a two-dimensional picture, drawn in cells, with the same section all along
    its depth, so the flux is its value per depth times the depth (the depth does not make the
    ring three-dimensional, and no field leaks out past its ends). The ring has outer side `side`,
    legs `leg` thick, and a gap `gap` wide in the middle of the bottom leg. Air fills the window
    and a margin of `side // 2` cells all round, closed at its edge, so flux can leak across the
    window and out into the air. H is minus the gradient of a potential, the flux through each face
    is the permeability of the two cells (their harmonic mean) times the step in potential, and
    the flux into each cell is zero. The coil is a jump of N I in potential across the left leg.
    The solve stops when the residual has fallen by 1e-30, which the bound of 1e-9 allows for.
    The flux is read in the leg beside the gap, so whatever leaks across the window before it
    is lost from it. In two dimensions the flux per depth does not depend on the cell, so `cell`
    is not used.
    """
    pad = side // 2
    n = side + 2 * pad
    inside = lambda x, y: leg <= x < side - leg and leg <= y < side - leg  # noqa: E731
    left = (side - gap) // 2
    iron = [
        [
            0 <= x < side
            and 0 <= y < side
            and not inside(x, y)
            and not (left <= x < left + gap and y < leg)
            for y in range(-pad, side + pad)
        ]
        for x in range(-pad, side + pad)
    ]
    total = mu_r + 1
    weight = lambda a, b: 2 * a * b * total // (a + b)  # noqa: E731
    perm = [[mu_r if iron[x][y] else 1 for y in range(n)] for x in range(n)]
    cells = n * n
    east, north = [0] * cells, [0] * cells
    for x in range(n):
        for y in range(n):
            if x + 1 < n:
                east[x * n + y] = weight(perm[x][y], perm[x + 1][y])
            if y + 1 < n:
                north[x * n + y] = weight(perm[x][y], perm[x][y + 1])
    rhs = [0] * cells
    for x in range(pad, pad + leg):
        i = x * n + pad + side // 2
        rhs[i] -= north[i] * _ONE
        rhs[i + 1] += north[i] * _ONE
    diag = [
        east[i] + north[i] + (east[i - n] if i >= n else 0) + (north[i - 1] if i % n else 0)
        for i in range(cells)
    ]

    def push(v):
        out = [d * a for d, a in zip(diag, v, strict=True)]
        for i in range(cells):
            if east[i]:
                out[i] -= east[i] * v[i + n]
                out[i + n] -= east[i] * v[i]
            if north[i]:
                out[i] -= north[i] * v[i + 1]
                out[i + 1] -= north[i] * v[i]
        return out

    guess, resid = [0] * cells, rhs[:]
    pre = [r // d for r, d in zip(resid, diag, strict=True)]
    step, start = pre[:], sum(r * r for r in resid)
    rz = sum(r * z for r, z in zip(resid, pre, strict=True))
    for _ in range(3000):
        if sum(r * r for r in resid) * 10**30 <= start:
            break
        moved = push(step)
        alpha = rz * _ONE // sum(p * q for p, q in zip(step, moved, strict=True))
        guess = [g + alpha * p // _ONE for g, p in zip(guess, step, strict=True)]
        resid = [r - alpha * q // _ONE for r, q in zip(resid, moved, strict=True)]
        pre = [r // d for r, d in zip(resid, diag, strict=True)]
        again = sum(r * z for r, z in zip(resid, pre, strict=True))
        step = [z + again * _ONE // rz * p // _ONE for z, p in zip(pre, step, strict=True)]
        rz = again
    else:
        raise ChemError("the potential on the grid did not settle: use a smaller ring")
    through = 0
    for y in range(pad, pad + leg):
        i = (pad + left - 1) * n + y
        through += east[i] * (guess[i] - guess[i + n])
    return _mu0 * mmf * depth * Fraction(abs(through), _ONE * total) * _ROUND


def _tried(*cases):
    """Cases for a reduction: three quantities, then the whole numbers of the ring."""
    return [(quantity(a), quantity(b), quantity(c), *rest) for a, b, c, *rest in cases]


def _drawn_ring(mmf, depth, cell, side, leg, gap, mu_r):
    """The ring fits the grid: legs of 6 to 8 cells, sides of 3 to 4 legs, at most 24, a gap of
    at most a sixth of a leg, and a relative permeability from 300 up, all in whole numbers."""
    return (
        _like(mmf, "1 A")
        and _like(depth, "1 m")
        and _like(cell, "1 m")
        and all(isinstance(v, int) and not isinstance(v, bool) for v in (side, leg, gap, mu_r))
        and depth > 0 * depth
        and cell > 0 * cell
        and 6 <= leg <= 8
        and 3 * leg <= side <= 4 * leg
        and side <= 24
        and gap >= 1
        and 6 * gap <= leg
        and 300 <= mu_r <= 10**6
    )


@reduction(
    of=_grid_flux,
    when=_drawn_ring,
    tried=_tried(
        ("100 A", "5 cm", "1 mm", 18, 6, 1, 1000),
        ("1 kA", "10 cm", "1 cm", 21, 7, 1, 500),
    ),
    within=exact("0.05"),
)
def gapped_ring_flux(mmf, depth, cell, side, leg, gap, mu_r):
    """The flux in a flat square ring of iron with a gap, from Hopkinson's law, per ampere-turn.

    The ring is `side` cells across with legs of `leg` cells, and flat: the same section all along
    its depth. The path is the centre line of the legs, whose length less the gap is iron, in
    series with the gap. Approximate: to 5% of the grid, which has the flux in the leg beside the
    gap. Within the range the formula is off by at most 2.8% (3.3% with a wider margin of air), in
    a ring of four legs a side at a permeability of 300, where flux leaks across the window before
    the leg beside the gap, and by under 1% in most others. On grids two and three times finer
    the ratio moves by up to 2.3 points, to 2.5% above the formula for a thin gap, because the
    finer cells resolve the fringing round the gap; it stays within 3% of the formula. The margin
    of air round the ring is half a side, which moves the ratio by under half a point from a
    margin of twice the side.

    The comparison is like with like: the plain formula (no fringing term, the one under
    `gapped_ring_floor`) against a flat ring, whose gap fringes in its plane only. The fringed
    law is not tested here, as McLyman's factor is fitted to cores that fringe on all sides, and
    a flat ring has no fringing out of the plane; only the data sheets hold that law. In the flat
    ring the flux beside the gap can fall below the plain formula (to 3% at a permeability of
    300) by leakage across the window, which the floor leaves out for a coil's own flux.
    """
    _need("mmf", mmf, "1 A")
    _need("depth", depth, "1 m")
    _need("cell", cell, "1 m")
    for name, count in (("side", side), ("leg", leg), ("gap", gap), ("mu_r", mu_r)):
        if isinstance(count, bool) or not isinstance(count, int) or count < 1:
            raise ChemError(
                f"the {name} must be a whole number of cells above zero: it is {count!r}"
            )
    iron = (4 * (side - leg) - gap) * cell
    return mmf / gapped_ring_reluctance(iron, mu_r, gap * cell, leg * cell * depth)


# Theorems

# Saturation polarisation of pure iron at 298.9 K: 4 pi times the moment per gram of the NASA
# sphere, 217.5 emu/g, times the density, 7.87 g/cm^3: 4 pi * 1711.7 G = 2.151 T. The density
# is given to three digits, so one unit in the last digit of the result is taken as its bound.
# Goodfellow's 2.16 T at 20 C is the same within it. (It is the iron of a laboratory sphere, not
# a core steel, whose saturation is lower.)
_iron_saturation = measured("2.15(1) T", "nasa-tm-x-2542")
_BIG = quantity("1 T")


@theorem
def reluctances_add_up_for_every_size():
    """For any two reluctances, the pair in series is above each, and in parallel is below each.

    Their product over their sum is under a quarter of the sum, as resistors do.
    """
    a, b = unknown("a", "H^-1", above=0), unknown("b", "H^-1", above=0)
    return (
        show(in_series(a, b) > a)
        and show(in_parallel(a, b) < a)
        and show(in_parallel(a, b) < b)
        and show(4 * in_parallel(a, b) <= in_series(a, b))
    )


@theorem
def a_gap_of_a_millimetre_holds_nearly_all_the_reluctance_of_an_iron_ring():
    """A ring with 40 cm of iron, and 4 cm^2 of area, with a 1 mm gap: the gap holds over 80%.

    The iron is 99.8% pure, with a relative permeability of about 5000 from LibreTexts, so it is
    given a wide bound (500 in its last digit, so 3500 to 6500). The iron has under a quarter of
    the gap's reluctance.
    """
    area, length = quantity("4 cm^2"), quantity("40 cm")
    mu_r = measured("5000(500)", "libretexts-permeability")
    iron = reluctance(length, mu_r * _mu0, area)
    gap = reluctance(quantity("1 mm"), _mu0, area)
    whole = gapped_ring_reluctance(length, mu_r, quantity("1 mm"), area)
    return gap / whole > exact("0.8") and iron / gap < exact("0.25")


@theorem
def a_toroid_in_air_obeys_ampere_hopkinson_and_the_inductance_of_a_coil():
    """500 turns on a ring of 2 cm^2 and 40 cm round, with 2 A.

    Ampere's law, from `magnetism`, gives the field. The flux is then what Hopkinson's law says,
    and the inductance N^2 over the reluctance is that of `coils`. Twice or half the flux is
    refused.
    """
    turns, area, length, current = 500, quantity("2 cm^2"), quantity("40 cm"), quantity("2 A")
    field = _magnetism.field_in_coil(current, turns / length)
    flux = field * area
    mmf = turns * current
    henries = _coils.solenoid_inductance(turns, area, length)
    r = reluctance(length, _mu0, area)
    return (
        hopkinson(mmf, flux, length, _mu0, area, _BIG)
        and not hopkinson(mmf, 2 * flux, length, _mu0, area, _BIG)
        and not hopkinson(mmf, flux / 2, length, _mu0, area, _BIG)
        and inductance_from_reluctance(henries, turns, r)
        and not inductance_from_reluctance(2 * henries, turns, r)
        and agrees(turns * flux / current, henries)
    )


@theorem
def a_coil_needs_turns_and_a_circuit_with_reluctance():
    """No turns, or a reluctance of zero, is refused, and not found to fail."""
    r = reluctance(quantity("40 cm"), _mu0, quantity("2 cm^2"))
    henries = _coils.solenoid_inductance(500, quantity("2 cm^2"), quantity("40 cm"))
    return inductance_from_reluctance.applies(henries, 500, r) and not any(
        inductance_from_reluctance.applies(henries, turns, reluctance_)
        for turns, reluctance_ in ((0, r), (500, 0 * r))
    )


@theorem
def hopkinson_is_refused_near_saturation_and_ferrite_n27_shows_why():
    """N27 has an initial permeability of 2000 and 500 mT at 1200 A/m, so a sixth of the density.

    The data book gives 2000 +-25% and 500 mT near saturation (at 25 C, 10 kHz). With a constant
    permeability the law gives 3 T at that field, about six times what the ferrite holds (the test
    asks for four, which the data book's 25% bound on the permeability allows). So the law is
    refused at 500 mT, and at 1.8 T for iron (saturation 2.15 T, measured), but holds at a tenth
    of the first and at 1 T for the second.
    """
    mu_i = measured(
        "2000(167)", "epcos-siferrit-2001"
    )  # the data book gives +-25%: three times 167
    held = measured(
        "500(1) mT", "epcos-siferrit-2001"
    )  # no bound given: one unit in the last digit
    field = quantity("1200 A/m")
    wanted = mu_i * _mu0 * field
    area, length = quantity("1 cm^2"), quantity("10 cm")

    def case(density, saturation):
        return hopkinson.applies(
            field * length, density * area, length, _mu0 * 2000, area, saturation
        )

    return (
        wanted > 4 * held
        and held / (_mu0 * field) < mu_i / 4
        and not case(held, held)
        and case(held / 10, held)
        and not case(quantity("1.8 T"), _iron_saturation)
        and case(quantity("1 T"), _iron_saturation)
    )


# Gapped pot cores: (name, area, length, relative permeability of the ungapped set, window height,
# then the inductance factor and the total gap of each core set). The sheets give no bound on the
# sizes and the gaps, so one unit in the last digit is taken as their bound (a standard
# uncertainty of a third of it); the factors carry the sheets' own tolerances (3%, 5%) as a bound.
# The permeability is the sheet's mu_e of the ungapped set, which is derived from its inductance
# factor, and is a whole number as the law asks.
_P22_SETS = [
    ("1000(17) nH", "85.0(3) um"),
    ("630(6) nH", "145.0(3) um"),
    ("400(4) nH", "250.0(3) um"),
]
_P22_SETS += [("315(3) nH", "320.0(3) um"), ("250(3) nH", "420.0(3) um")]
_P18_SETS = [
    ("630(10) nH", "80.0(3) um"),
    ("400(4) nH", "140.0(3) um"),
    ("315(3) nH", "180.0(3) um"),
]
_P18_SETS += [("250(3) nH", "240.0(3) um"), ("160(2) nH", "400.0(3) um")]
_CORES = [
    (
        "ferroxcube-p22-13-i",  # grade 3F3
        "73.40(3) mm^2",
        "33.30(3) mm",
        1470,
        "9.20(3) mm",
        _P22_SETS,
    ),
    (
        "ferroxcube-p18-11",  # grade 3H3
        "43.30(3) mm^2",
        "25.80(3) mm",
        1470,
        "7.20(3) mm",
        _P18_SETS,
    ),
]


@theorem
def real_ferrite_cores_never_hold_less_flux_than_the_plain_law_and_fringing_fits_most():
    """Pot cores with gaps of 80 to 420 um: 13% to 23% more flux than the plain law.

    Each core set has an inductance factor A_L (henries per turn squared, which is flux per
    ampere-turn) and a total air gap on its data sheet. All ten have more flux than the plain
    formula (iron plus gap, no fringing) gives from the sheet's length, area and permeability,
    which is the lower bound `gapped_ring_floor`. The law with McLyman's factor holds the eight
    with gaps from 1/59 to 1/16 of the root of the area, to 12%, and not to half or twice. The two
    with smaller gaps are outside its range, and the factor leaves them 7% (80 um) and 12% (85 um)
    off (middle values; the bounds, from the sheets' tolerances, are +-7%): `gapped_ring` stops
    there because the data do not hold it, and not because a cause was found. The sheets give
    their gaps only as nominal values, taken here as known to 1 um.
    """
    one = quantity("1 A")
    held, outside = [], []
    for name, area_text, length_text, mu_r, window_text, sets in _CORES:
        area, length = measured(area_text, name), measured(length_text, name)
        window = measured(window_text, name)
        for factor_text, gap_text in sets:
            henries, gap = measured(factor_text, name), measured(gap_text, name)
            flux = henries * one
            if not gapped_ring_floor(one, flux, length, mu_r, gap, area):
                return False
            if gapped_ring.applies(one, flux, length, mu_r, gap, area, window):
                held.append(
                    gapped_ring(one, flux, length, mu_r, gap, area, window)
                    and not gapped_ring(one, 2 * flux, length, mu_r, gap, area, window)
                    and not gapped_ring(one, flux / 2, length, mu_r, gap, area, window)
                )
            else:
                outside.append(gap_text)
    return len(held) == 8 and all(held) and outside == ["85.0(3) um", "80.0(3) um"]


@theorem
def the_floor_refuses_a_flux_below_it_and_a_gap_outside_its_range():
    """A ring of 40 cm and 4 cm^2 with 5000 for iron and a 1 mm gap: the floor is its plain flux.

    Half the plain flux is refused, 10% above it holds, and a gap of 4 mm (over a sixteenth of
    the root of the area, 20 mm) is outside the range of the floor.
    """
    area, length, gap, mmf = (
        quantity("4 cm^2"),
        quantity("40 cm"),
        quantity("1 mm"),
        quantity("100 A"),
    )
    plain = mmf / gapped_ring_reluctance(length, 5000, gap, area)
    return (
        gapped_ring_floor(mmf, exact("1.1") * plain, length, 5000, gap, area)
        and not gapped_ring_floor(mmf, plain / 2, length, 5000, gap, area)
        and not gapped_ring_floor.applies(mmf, plain, length, 5000, quantity("4 mm"), area)
        and not gapped_ring_floor.applies(mmf, plain, length, 1, gap, area)
    )


@theorem
def the_fringed_law_holds_for_a_gap_in_its_range_and_refuses_wrong_factors():
    """A ring of 40 cm and 4 cm^2, with 5000 for iron, a 2 cm window and a gap of 0.4 mm.

    The root of the area is 20 mm, so the gap is 1/50 of it, inside the range. The flux of its own
    fringed reluctance holds, and not twice or half, nor the flux of the iron alone. A gap of
    0.1 mm (1/200) and one of 2 mm (1/10) are outside the range, as is an iron that is not above
    one, and a window less than four gaps high.
    """
    area, length, gap = quantity("4 cm^2"), quantity("40 cm"), quantity("0.4 mm")
    mmf, window = quantity("100 A"), quantity("2 cm")
    flux = mmf / fringed_ring_reluctance(length, 5000, gap, area, window)
    args = (length, 5000, gap, area, window)
    return (
        gapped_ring(mmf, flux, *args)
        and not gapped_ring(mmf, 2 * flux, *args)
        and not gapped_ring(mmf, flux / 2, *args)
        and not gapped_ring(mmf, mmf / reluctance(length, 5000 * _mu0, area), *args)
        and not gapped_ring.applies(mmf, flux, length, 5000, quantity("0.1 mm"), area, window)
        and not gapped_ring.applies(mmf, flux, length, 5000, quantity("2 mm"), area, window)
        and not gapped_ring.applies(mmf, flux, length, 1, gap, area, window)
        and not gapped_ring.applies(mmf, flux, length, 5000, gap, area, quantity("1 mm"))
        and not gapped_ring.applies(mmf, flux, length, 5000, -gap, area, window)
    )


@theorem
def the_grid_and_the_formula_agree_for_rings_and_are_refused_at_the_edges():
    """Cases at the edges of the range are within 5%, and cases just outside are not.

    Inside: the lowest permeability (300) with the longest side, four legs of 6 cells (the worst
    case found, 2.8% out). Outside: a permeability of
    10 is 7% out, and a gap as wide as the leg is 11% out.
    """
    cases = [(24, 6, 1, 300)]
    one = (quantity("10 A"), quantity("1 cm"), quantity("1 mm"))
    inside = all(gapped_ring_flux.gap(*one, *case) < exact("0.05") for case in cases)
    low = (18, 6, 1, 10)
    wide = (18, 6, 6, 1000)
    return (
        inside
        and not gapped_ring_flux.applies(*one, *low)
        and gapped_ring_flux.gap(*one, *low) > exact("0.05")
        and not gapped_ring_flux.applies(*one, *wide)
        and gapped_ring_flux.gap(*one, *wide) > exact("0.05")
        and not gapped_ring_flux.applies(*one, 18, 6, 0, 1000)
        and not gapped_ring_flux.applies(*one, 18, 6, 1, -5)
        and not gapped_ring_flux.applies(quantity("10"), *one[1:], 18, 6, 1, 1000)
    )


@theorem
def a_gap_pulls_with_the_energy_of_its_field_and_a_ring_stores_its_flux_squared_reluctance():
    """At fixed flux, the field energy of a gap of area A grows by B^2 A / (2 mu0) per length.

    The energy density is from `electromagnetism`. A 4 cm^2 pole with 0.4 mWb has 1 T, and the
    energy of its gap grows by 159 N times the length, which is the pull. The reluctance holds that
    energy and spends none, unlike a resistor that turns its current into heat: a ring of
    40 cm of iron (1000) and a 1 mm gap stores flux^2 times reluctance over two, which is the
    energy of the field in the iron and the gap together. Twice the pull, or the energy, is
    refused, and so is a gap of 1 mm, which is wide for this area.
    """
    area, gap = quantity("4 cm^2"), quantity("1 mm")
    flux = quantity("0.4 mWb")
    density = _electromagnetism.energy_density(quantity("0 V/m"), flux / area)
    step = quantity("0.01 mm")
    grown = (density * area * (gap + step) - density * area * gap) / step
    iron, mu_r = quantity("40 cm"), 1000
    stored = flux**2 * gapped_ring_reluctance(iron, mu_r, gap, area) / 2
    counted = density * area * gap + density / mu_r * area * iron
    return (
        electromagnet_pull(grown, flux, area, step)
        and not electromagnet_pull(2 * grown, flux, area, step)
        and not electromagnet_pull.applies(grown, flux, area, gap)
        and not electromagnet_pull.applies(grown, flux, area, -step)
        and agrees(stored, counted)
        and not agrees(2 * stored, counted)
        and quantity("158 N") < pull(flux, area) < quantity("160 N")
    )
