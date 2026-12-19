"""Linear diffusion-driven instability for two reacting species on unbounded space.

A Fourier mode with squared wave number q shifts the reaction Jacobian from J to
J - q D, where D is the diagonal diffusion matrix. At a strictly stable homogeneous
equilibrium, the trace stays negative for all q >= 0. A mode then grows strictly
exactly when the determinant is negative. See Krause et al., Modern perspectives
on near-equilibrium analysis of Turing systems (2021), section 2,
https://pmc.ncbi.nlm.nih.gov/articles/PMC8580451/.
"""

from fractions import Fraction as _Fraction


def turing_mode(jacobian, diffusivities):
    """The squared wave number minimizing the determinant, if it gives strict growth.

    Supply a 2-by-2 Jacobian and a pair of positive diagonal diffusivities in
    consistent units, as exact rational numbers. The homogeneous equilibrium
    must be strictly stable. Return None if no positive squared wave number
    grows, including a neutral minimum at determinant zero.
    """
    if (
        not isinstance(jacobian, (tuple, list))
        or len(jacobian) != 2
        or any(not isinstance(row, (tuple, list)) or len(row) != 2 for row in jacobian)
    ):
        raise ChemError("turing_mode needs a 2-by-2 reaction Jacobian")
    if not isinstance(diffusivities, (tuple, list)) or len(diffusivities) != 2:
        raise ChemError("turing_mode needs two diagonal diffusivities")
    (a, b), (c, d) = jacobian
    du, dv = diffusivities
    if any(
        isinstance(x, bool) or not isinstance(x, (int, _Fraction)) for x in (a, b, c, d, du, dv)
    ):
        raise ChemError("turing_mode needs exact rational entries")
    if du <= 0 or dv <= 0:
        raise ChemError("turing_mode needs positive diffusivities")
    determinant = a * d - b * c
    if a + d >= 0 or determinant <= 0:
        raise ChemError(
            "turing_mode needs a stable Jacobian: negative trace and positive determinant"
        )
    product = du * dv
    slope = dv * a + du * d
    if slope > 0 and slope**2 > 4 * product * determinant:
        return exact(slope) / (2 * product)
    return None


@theorem
def mode_trace_and_determinant():
    """Diffusion lowers the trace and gives a quadratic determinant in q."""
    a, b, c, d = (unknown(name) for name in ("a", "b", "c", "d"))
    du, dv = unknown("du", above=0), unknown("dv", above=0)
    q = unknown("q")
    with given(a + d < 0, q >= 0):
        u = a - q * du
        v = d - q * dv
        return show(u + v < 0) and show(
            u * v - b * c == du * dv * q**2 - (dv * a + du * d) * q + (a * d - b * c)
        )


@theorem
def a_growing_mode_requires_both_signs():
    """A negative determinant at q > 0 requires a positive slope and discriminant."""
    product = unknown("product", above=0)
    determinant = unknown("determinant", above=0)
    slope, q = unknown("slope"), unknown("q", above=0)
    at_q = product * q**2 - slope * q + determinant
    square = (2 * product * q - slope) ** 2
    with given(at_q < 0):
        slope_positive = show(slope > 0, using=[slope * q > 0])
        discriminant_positive = show(
            slope**2 > 4 * product * determinant,
            using=[square >= 0, -4 * product * at_q > 0],
        )
    return slope_positive and discriminant_positive


@theorem
def both_signs_give_a_growing_mode():
    """If both signs hold, the positive minimizer has negative determinant."""
    product = unknown("product", above=0)
    determinant = unknown("determinant", above=0)
    slope = unknown("slope", above=0)
    with given(slope**2 > 4 * product * determinant):
        q = slope / (2 * product)
        return show(q > 0) and show(product * q**2 - slope * q + determinant < 0)


@theorem
def a_plane_wave_has_curvature_minus_its_squared_wave_number():
    """In one spatial coordinate, the wave's second derivative is -k² times the wave."""
    place = unknown("place", "m")
    k = unknown("k", "m^-1")
    wave = cos(k * place)
    return show(partial(partial(wave, place), place) == -(k**2) * wave)
