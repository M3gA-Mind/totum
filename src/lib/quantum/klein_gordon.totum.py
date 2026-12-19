"""A free scalar field and its slow positive-energy waves (Klein and Gordon).

In units where hbar = c = 1, the free field obeys
(d²/dt² - Laplacian + m²) phi = 0. Each real and imaginary part obeys
the same equation. There is no spin or external potential.
"""

_field = unknown("field")
_time_second = unknown("time_second")
_laplacian = unknown("laplacian")
_mass = unknown("mass")
_push = unknown("momentum_over_mass")
_motion = unknown("kinetic_energy_over_mass")


@law(
    over=(_field, _time_second, _laplacian, _mass),
    source="Gordon, Z. Phys. 40, 117-133 (1926), doi:10.1007/BF01390840",
    always="The free scalar equation is local; it applies at every point without a speed cutoff.",
)
def klein_gordon_equation(field, time_second, laplacian, mass_):
    """The field, its second time derivative and its spatial Laplacian at a point."""
    return time_second - laplacian + mass_**2 * field == 0


def _slow(push, motion):
    """Positive-energy free waves with momentum magnitude at most mc/10 and (E-mc²)/(mc²) ≥ 0."""
    return push >= 0, push <= 1 / 10, motion >= 0


@law(
    when=_slow,
    over=(_push, _motion),
    from_=[(klein_gordon_equation, (1, -((1 + _motion) ** 2), -(_push**2), 1))],
    example=[_push == 0, _motion == 0],
)
def schrodinger_limit(push, motion):
    """After removing the rest phase, the free wave has Schrödinger's energy to fourth order.

    Write p for the momentum magnitude in units of mc and K for kinetic energy in units of
    mc². The positive-energy branch is used, with 0 ≤ p ≤ 1/10 and K ≥ 0. A Fourier mode
    has second derivatives -E² and -p² times its field. After rescaling by the rest mass,
    the scalar equation gives 2K + K² = p². Thus Schrödinger's p²/2 exceeds K by K²/2
    and the excess is at most p⁴/8. In the slow limit the rest-phase-free Fourier
    evolution has the symbol p²/2, or -Laplacian/2 in these units.
    """
    return (push**2 / 2 - motion) ** 2 <= push**8 / 64


@theorem
def free_scalar_waves_have_two_energy_signs():
    """For |p| = 3 and m = 4, either sign of energy 5 works; energy 6 fails."""
    return all(klein_gordon_equation(1, -(energy**2), -9, 4) for energy in (-5, 5)) and (
        not klein_gordon_equation(1, -36, -9, 4)
    )


@theorem
def a_slow_scalar_wave_has_schrodinger_energy_to_fourth_order():
    """The approximation covers a slow positive-energy wave and refuses higher momenta."""
    # The on-shell ratios come from 42² + 440² = 442².
    slow_push, slow_motion = exact("42/440"), exact("2/440")
    return (
        klein_gordon_equation(1, -(442**2), -(42**2), 440)
        and schrodinger_limit(slow_push, slow_motion)
        and not schrodinger_limit.applies(exact("1/9"), slow_motion)
    )
