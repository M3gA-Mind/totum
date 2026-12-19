"""Overdamped diffusion at thermal equilibrium in a conservative force field.

The drift current and diffusive current add to the total current. The Boltzmann
density has a gradient set by force and thermal energy. At zero current and a
nonzero gradient, these two statements fix the diffusion coefficient.

For the force convention and equilibrium current see Daniel Arovas,
Thermodynamics and Statistical Mechanics, chapter 8, Brownian Motion.
"""

_density = unknown("density", "m^-3")
_gradient = unknown("gradient", "m^-4")
_force = unknown("force", "N")
_mobility = unknown("mobility", "m s^-1 N^-1")
_thermal = unknown("thermal", "J")
_diffusion = unknown("diffusion", "m^2/s")
_flux = unknown("flux", "m^-2 s^-1")
_state = (_density, _gradient, _force, _mobility, _thermal, _diffusion, _flux)
_SOURCE = "Arovas, Thermodynamics and Statistical Mechanics, chapter 8, Brownian Motion"
_example = [
    _density == quantity("1 m^-3"),
    _gradient == quantity("1 m^-4"),
    _force == quantity("1 N"),
    _mobility == quantity("1 m s^-1 N^-1"),
    _thermal == quantity("1 J"),
    _diffusion == quantity("1 m^2/s"),
    _flux == 0,
]


def _positive(rho, gradient, force, mobility, thermal, diffusion, flux):
    """Density, mobility, and thermal energy are positive."""
    return rho > 0, mobility > 0, thermal > 0


@law(when=_positive, over=_state, source=_SOURCE)
def smoluchowski_flux(rho, gradient, force, mobility, thermal, diffusion, flux):
    """Total current is drift with the force, less diffusion down the density gradient."""
    return flux == mobility * force * rho - diffusion * gradient


@law(when=_positive, over=_state, source=_SOURCE)
def boltzmann_density_gradient(rho, gradient, force, mobility, thermal, diffusion, flux):
    """Differentiating the Boltzmann density relates its gradient to the force."""
    return thermal * gradient == force * rho


def _equilibrium(rho, gradient, force, mobility, thermal, diffusion, flux):
    """Positive density, mobility, and thermal energy, with zero flux
    and nonzero density gradient.
    """
    return rho > 0, mobility > 0, thermal > 0, flux == 0, gradient != 0


@law(
    when=_equilibrium,
    over=_state,
    from_=[smoluchowski_flux, boltzmann_density_gradient],
    example=_example,
)
def equilibrium_flux_balance(rho, gradient, force, mobility, thermal, diffusion, flux):
    """At zero flux the density gradient times the difference of the coefficients vanishes."""
    return gradient * (diffusion - mobility * thermal) == 0


@law(
    when=_equilibrium,
    over=_state,
    from_=[equilibrium_flux_balance],
    example=_example,
)
def einstein_diffusion(rho, gradient, force, mobility, thermal, diffusion, flux):
    """At equilibrium the diffusion coefficient equals mobility times thermal energy."""
    return diffusion == mobility * thermal


@theorem
def a_balanced_current_obeys_einsteins_relation():
    """The exact example has drift and diffusion currents equal and opposite."""
    exact_case = tuple(
        quantity(text)
        for text in ("1 m^-3", "1 m^-4", "1 N", "1 m s^-1 N^-1", "1 J", "1 m^2/s", "0 m^-2 s^-1")
    )
    reversed_case = (exact_case[0], -exact_case[1], -exact_case[2], *exact_case[3:])
    invalid_density = (quantity("0 m^-3"), *exact_case[1:])
    uniform_density = (exact_case[0], quantity("0 m^-4"), *exact_case[2:])
    return (
        smoluchowski_flux(*exact_case)
        and boltzmann_density_gradient(*exact_case)
        and equilibrium_flux_balance(*exact_case)
        and einstein_diffusion(*exact_case)
        and smoluchowski_flux(*reversed_case)
        and boltzmann_density_gradient(*reversed_case)
        and einstein_diffusion(*reversed_case)
        and not smoluchowski_flux.applies(*invalid_density)
        and not boltzmann_density_gradient.applies(*invalid_density)
        and not equilibrium_flux_balance.applies(*uniform_density)
        and not einstein_diffusion.applies(*uniform_density)
    )
