"""The ground density fixes the site potential of spinless fermions on an open chain.

Put N fermions on M sites, with 1 <= N < M, strictly positive nearest-neighbor hopping
strengths, and any fixed real diagonal interaction. The occupation basis has a negative
Hamiltonian entry for each hop. The proof checks that hops connect all fillings and that
differences of adjacent fillings span all site-potential directions modulo constants.

For every pair of real site potentials, the ground states are simple. If their densities agree,
the two Rayleigh–Ritz trial gaps sum to zero, so the potentials share a ground state. It has
nonzero weight at every filling. Subtracting the two eigen-equations then fixes the potential
difference to a constant. A constant shift adds N times that constant to every energy.

The density functional takes the minimum common energy over states of a given density, then
adds the external potential energy of that density. Its minimum is at the true ground density.
This proof is for the finite chain. Degenerate ground states and continuum space are outside
its range. It does not decide which densities are ground densities of some potential
(v-representability).

Hohenberg and Kohn, Phys. Rev. 136, B864 (1964). For the chain and failures on general graphs,
see Penz and van Leeuwen, Phys. Rev. Research 3, 033221 (2021), https://arxiv.org/abs/2106.15370.
"""

from fractions import Fraction as _Fraction

from totum.spectral import certify_density_chain as _certify_density_chain

_particles = use("many_particles")
_matrices = use("matrices")


def _partly_filled_chain(hopping, particles):
    """An open chain has exact positive hopping strengths and at least one fermion.
    There must be fewer fermions than sites.
    """
    return (
        isinstance(hopping, (list, tuple))
        and all(type(t) in (int, _Fraction) and t > 0 for t in hopping)
        and type(particles) is int
        and 0 < particles <= len(hopping)
    )


@law(when=_partly_filled_chain)
def hohenberg_kohn(hopping, particles):
    """For every pair of site potentials, equal ground densities fix their difference to a constant.

    The same certificate establishes that the ground density uniquely minimizes the density
    functional for each potential. The fixed diagonal interaction can be arbitrary.
    """
    return _certify_density_chain(
        hopping, particles, _particles.fillings(len(hopping) + 1, particles)
    )


@theorem
def every_potential_on_a_partly_filled_chain_obeys_hohenberg_kohn():
    """The occupation witnesses prove both claims for all potentials at these fillings."""
    return hohenberg_kohn((1, 2, 1, 3), 1) and hohenberg_kohn((1, 2, 1, 3), 3)


@theorem
def a_chain_without_hopping_can_have_a_degenerate_ground_level():
    """Two isolated sites at zero potential have two one-particle ground states."""
    return (
        _matrices.ground_energy_polynomial(((0, 0), (0, 0))) == (1, 0, 0)
        and not hohenberg_kohn.applies((0,), 1)
        and not hohenberg_kohn.applies((1,), 2)
    )
