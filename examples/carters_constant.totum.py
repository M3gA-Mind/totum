"""Find Carter's constant from the affine geodesic rates of a rotating black hole.

The example uses mass 2 and spin 1 inside the subextremal exterior chart, with r > 4
and -1 < u < 1. The library proves conservation for arbitrary subextremal mass and spin.
"""

_geodesics = use("geodesics")


# Prints:
#
#     Q + L^2 = (1 - u^2) p_u^2 + L^2 / (1 - u^2) - u^2 (E^2 + shell)
#     E = -p_t, L = p_phi, shell = g^ab p_a p_b
@main
def find_carters_constant():
    """Find the invariant and print it in terms of the known mass shell."""
    u = unknown("u", above=-1, below=1)
    coordinates = (unknown("t"), unknown("r", above=4), u, unknown("phi"))
    momenta = tuple(unknown("p_" + n) for n in ("t", "r", "u", "phi"))
    _, _, _, p_phi = momenta

    (found,) = _geodesics.discover_carters_constant(2, 1, coordinates, momenta)
    angular = _geodesics.carters_constant(2, 1, coordinates, momenta) + p_phi**2
    # The search can choose either overall sign.
    if not (found == angular).holds():
        found = -found
    if not (found == angular).holds():
        raise ChemError("the search did not recover Carter's angular invariant")
    print("Q + L^2 = (1 - u^2) p_u^2 + L^2 / (1 - u^2) - u^2 (E^2 + shell)")
    print("E = -p_t, L = p_phi, shell = g^ab p_a p_b")
