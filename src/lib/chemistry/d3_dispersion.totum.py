"""Pairwise D3 dispersion with Becke-Johnson damping for finite H, C, N, O systems.

Grimme et al., J. Chem. Phys. 132, 154104 (2010), use a smooth coordination number to
interpolate C6 between tabulated reference environments. Grimme, Ehrlich and Goerigk,
J. Comput. Chem. 32, 1456 (2011), use rational damping for the C6 and C8 energies.
Here the published PBE and PBE0 parameters are used with the two-body correction.
Energies are in hartrees and coordinates are in Bohr radii.
"""

from fractions import Fraction as _Fraction

# Use the 2022 CODATA central value for unit conversion: the middle of the bounds of the
# measured Bohr radius, which differs from 5.29177210544e-11 m by under one part in 1e48.
_ANGSTROM_IN_BOHR = exact("1e-10") / use("constants").bohr_radius_codata.value
# Pyykko and Atsumi, Chem. Eur. J. 15, 188 (2009), scaled by 4/3 for D3.
_COVALENT = {
    atom: exact(radius) * 4 / 3 * _ANGSTROM_IN_BOHR
    for atom, radius in ((H, "0.32"), (C, "0.75"), (N, "0.71"), (O, "0.63"))
}
# Radial moments from s-dftd3 v1.3.0, src/dftd3/data/r4r2.f90.
_Q = {
    atom: sqrt(exact(moment) * sqrt(z) / 2)
    for atom, z, moment in ((H, 1, "8.0589"), (C, 6, "7.8715"), (N, 7, "5.5588"), (O, 8, "4.7566"))
}
# s8, a1, a2, from Grimme, Ehrlich and Goerigk (2011). s6 is 1 for both.
_DAMPING = {
    "pbe": tuple(map(exact, ("0.7875", "0.4289", "4.4407"))),
    "pbe0": tuple(map(exact, ("1.2177", "0.4145", "4.8593"))),
}

# Coordination numbers and C6 coefficients from s-dftd3 v1.3.0, src/dftd3/reference.f90.
_REFERENCES = {
    H: tuple(map(exact, ["0.9118", "0.0000"])),
    C: tuple(map(exact, ["0.0000", "0.9868", "1.9985", "2.9987", "3.9844"])),
    N: tuple(map(exact, ["0.0000", "0.9944", "2.0143", "2.9903"])),
    O: tuple(map(exact, ["0.0000", "0.9925", "1.9887"])),
}
_C6 = {
    (H, H): (
        "3.0267 4.7379",
        "4.7379 7.5916",
    ),
    (C, H): (
        "12.1402 19.2653",
        "11.3932 18.0575",
        "9.4203 14.7623",
        "8.821 13.7992",
        "7.3662 11.3299",
    ),
    (C, C): (
        "49.113 46.0681 37.8419 35.4129 29.283",
        "46.0681 43.2452 35.5219 33.254 27.5206",
        "37.8419 35.5219 29.3602 27.5063 22.9517",
        "35.4129 33.254 27.5063 25.7809 21.5377",
        "29.283 27.5206 22.9517 21.5377 18.2067",
    ),
    (N, H): (
        "8.7171 13.5164",
        "8.1417 12.598",
        "7.661 11.8214",
        "6.7746 10.3987",
    ),
    (N, C): (
        "34.8146 32.7009 27.1704 25.4799 21.4199",
        "32.4848 30.541 25.3827 23.8136 20.0468",
        "30.5305 28.6938 23.8965 22.4279 18.9172",
        "26.9351 25.3318 21.1488 19.8669 16.8169",
    ),
    (N, N): (
        "25.2685 23.6295 22.2794 19.7707",
        "23.6295 22.1241 20.8501 18.518",
        "22.2794 20.8501 19.6768 17.4928",
        "19.7707 18.518 17.4928 15.5817",
    ),
    (O, H): (
        "6.718 10.2371",
        "6.0575 9.1812",
        "5.3717 8.0848",
    ),
    (O, C): (
        "26.5929 25.0097 20.9597 19.6943 16.7544",
        "23.912 22.5178 18.9034 17.775 15.1751",
        "21.1428 19.909 16.7855 15.8009 13.5525",
    ),
    (O, N): (
        "19.6546 18.4128 17.4093 15.5249",
        "17.7698 16.6775 15.7631 14.0793",
        "15.8364 14.86 14.0807 12.6077",
    ),
    (O, O): (
        "15.5059 14.0764 12.6277",
        "14.0764 12.8161 11.5009",
        "12.6277 11.5009 10.3708",
    ),
}
_C6 = {pair: [tuple(map(exact, row.split())) for row in rows] for pair, rows in _C6.items()}


def _weights(atom, coordination):
    """Normalize the Gaussian weights of the coordination references for this atom."""
    squares = [(coordination - reference) ** 2 for reference in _REFERENCES[atom]]
    # The common exponent cancels. Subtract one near the maximum weight to keep the
    # largest weight close to one even far from every reference environment.
    least = min(square.value for square in squares)
    weights = [exp(-4 * (square - least)) for square in squares]
    total = sum(weights)
    return [weight / total for weight in weights]


def _c6(one, other, left, right):
    """The pair coefficient interpolated in both coordination numbers."""
    if (one, other) not in _C6:
        one, other, left, right = other, one, right, left
    return sum(
        a * b * c6
        for a, row in zip(left, _C6[one, other], strict=True)
        for b, c6 in zip(right, row, strict=True)
    )


def energy(atoms, functional):
    """D3(BJ) pair energy for (element, (x, y, z)) entries and functional 'pbe' or 'pbe0'."""
    if not isinstance(functional, str) or functional not in _DAMPING:
        raise ChemError("give 'pbe' or 'pbe0' for D3(BJ)")
    s8, a1, a2 = _DAMPING[functional]
    try:
        atoms = [(atom, tuple(place)) for atom, place in atoms]
    except (TypeError, ValueError) as error:
        raise ChemError("give an element and a position for each D3(BJ) atom") from error
    for atom, place in atoms:
        if atom not in (H, C, N, O):
            raise ChemError("D3(BJ) uses atoms of H, C, N, and O")
        if len(place) != 3 or any(
            not isinstance(x, int | _Fraction) or isinstance(x, bool) for x in place
        ):
            raise ChemError("give three exact coordinates in Bohr radii for each D3(BJ) atom")

    counts = [quantity("0")] * len(atoms)
    pairs = []
    for i, (one, at) in enumerate(atoms):
        for j, (other, there) in enumerate(atoms[:i]):
            square = sum((x - y) ** 2 for x, y in zip(at, there, strict=True))
            if not square:
                raise ChemError("give each D3(BJ) atom a different place")
            ratio = (_COVALENT[one] + _COVALENT[other]) / sqrt(square)
            share = 1 / (1 + exp(16 * (1 - ratio)))
            counts[i] += share
            counts[j] += share
            pairs.append((i, j, square))

    weights = [_weights(atom, count) for (atom, _), count in zip(atoms, counts, strict=True)]
    total = exact(0)
    for i, j, square in pairs:
        one, other = atoms[i][0], atoms[j][0]
        ratio = 3 * _Q[one] * _Q[other]  # C8/C6
        radius = a1 * sqrt(ratio) + a2
        c6 = _c6(one, other, weights[i], weights[j])
        total -= c6 * (1 / (square**3 + radius**6) + s8 * ratio / (square**4 + radius**8))
    return total


@theorem
def rational_damping_agrees_with_simple_dftd3():
    """Four unlike atoms check all reference tables against simple-dftd3 1.7.0.

    The reference uses the same geometry in Bohr radii, with its three-body term disabled.
    """
    atoms = [(H, (0, 0, 0)), (C, (0, 0, 2)), (N, (0, 3, 2)), (O, (3, 3, 2))]
    return all(
        abs(energy(atoms, rule) - exact(reference)) < exact("1e-11")
        for rule, reference in (
            ("pbe", "-0.0015865616050390625"),
            ("pbe0", "-0.001294987795196502"),
        )
    )
