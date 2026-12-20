"""Separate the vacuum Teukolsky equation and certify one rotating Kerr mode.

The time and azimuth factor is exp(-i ω t + i m φ). Lengths and times in the
mode calculation are in units of the mass, with G = c = 1. The certificate is
for spin weight s = -2, l = m = 2 and spin a/M = 7/25. It isolates a joint
zero in two complex discs, with one frequency and one separation constant
for both equations. The polar solution is regular at both poles. The radial
solution uses the ingoing horizon exponent and Leaver's outgoing minimal
solution at infinity.

The master equation and the outgoing-wave criterion are inputs from
Cook and Zalutskiy (2014), https://doi.org/10.1103/PhysRevD.90.124021,
equations (2), (28), and (32) through (42), and Leaver (1985),
https://doi.org/10.1098/rspa.1985.0119, equations (15) through (27).
"""

from dataclasses import dataclass as _dataclass
from math import isqrt as _isqrt

from totum.numbers.amplitudes import Amplitude as _Amplitude
from totum.numbers.dimensions import _NONE

_SPIN = exact("7/25")
_HALF_GAP = exact("24/25")
_S = -2
_M = 2


def _angular_row(n, c, eigenvalue):
    return -2 * (n + 1) * (n + 5), n * (n + 5 - 4 * c) + 4 - 6 * c - c * c - eigenvalue, 2 * c * n


def _radial_parameters(p, azimuth, eigenvalue):
    # p = i M ω, azimuth = i m. R = exp(p r) (r-r+)^xi (r-r-)^(eta-alpha) H(x).
    b, a, s = _HALF_GAP, _SPIN, _S
    xi = -s - (2 * (1 + b) * p - a * azimuth) / (2 * b)
    eta = -(2 * (1 - b) * p - a * azimuth) / (2 * b)
    alpha = 1 + 2 * s + xi + eta - 2 * p
    gamma, delta = 1 + s + 2 * eta, 1 + s + 2 * xi
    half_sum = (gamma + delta) / 2
    sigma = (
        eigenvalue
        + (8 - a * a) * p * p
        + b * p * (2 * alpha + gamma - delta)
        + (1 + s - half_sum) * (s + half_sum)
    )
    return (
        xi,
        eta - alpha,
        (
            delta,
            4 * b * p - 2 * alpha + gamma - delta - 2,
            2 * alpha - gamma + 2,
            alpha * (4 * b * p - delta) - sigma,
            alpha * (alpha - gamma + 1),
        ),
    )


def _radial_coefficients(parameters):
    d0, d1, d2, d3, d4 = parameters
    return d0 + 1, d0, d1 + 2, d3, d2 - 3, d4 - d2 + 2


def _radial_row(n, coefficients):
    a1, a0, b1, b0, g1, g0 = coefficients
    return n * (n + a1) + a0, n * (-2 * n + b1) + b0, n * (n + g1) + g0


@theorem
def fourier_separation_of_the_master_equation():
    """The vacuum master residual is minus the sum of the radial and angular residuals.

    Divide out exp(-i ω t + i m φ). In u = cos θ the second-derivative terms
    are -Δ R'' S and -(1-u²) R S''. The first-derivative terms are
    -(s+1) Δ' R' S and 2u R S'. They already separate. The theorem checks the
    two remaining potential terms after multiplying by Δ(1-u²). The
    polynomial identity also holds for complex ω. Division is valid for
    the subextremal Kerr exterior off the axis.
    """
    mass_, a, r, u, s, m, w, eigenvalue = [
        unknown(name) for name in ("M", "a", "r", "u", "s", "m", "omega", "A")
    ]
    side, delta = 1 - u**2, r**2 - 2 * mass_ * r + a**2
    shell = r**2 + a**2
    master_real = (
        -(shell**2 - delta * a**2 * side) * w**2 * side
        + 4 * mass_ * a * r * w * m * side
        - (a**2 * side - delta) * m**2
        + (s**2 * u**2 - s * side) * delta
    )
    master_imag = -2 * s * side * (a * (r - mass_) * m - (mass_ * (r**2 - a**2) - r * delta) * w)
    k = shell * w - a * m
    lam = eigenvalue + a**2 * w**2 - 2 * a * m * w
    radial_real = side * (k**2 - lam * delta)
    radial_imag = s * side * (-2 * (r - mass_) * k + 4 * w * r * delta)
    angular_real = delta * (
        side * ((a * w * u) ** 2 - 2 * a * w * s * u + s + eigenvalue) - (m + s * u) ** 2
    )
    # The angular contribution from the two imaginary coefficients of the
    # master first derivatives is real after Fourier substitution.
    master_real = master_real + 2 * s * delta * (u * m + a * u * w * side)
    return show(master_real == -radial_real - angular_real) and show(master_imag == -radial_imag)


@theorem
def the_angular_series_obeys_the_separated_equation():
    """Factor exp(c u) (1+u)² from the s = -2, m = 2 angular equation.

    The remaining equation has polynomial coefficients in x = 1+u. The
    coefficient checks identify the contributions to x^n
    from the series coefficients at n+1, n and n-1.
    """
    x, c, eigenvalue, n = [unknown(name) for name in ("x", "c", "A", "n")]
    u = x - 1
    side = x * (2 - x)
    # The logarithmic derivative of exp(c u) x² is c+2/x.
    tangent = 2 * (2 - x) * (c * x + 2) - 2 * u
    # Multiply the transformed zeroth coefficient by x²(2-x) before contracting.
    constant_scaled = (
        side * (2 - x) * ((c * x + 2) ** 2 - 2)
        - 2 * u * (c * x + 2) * side
        + (c**2 * u**2 + 4 * c * u - 2 + eigenvalue) * x * side
        - (2 - 2 * u) ** 2 * x
    )
    beta_constant = eigenvalue + 6 * c + c**2 - 4
    alpha, beta, gamma = _angular_row(n, c, eigenvalue)
    return (
        show(constant_scaled == x * side * (beta_constant - 2 * c * x))
        and show(tangent == 10 + (4 * c - 6) * x - 2 * c * x**2)
        and show(-alpha == 2 * (n + 1) * n + 10 * (n + 1))
        and show(-beta == -n * (n - 1) + (4 * c - 6) * n + beta_constant)
        and show(-gamma == -2 * c * (n - 1) - 2 * c)
    )


@theorem
def the_radial_series_obeys_the_separated_equation():
    """Check the radial change of variable and all three recurrence coefficients.

    Use r in mass units, x = (r-r+)/(r-r-), and the prefactor in
    _radial_parameters. Its logarithmic derivative and its slope give the
    lower-order terms after differentiation. The checked equations clear the
    positive distance factors on the open exterior. The resulting operator
    is x(1-x)² H'' + (D0+D1x+D2x²) H' + (D3+D4x) H.
    """
    p, azimuth, eigenvalue, r, n = [unknown(name) for name in ("p", "j", "A", "r", "n")]
    b, a, s = _HALF_GAP, _SPIN, _S
    xi, nu, parameters = _radial_parameters(p, azimuth, eigenvalue)
    d0, d1, d2, d3, d4 = parameters
    h, k = r - (1 + b), r - (1 - b)
    delta = h * k
    # q is Δ times the logarithmic derivative of the radial prefactor.
    q = p * delta + xi * k + nu * h
    k_fourier = (r**2 + a**2) * p - a * azimuth
    potential_scaled = (
        -(k_fourier**2)
        - 2 * s * (r - 1) * k_fourier
        + delta * (4 * s * p * r - eigenvalue + a**2 * p**2 - 2 * a * p * azimuth)
    )
    alpha, beta, gamma = _radial_row(n, _radial_coefficients(parameters))
    gap = 2 * b
    horizon_k = 2 * (1 + b) * p - a * azimuth
    return (
        show(delta == r**2 - 2 * r + a**2)
        and show(delta * gap**2 == h * k * (k - h) ** 2)
        # The ingoing indicial root and the outgoing power after factoring exp(p r).
        and show(gap * (xi + s) == -horizon_k)
        and show(gap**2 * xi * (xi + s) == horizon_k * (horizon_k + s * gap))
        and show(xi + nu == -1 - 2 * s + 2 * p)
        and show(
            (2 * b) * (-2 * h + (s + 1) * (h + k) + 2 * q) == d0 * k**2 + d1 * h * k + d2 * h**2
        )
        and show(
            k * (partial(q, r) * delta + s * (h + k) * q + q**2 + potential_scaled)
            == (d3 * k + d4 * h) * delta
        )
        and show(alpha == (n + 1) * (n + d0))
        and show(beta == -2 * n * (n - 1) + d1 * n + d3)
        and show(gamma == (n - 1) * (n - 2) + d2 * (n - 1) + d4)
    )


# A disc carries integer coordinates and an outward radius on a fixed decimal grid.
# Products add the cross terms of the radii. Inversion maps a disc avoiding zero
# to a disc with center conjugate(z)/(|z|²-r²) and radius r/(|z|²-r²).
_GRID = 10**32
_FAILURE = "could not certify a coupled Kerr mode"


def _ceil_div(numerator, denominator):
    return -(-numerator // denominator)


@_dataclass(frozen=True)
class _Disc:
    re: int
    im: int
    radius: int

    @classmethod
    def of(cls, re, im=0, radius=0):
        x, y = re * _GRID, im * _GRID
        u, v = x // 1, y // 1
        return cls(u, v, -(-(radius * _GRID + (x - u) + (y - v)) // 1))

    @property
    def norm(self):
        return _isqrt(self.re**2 + self.im**2) + 1

    @property
    def upper(self):
        return (self.norm + self.radius) / _GRID

    def __neg__(self):
        return _Disc(-self.re, -self.im, self.radius)

    def __add__(self, other):
        z = other if isinstance(other, _Disc) else _Disc.of(other)
        return _Disc(self.re + z.re, self.im + z.im, self.radius + z.radius)

    __radd__ = __add__

    def __sub__(self, other):
        return self + -other

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if isinstance(other, int):
            return _Disc(self.re * other, self.im * other, self.radius * abs(other))
        z = other if isinstance(other, _Disc) else _Disc.of(other)
        u, du = divmod(self.re * z.re - self.im * z.im, _GRID)
        v, dv = divmod(self.re * z.im + self.im * z.re, _GRID)
        error = self.norm * z.radius + z.norm * self.radius + self.radius * z.radius
        return _Disc(u, v, _ceil_div(error + du + dv, _GRID))

    __rmul__ = __mul__

    def reciprocal(self):
        divisor = self.re**2 + self.im**2 - self.radius**2
        if divisor <= 0:
            raise ChemError(_FAILURE + " (a continued-fraction denominator may vanish)")
        u, du = divmod(self.re * _GRID**2, divisor)
        v, dv = divmod(-self.im * _GRID**2, divisor)
        return _Disc(u, v, _ceil_div(self.radius * _GRID**2 + du + dv, divisor))

    def __truediv__(self, other):
        z = other if isinstance(other, _Disc) else _Disc.of(other)
        return self * z.reciprocal()


_I = _Disc.of(0, 1)
_N_ANGULAR = 32
_RADIAL_SCALE = 64
_N_RADIAL = _RADIAL_SCALE**2 - 1
_Q = _Disc.of(exact("-0.805"), exact("0.992"))
_DELTA = exact("2/5")


def _angular_seed(c, eigenvalue):
    # For n >= 32 and |r_(n+1)| <= 1/(n+1), the real part of β is at least
    # n²+4n-3 and |alpha r_(n+1)| <= 2(n+5). Thus |beta+alpha*r| >= n² and the map
    # takes the next disc into |r_n| <= 1/n. Its Lipschitz bound
    # |alpha*gamma|/n⁴ <= (n+1)(n+5)/n³ is less than 1/2.
    if c.upper > 1 / 4 or (4 - 6 * c - c * c - eigenvalue).upper > 3:
        raise ChemError(_FAILURE + " (the angular tail could not be bounded)")
    return _Disc.of(0, radius=1 / (_N_ANGULAR + 1))


def _radial_seed(coefficients):
    # For n >= 64² put x=1/sqrt(n), C=1+qx, and |r_n-C| <= δx.
    # The normalized coefficients are a=1+a1*x²+a0*x⁴, b=-2+... and g=1+...
    a1, a0, b1, b0, g1, g0 = coefficients
    x = 1 / _RADIAL_SCALE
    q, width = _Q, _DELTA
    h, size = -q.re / _GRID, q.upper
    a_error = a1.upper + a0.upper * x**2
    g_error = g1.upper + g0.upper * x**2
    # The center drift between n and n+1 is at most |q| x³/2.
    drift = (1 + a_error * x**2) * size / 2
    # |b + a r_(n+1)| >= 1 + lower*x, using its negative real part.
    d_error = (a1 + b1).upper + (a0 + b0).upper * x**2 + a_error * (size + width) * x + drift * x
    lower = h - width - d_error * x
    # |Ca| <= 1 - h*x + (|q|²/2 + a_error)*x², since |C| <= 1.
    center_error = size**2 / 2 + a_error
    # Bound |g + b C + a C²|/x² by its polynomial in x with absolute coefficients.
    residual = (
        (q * q + a1 + b1 + g1).upper
        + (q * (2 * a1 + b1)).upper * x
        + (a0 + b0 + g0 + a1 * q * q).upper * x**2
        + (q * (2 * a0 + b0)).upper * x**3
        + (a0 * q * q).upper * x**4
    )
    # Subtract C from -g/(b+a r_next). Inclusion follows by comparing the
    # numerator to δ*x*(1+lower*x). The last inequality bounds the numerator
    # |ag| of the derivative by 1+lower*x, giving Lipschitz <= 1/(1+lower*x).
    if (
        h <= 0
        or h <= size**2 * x / 2
        or lower <= 0
        or residual + drift * x >= width * (lower + h - center_error * x)
        or (a_error + g_error + a_error * g_error * x**2) * x >= lower
        or h <= width + size**2 * x / 2
    ):
        raise ChemError(_FAILURE + " (the outgoing radial tail could not be bounded)")
    return 1 + q * x + _Disc.of(0, radius=width * x)


def _mismatch(row, last, tail):
    # r_n = a_n/a_(n-1). Backward error vanishes as the starting index
    # tends to infinity. In the radial tail the product of the Lipschitz
    # factors vanishes since sum 1/sqrt(n) diverges. The uniform limit is
    # holomorphic in the two inputs, including after the finite descent.
    # At a zero of the mismatch, a_0=1 and a_n=r_n*a_(n-1) solve the
    # recurrence including row zero. The angular ratios are at most 1/n
    # in modulus, giving an entire series. The radial ratios are at most
    # 1-constant/sqrt(n), so the series coefficients decay exponentially
    # in sqrt(n), selecting the minimal solution in Leaver's criterion.
    for n in range(last, 0, -1):
        a, b, g = row(n)
        tail = -g / (b + a * tail)
    a, b, _ = row(0)
    return b + a * tail


# Rounded inverse Jacobian at the candidate. The checker uses this only
# as a preconditioner, and checks its invertibility and the contraction.
_INVERSE = (
    (_Disc.of(exact("-.00119"), exact("-.04936")), _Disc.of(exact("-.02021"), exact(".03934"))),
    (_Disc.of(exact("-1.02705"), exact(".01292")), _Disc.of(exact("-.03149"), exact("-.01566"))),
)


def _preconditioned(p, eigenvalue, radius):
    p, eigenvalue = p + _Disc.of(0, radius=radius), eigenvalue + _Disc.of(0, radius=radius)
    c = -_I * _SPIN * p
    # At c=0 the first two eigenvalues for s=-2, m=2 are 4 and 10. The
    # multiplication perturbation has norm <= |c|²+4|c|, so the circle
    # |A-4|=3 separates the l=2 branch all the way along the straight
    # homotopy from 0 to c (resolvent Neumann series and Riesz projection).
    if (eigenvalue - 4).upper >= 3 or c.upper**2 + 4 * c.upper >= 3:
        raise ChemError(_FAILURE + " (the angular branch is outside its isolating circle)")
    parameters = _radial_parameters(p, _M * _I, eigenvalue)[2]
    d0 = parameters[0]
    if p.re <= p.radius or p.im <= p.radius or abs(d0.im) <= d0.radius:
        raise ChemError(_FAILURE + " (the frequency or horizon exponent is outside range)")
    coefficients = _radial_coefficients(parameters)
    angular = _mismatch(
        lambda n: _angular_row(n, c, eigenvalue), _N_ANGULAR, _angular_seed(c, eigenvalue)
    )
    radial = _mismatch(
        lambda n: _radial_row(n, coefficients), _N_RADIAL, _radial_seed(coefficients)
    )
    return tuple(left * angular + right * radial for left, right in _INVERSE)


_FREQUENCY = amplitude(exact(".41584134979653890789774572"), exact("-.08786383392378300100697891"))
_EIGENVALUE = amplitude(exact("3.67989965886183826022219547"), exact(".06987588428424870895270860"))
_MODE_RADIUS = exact("1e-12")


def certify_quadrupole(frequency=_FREQUENCY, separation=_EIGENVALUE):
    """Return bounded (M ω, A) for the s=-2, l=m=2 Kerr mode at a/M=7/25.

    Optional exact unitless amplitudes give the centers for the two discs,
    each of radius 10^-12. The defaults select the damped mode near
    M ω = 0.41584135 - 0.08786383 i. The check encloses exactly one joint
    zero of the angular and radial conditions in the discs. A proposed
    center without a certificate raises ChemError.
    """
    for z in (frequency, separation):
        if not isinstance(z, _Amplitude) or any(
            q.dimension != _NONE or q.error or q.measured for q in (z.re, z.im)
        ):
            raise ChemError("the Kerr centers must be exact, unitless amplitudes")

    p = _Disc.of(-frequency.im.value, frequency.re.value)
    a = _Disc.of(separation.re.value, separation.im.value)
    # Enclose G=YF and its derivatives, then check T(z)=z-G(z) by Banach.
    # On the inner half of the large polydisc, Cauchy's estimate bounds
    # every second partial by 8 max|G|/R². A forward secant of step h
    # therefore has error at most h/2 times that bound. Moving its base
    # point from the center to the small disc adds at most 2*radius times it.
    radius, outer, step = _MODE_RADIUS, exact("1e-5"), exact("1e-11")
    center = _preconditioned(p, a, 0)
    if max(z.upper for z in center) >= radius:
        raise ChemError(_FAILURE + " (center displacement exceeds the radius)")
    (x, y), (u, v) = _INVERSE
    determinant = x * v - y * u
    if determinant.norm - 1 <= determinant.radius:
        raise ChemError(_FAILURE + " (the preconditioner may be singular)")
    boundary = _preconditioned(p, a, outer)
    p_shift = _preconditioned(p + step, a, 0)
    a_shift = _preconditioned(p, a + step, 0)
    for i in range(2):
        dp, da = (p_shift[i] - center[i]) / step, (a_shift[i] - center[i]) / step
        hessian = 8 * boundary[i].upper / outer**2
        contraction = (int(i == 0) - dp).upper + (int(i == 1) - da).upper
        contraction += 2 * (step / 2 + 2 * radius) * hessian
        if contraction >= 1 or center[i].upper + contraction * radius >= radius:
            raise ChemError(_FAILURE + " (the joint root inclusion failed)")

    def bound(z):
        return amplitude(*[Quantity.bounded(q.value, _NONE, radius) for q in (z.re, z.im)])

    return bound(frequency), bound(separation)


@theorem
def the_rotating_quadrupole_has_a_coupled_mode():
    """A regular angular solution and ingoing/outgoing radial solution share one root."""
    frequency, separation = certify_quadrupole()
    return frequency.re > 0 and frequency.im < 0 and separation.re > 3
