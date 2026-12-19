"""Torque-free rotation about a rigid body's centre of mass.

The inertia tensor takes angular velocity to angular momentum. In a right-handed basis of
principal axes it is diagonal, and the diagonal entries are the principal moments. Every real
symmetric inertia tensor has such a basis. The equations use this basis even when it turns in
space.
"""

_mechanics = use("mechanics")
_length = quantity("1 m")
_inertia = quantity("1 kg m^2")
_frequency = quantity("1 s^-1")
_i = unknown("I_1", unit="kg m^2")
_j = unknown("I_2", unit="kg m^2")
_k = unknown("I_3", unit="kg m^2")
_x = unknown("omega_1", unit="s^-1")
_y = unknown("omega_2", unit="s^-1")
_z = unknown("omega_3", unit="s^-1")
_a = unknown("alpha_1", unit="s^-2")
_b = unknown("alpha_2", unit="s^-2")
_c = unknown("alpha_3", unit="s^-2")
_weighted_force = unknown("weighted_force", unit="N")


def inertia_tensor(particles):
    """Return the symmetric inertia matrix for positive point masses about a common origin.

    Each pair gives a mass and three Cartesian coordinates relative to the origin. For the free
    rotation laws take the origin at the centre of mass.
    """
    rows = [[0 * _inertia for _ in range(3)] for _ in range(3)]
    for mass_, position in particles:
        if mass_ <= quantity("0 kg") or len(position) != 3:
            raise ChemError("give a positive mass and three length coordinates for each particle")
        x, y, z = position
        moments = (
            (y**2 + z**2, -x * y, -x * z),
            (-x * y, x**2 + z**2, -y * z),
            (-x * z, -y * z, x**2 + y**2),
        )
        for axis in range(3):
            for other in range(3):
                rows[axis][other] += mass_ * moments[axis][other]
    return Matrix(rows)


def _physical_moments(i, j, k):
    """The three moments are positive and each is at most the sum of the other two."""
    return i > 0, j > 0, k > 0, i <= j + k, j <= i + k, k <= i + j


def _euler_range(i, j, k, y, z, a):
    """The principal moments are positive and obey the triangle inequalities."""
    return _physical_moments(i, j, k)


# Diagonal entries of the second moment tensor sum in pairs to the principal moments.
_Syy = (_i + _k - _j) / 2
_Szz = (_i + _j - _k) / 2
_euler_at_rest = [
    _i == 2 * _inertia,
    _j == 3 * _inertia,
    _k == 4 * _inertia,
    _y == 0,
    _z == 0,
    _a == 0,
    _weighted_force == 0,
]


@law(
    when=_euler_range,
    over=(_i, _j, _k, _y, _z, _a),
    context=(_weighted_force,),
    from_=[
        (_mechanics.newton_second, (_weighted_force, _Syy / _length**2, _length * (_a + _y * _z))),
        (_mechanics.newton_second, (_weighted_force, _Szz / _length**2, _length * (-_a + _y * _z))),
    ],
    example=_euler_at_rest,
    agreement=True,
)
def euler_axis(i, j, k, y, z, a):
    """The free-body Euler equation about one axis is I₁ α₁ = (I₂ - I₃) ω₂ ω₃.

    The first axis and its two cyclic successors form a right-handed principal frame. The
    principal moments are positive and each is at most the sum of the other two. The body
    is rigid, the origin is its centre of mass, and the total torque there vanishes.

    For a particle at r, the acceleration relative to the centre is
    `alpha cross r + omega cross (omega cross r)`.
    Newton's second law gives Σ y F_z = S_yy (α₁ + ω₂ ω₃) and
    Σ z F_y = S_zz (-α₁ + ω₂ ω₃), where S_yy = Σ m y² and S_zz = Σ m z². Mixed second
    moments vanish in the principal frame. The force times length sums are equal because the
    first component of torque is zero. The two named Newton premises express those weighted
    sums after dividing each side by one metre.
    """
    return i * a, (j - k) * y * z


def _rotation_range(i, j, k, x, y, z, a, b, c):
    """The principal moments are positive and obey the triangle inequalities."""
    return _physical_moments(i, j, k)


_rotation = (_i, _j, _k, _x, _y, _z, _a, _b, _c)


def _weighted_force_for(i, j, k, y, z, a):
    """Bind the common weighted force using its first Newton expression."""
    return (i + k - j) * (a + y * z) / (2 * _length)


_first_axis = (euler_axis, (_i, _j, _k, _y, _z, _a, _weighted_force_for(_i, _j, _k, _y, _z, _a)))
_second_axis = (euler_axis, (_j, _k, _i, _z, _x, _b, _weighted_force_for(_j, _k, _i, _z, _x, _b)))
_third_axis = (euler_axis, (_k, _i, _j, _x, _y, _c, _weighted_force_for(_k, _i, _j, _x, _y, _c)))
_euler_equations = [_first_axis, _second_axis, _third_axis]
_rotation_at_rest = [*_euler_at_rest[:-1], _x == 0, _b == 0, _c == 0]


@law(when=_rotation_range, over=_rotation, from_=_euler_equations, example=_rotation_at_rest)
def rotational_energy_is_constant(i, j, k, x, y, z, a, b, c):
    """The free body's rotational kinetic energy has zero time derivative.

    The principal moments are positive and each is at most the sum of the other two.
    The Euler equations cancel the three terms in the derivative of Σ Iᵢ ωᵢ² / 2.
    """
    return i * x * a + j * y * b + k * z * c == 0


@law(
    when=_euler_range,
    over=(_i, _j, _k, _y, _z, _a),
    from_=[_first_axis],
    example=_euler_at_rest[:-1],
)
def spatial_angular_momentum_is_constant(i, j, k, y, z, a):
    """One principal-frame component of the spatial angular momentum derivative is zero.

    The principal moments are positive and each is at most the sum of the other two.
    The derivative has a body-frame term I₁ α₁ and a basis-rotation term
    ω₂ (I₃ ω₃) - ω₃ (I₂ ω₂). Applying this law about each cyclic axis makes the
    entire derivative zero in space.
    """
    return i * a + y * (k * z) - z * (j * y) == 0


def _middle_axis_range(i, j, k, y, first_slope, third_slope):
    """The principal moments are positive, strictly increasing, and k ≤ i + j. Spin is nonzero."""
    return i > 0, j > i, k > j, k <= i + j, y**2 > 0


_middle_example = [
    _i == 2 * _inertia,
    _j == 3 * _inertia,
    _k == 4 * _inertia,
    _y == _frequency,
    _a == -(_frequency**2) / 2,
    _c == -(_frequency**2) / 4,
]


@law(
    when=_middle_axis_range,
    over=(_i, _j, _k, _y, _a, _c),
    from_=[
        (
            euler_axis,
            (_i, _j, _k, _y, _frequency, _a, _weighted_force_for(_i, _j, _k, _y, _frequency, _a)),
        ),
        (
            euler_axis,
            (_k, _i, _j, _frequency, _y, _c, _weighted_force_for(_k, _i, _j, _frequency, _y, _c)),
        ),
    ],
    example=_middle_example,
)
def transverse_slope_product(i, j, k, y, first_slope, third_slope):
    """The product of transverse Euler slopes times the two transverse moments.

    Moments are positive and strictly increasing, with the largest at most the sum of
    the others, and spin is nonzero. Slopes are rates at a unit transverse perturbation.
    """
    return i * k * first_slope * third_slope == (k - j) * (j - i) * (y * _frequency) ** 2


@law(
    when=_middle_axis_range,
    over=(_i, _j, _k, _y, _a, _c),
    from_=[transverse_slope_product],
    example=_middle_example,
)
def intermediate_axis_is_unstable(i, j, k, y, first_slope, third_slope):
    """Steady nonzero spin about the middle of three distinct principal moments is unstable.

    Moments are positive and strictly increasing, with the largest at most the sum of the
    others. Linearizing Euler at (0, ω₂, 0) leaves a zero middle row and a transverse block
    with zero diagonal. Its off-diagonal entries, in inverse seconds, are the two supplied
    `slope` values divided by one inverse second. The Euler rates are linear in a single
    transverse perturbation, so the slopes are the rates at a unit transverse perturbation.
    The product is strictly positive, making the eigenvalues opposite real square roots.
    The positive one implies local instability by the linearization theorem, including when
    the growth rate is irrational. Sorting the principal frame covers every tensor with
    three distinct moments. The certificate checks the sign without computing a square root.
    """
    return i * k * first_slope * third_slope > 0


def intermediate_axis_growth_squared(i, j, k, y):
    """Return the square of the positive growth rate for steady spin about the middle axis."""
    zero_slope = 0 * _frequency**2
    if not intermediate_axis_is_unstable.applies(i, j, k, y, zero_slope, zero_slope):
        raise ChemError("give three increasing physical moments and nonzero middle-axis spin")
    return (k - j) * (j - i) * y**2 / (i * k)


@theorem
def a_free_body_keeps_its_energy_and_angular_momentum():
    """A synthetic triaxial body follows the three Euler equations at a given state."""
    i, j, k = (n * _inertia for n in (2, 3, 4))
    x, y, z = (n * _frequency for n in (2, 3, 5))
    a, b, c = (exact(n) * _frequency**2 for n in ("-15/2", "20/3", "-3/2"))
    return (
        euler_axis(i, j, k, y, z, a)
        and euler_axis(j, k, i, z, x, b)
        and euler_axis(k, i, j, x, y, c)
        and not euler_axis.applies(0 * i, j, k, y, z, a)
        and not euler_axis.applies(i, j, 2 * k, y, z, a)
        and rotational_energy_is_constant(i, j, k, x, y, z, a, b, c)
        and not rotational_energy_is_constant.applies(0 * i, j, k, x, y, z, a, b, c)
        and spatial_angular_momentum_is_constant(i, j, k, y, z, a)
        and spatial_angular_momentum_is_constant(j, k, i, z, x, b)
        and spatial_angular_momentum_is_constant(k, i, j, x, y, c)
        and not spatial_angular_momentum_is_constant.applies(0 * i, j, k, y, z, a)
    )


@theorem
def an_irrational_growth_rate_still_makes_the_middle_axis_unstable():
    """Moments 2, 3, and 4 give a squared growth rate of 1/8 for unit spin."""
    i, j, k = (n * _inertia for n in (2, 3, 4))
    a, c = -(_frequency**2) / 2, -(_frequency**2) / 4
    return (
        transverse_slope_product(i, j, k, _frequency, a, c)
        and intermediate_axis_is_unstable(i, j, k, _frequency, a, c)
        and intermediate_axis_growth_squared(i, j, k, _frequency) == _frequency**2 / 8
        and not transverse_slope_product.applies(i, j, k, 0 * _frequency, a, c)
        and not intermediate_axis_is_unstable.applies(i, j, k, 0 * _frequency, a, c)
        and not intermediate_axis_is_unstable.applies(j, j, k, _frequency, a, c)
    )
