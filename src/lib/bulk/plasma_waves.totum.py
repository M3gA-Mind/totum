"""How a collisionless distribution moves, and how a conducting fluid carries waves.

Vlasov transports a distribution in position and velocity. Ideal MHD models a fluid
on scales large compared with microscopic plasma scales, with negligible resistive
diffusion. The two pictures give different waves: electron density oscillations and
low-frequency waves of the fluid and its magnetic field.
"""

_constants = use("constants")
_counting = use("counting")
_mu = _constants.vacuum_permeability
_MHD = "Fitzpatrick, Plasma Physics, https://farside.ph.utexas.edu/teaching/plasma/lectures1/node107.html"
_KINETIC = "Fitzpatrick, Plasma Physics, https://farside.ph.utexas.edu/teaching/plasma/Plasmahtml/node90.html"


def _positive_mass(time_slope, stream, force_slope, mass):
    """The species has strictly positive particle mass."""
    return mass > 0 * mass


@law(when=_positive_mass, source=_KINETIC)
def vlasov(time_slope, stream, force_slope, mass):
    """The collisionless phase-space density is constant along the particle motion.

    Use the partial time derivative of the distribution, v dot grad_x f, and
    F dot grad_v f, where F is the Lorentz force on one particle. Fields can be
    supplied by Maxwell's equations; the law is the transport part of that system.
    """
    return agrees(mass * (time_slope + stream), -force_slope)


_density, _permeability = unknown("rho", "kg/m^3"), unknown("mu", "N/A^2")
_acceleration = unknown("a", "m/s^2")
_pressure_slope, _tension = unknown("grad_P", "Pa/m"), unknown("B_grad_B", "T^2/m")
_momentum = (_density, _permeability, _acceleration, _pressure_slope, _tension)


def _mhd_matter(density, permeability, acceleration, pressure_slope, tension):
    """Mass density and permeability are strictly positive."""
    return density > 0, permeability > 0


@law(when=_mhd_matter, over=_momentum, source=_MHD, agreement=True)
def ideal_mhd_momentum(density, permeability, acceleration, pressure_slope, tension):
    """Fluid inertia is balanced by total pressure and magnetic tension.

    Supply one component of material acceleration, grad(p + B²/(2μ)), and
    (B dot grad) B. The permeability is uniform. There are no other body forces.
    """
    return permeability * (density * acceleration + pressure_slope), tension


_induction = tuple(unknown(name, "T/s") for name in ("D_B", "B_grad_u", "B_div_u"))


@law(
    always="The three arguments are components for ideal, perfectly conducting MHD.",
    over=_induction,
    source=_MHD,
    agreement=True,
)
def ideal_mhd_induction(material_field_rate, stretching, compression):
    """The field follows the fluid, grows when stretched, and weakens when expanded.

    Supply one component of D B/Dt, (B dot grad) u, and B div(u).
    """
    return material_field_rate, stretching - compression


def _fluid_density(density, density_rate, divergence, pressure, pressure_rate, gamma, poles):
    """The mass density is positive, the pressure is nonnegative, and gamma exceeds one."""
    return density > 0 * density and pressure >= 0 * pressure and gamma > 1


@law(when=_fluid_density, source=_MHD)
def ideal_mhd_continuity_and_closure(
    density, density_rate, divergence, pressure, pressure_rate, gamma, poles
):
    """Mass is conserved, pressure is adiabatic, and the field has no magnetic poles.

    Density and pressure rates are material derivatives. The two divergences are
    div(u) and div(B), respectively. This closure assumes constant gamma.
    """
    return (
        agrees(density_rate, -density * divergence)
        and agrees(pressure_rate, -gamma * pressure * divergence)
        and agrees(poles, 0 * poles)
    )


_speed, _parallel = unknown("phase_speed", "m/s"), unknown("B_parallel", "T")
_amplitude = unknown("b_over_u", "T s/m")
_slope = quantity("1 s^-1")


def _shear_range(speed, parallel, density, permeability):
    """A uniform ideal-MHD background has positive mass density and permeability."""
    return density > 0, permeability > 0


# For a nonzero transverse mode exp(i(kx - wt)), divide by its velocity
# amplitude and factor out ik. Use any fixed nonzero velocity gradient
# scale to keep the units of the core equations.
@law(
    when=_shear_range,
    over=(_speed, _parallel, _density, _permeability),
    from_=[
        (
            ideal_mhd_momentum,
            (_density, _permeability, -_speed * _slope, 0, _parallel * _amplitude * _slope),
        ),
        (ideal_mhd_induction, (-_speed * _amplitude * _slope, _parallel * _slope, 0)),
    ],
    context=(_amplitude,),
    example=[
        _speed == quantity("2 m/s"),
        _parallel == quantity("2 T"),
        _density == quantity("1 kg/m^3"),
        _permeability == quantity("1 N/A^2"),
        _amplitude == quantity("-1 T s/m"),
    ],
    agreement=True,
)
def alfven_dispersion(speed, parallel, density, permeability):
    """The squared shear Alfvén phase speed is the parallel field squared over μρ.

    This is a small transverse plane wave on a uniform, stationary ideal-MHD background.
    The field component along the wave vector may have either sign or be zero.
    """
    return permeability * density * speed**2, parallel**2


def alfven_speed(field, mass_density):
    """The nonnegative parallel root of the certified shear Alfvén dispersion."""
    if not isinstance(field, Quantity) or field.dimension != quantity("1 T").dimension:
        raise ChemError(f"the field must be a quantity in T or a unit of its kind: it is {field!r}")
    if (
        not isinstance(mass_density, Quantity)
        or mass_density.dimension != quantity("1 kg/m^3").dimension
    ):
        raise ChemError(
            "the mass_density must be a quantity in kg m^-3 or a unit of its kind: "
            f"it is {mass_density!r}"
        )
    if not mass_density > quantity("0 kg/m^3"):
        raise ChemError(f"the mass_density must be above zero: it is {mass_density}")
    return abs(field) / sqrt(_mu * mass_density)


def _magnetosonic_range(speed, sound, alfven, cosine):
    """Sound and Alfvén speeds are nonnegative, and the propagation cosine is in [-1, 1]."""
    _counting.no_truth_values(cosine=cosine)
    return sound >= 0 * sound and alfven >= 0 * alfven and -1 <= cosine <= 1


def magnetosonic_speeds(sound, alfven, cosine):
    """Return the fast and slow magnetosonic phase speeds on a uniform ideal-MHD background."""
    if not _magnetosonic_range(0, sound, alfven, cosine):
        raise ChemError("magnetosonic speeds require nonnegative speeds and a cosine in [-1, 1]")
    sound2, alfven2 = sound**2, alfven**2
    split = sqrt((sound2 - alfven2) ** 2 + 4 * sound2 * alfven2 * (1 - cosine**2))
    fast2 = (sound2 + alfven2 + split) / 2
    # The product of the roots avoids subtracting nearly equal quantities.
    slow = 0 * sound if fast2 == 0 * fast2 else sound * alfven * abs(cosine) / sqrt(fast2)
    return sqrt(fast2), slow


@law(
    when=_magnetosonic_range,
    source=_MHD,
)
def magnetosonic_dispersion(speed, sound, alfven, cosine):
    """The plane-wave compressional modes are the two roots in squared phase speed.

    The background is uniform, stationary ideal MHD with an adiabatic pressure.
    Sound and Alfvén speeds are nonnegative, and the propagation cosine is in [-1, 1].
    Derivation open under #321 following #292: eliminating a nonzero in-plane
    polarization from the linearized MHD equations needs a checked determinant step.
    """
    return agrees(speed**4 + sound**2 * alfven**2 * cosine**2, (sound**2 + alfven**2) * speed**2)


def _long_electron_wave(turning, cold_turning, debye_wave_number):
    """The cold plasma frequency is positive and 0 < k λ_D ≤ 0.1."""
    return cold_turning > 0 * cold_turning and 0 < debye_wave_number <= exact("0.1")


@law(
    when=_long_electron_wave,
    source="Bohm and Gross, Phys. Rev. 75, 1851 (1949), doi:10.1103/PhysRev.75.1851",
)
def bohm_gross(turning, cold_turning, debye_wave_number):
    """The squared Langmuir frequency is ω_p²(1 + 3(k λ_D)²) to leading thermal order.

    Use a collisionless, unmagnetized Maxwellian electron plasma with fixed ions
    and a small electrostatic disturbance. The cold plasma frequency is positive
    and 0 < k λ_D ≤ 0.1. Higher real terms start at order (k λ_D)^4 in ω²/ω_p².
    Derivation open under #321 following #285 and #292: the Vlasov-Poisson
    susceptibility needs a certified velocity integral and asymptotic expansion.
    """
    return agrees(turning**2, cold_turning**2 * (1 + 3 * debye_wave_number**2))


@law(
    when=_long_electron_wave,
    source=_KINETIC,
)
def landau_damping(rate, cold_turning, debye_wave_number):
    """The leading weak-damping rate of a Maxwellian Langmuir wave is negative.

    Use exp(-i ω t), so the rate is Im(ω). The collisionless, unmagnetized electron
    plasma has fixed ions and a small electrostatic disturbance. The cold plasma
    frequency is positive and 0 < k λ_D ≤ 0.1. This is a leading-order asymptotic
    rate, with relative corrections of order (k λ_D)^2.
    Derivation open under #321 following #285: exponential-tail integration does
    not certify analytic continuation around a resonant pole or the remainder.
    """
    x = debye_wave_number
    magnitude = -rate / cold_turning
    if not magnitude > 0:
        return False
    # Compare logarithms so the negative exponential need never be evaluated
    # at wave numbers where its computed interval would include zero.
    return agrees(log(magnitude), log(pi / 8) / 2 - 3 * log(x) - 1 / (2 * x**2) - 3 / 2)


def _pinch_range(integrated_pressure, current, permeability):
    """Integrated excess pressure is nonnegative and permeability is positive."""
    return integrated_pressure >= 0 * integrated_pressure and permeability > 0 * permeability


@law(
    when=_pinch_range,
    source="Bennett, Phys. Rev. 45, 890 (1934), doi:10.1103/PhysRev.45.890",
)
def bennett_pinch(integrated_pressure, current, permeability):
    """A static cylindrical Z pinch balances ∫(p - p_edge) dA = μ I²/(8π).

    The regular, axially uniform column has purely azimuthal magnetic field.
    Current is the total axial current within the boundary, and the pressure
    integral covers that same cross section. Integrated excess pressure is
    nonnegative and permeability is positive.
    Derivation open under #321 following #285: certifying the radial virial
    integral for arbitrary regular profiles requires integration of functions
    with a specified derivative, beyond exhibited closed-form antiderivatives.
    """
    return agrees(8 * pi * integrated_pressure, permeability * current**2)


@theorem
def collisionless_transport_and_adiabatic_compression_obey_their_conservation_laws():
    """A stationary distribution and a compression have the expected local rates."""
    mass = quantity("2 kg")
    stream = quantity("3 s^-1")
    density, pressure = quantity("2 kg/m^3"), quantity("3 Pa")
    divergence, gamma, poles = quantity("-1 s^-1"), exact("5/3"), quantity("0 T/m")
    permeability = quantity("1 N/A^2")
    acceleration, slope, tension = quantity("-2 m/s^2"), quantity("4 Pa/m"), quantity("0 T^2/m")
    # For f = exp((ax - v²/2)/σ²), streaming and force terms are opposite.
    return (
        vlasov(0 * stream, stream, -mass * stream, mass)
        and not vlasov.applies(0 * stream, stream, -mass * stream, -mass)
        and ideal_mhd_momentum(density, permeability, acceleration, slope, tension)
        and not ideal_mhd_momentum.applies(density, -permeability, acceleration, slope, tension)
        and ideal_mhd_continuity_and_closure(
            density, quantity("2 kg/m^3/s"), divergence, pressure, quantity("5 Pa/s"), gamma, poles
        )
        and not ideal_mhd_continuity_and_closure.applies(
            density, quantity("2 kg/m^3/s"), divergence, pressure, quantity("5 Pa/s"), 1, poles
        )
    )


@theorem
def shear_and_compression_have_distinct_modes():
    """At right angles to the field, shear and slow modes stop but the fast mode propagates."""
    alfven, sound = quantity("3 m/s"), quantity("4 m/s")
    fast, slow = magnetosonic_speeds(sound, alfven, 0)
    density, permeability = quantity("1 kg/m^3"), quantity("1 N/A^2")
    return (
        alfven_dispersion(quantity("3 m/s"), quantity("3 T"), density, permeability)
        and alfven_dispersion(quantity("0 m/s"), quantity("0 T"), density, permeability)
        and not alfven_dispersion.applies(alfven, quantity("3 T"), -density, permeability)
        and magnetosonic_dispersion(fast, sound, alfven, 0)
        and magnetosonic_dispersion(slow, sound, alfven, 0)
        and agrees(fast, quantity("5 m/s"))
        and agrees(slow, quantity("0 m/s"))
        and not magnetosonic_dispersion.applies(fast, sound, alfven, exact("1.01"))
    )


@theorem
def perpendicular_and_parallel_compression():
    """Along the field, the two squared roots are the sound and Alfvén speeds squared."""
    sound, alfven = quantity("3 m/s"), quantity("4 m/s")
    fast, slow = magnetosonic_speeds(sound, alfven, -1)
    return (
        agrees(fast, alfven)
        and agrees(slow, sound)
        and magnetosonic_dispersion(fast, sound, alfven, -1)
        and magnetosonic_dispersion(slow, sound, alfven, -1)
    )


@theorem
def weakly_thermal_electrons_shift_and_damp():
    """The thermal correction is positive while the weak Maxwellian damping rate is negative."""
    cold = quantity("1000 s^-1")
    x = exact("0.1")
    turning = cold * sqrt(exact("1.03"))
    # The rounded value checks the sign and scale of the asymptotic expression.
    rate = quantity("-2.697e-17 s^-1")
    bounded_rate = rate + quantity("0.002e-17 s^-1") * Quantity.bounded(0, pi.dimension, 1)
    return (
        bohm_gross(turning, cold, x)
        and landau_damping(bounded_rate, cold, x)
        and not bohm_gross.applies(turning, cold, exact("0.11"))
        and not landau_damping.applies(rate, cold, 0)
    )


@theorem
def pressure_and_current_balance_in_a_cylinder():
    """A uniform axial current gives p - p_edge proportional to a² - r²."""
    # J = I/(pi a²), B = mu J r/2 and dp/dr = -mu J² r/2.
    # For a = 1 m and J = 2 A/m², p - p_edge = mu J²(a² - r²)/4.
    # The integral of (a² - r²) over the disk is pi a^4/2.
    permeability = quantity("1 N/A^2")
    return bennett_pinch(pi * quantity("0.5 N"), pi * quantity("2 A"), permeability) and (
        not bennett_pinch.applies(quantity("1 N"), quantity("1 A"), -permeability)
    )
