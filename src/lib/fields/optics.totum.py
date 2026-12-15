"""Light meeting surfaces, lenses, slits, and gratings.

Angles are measured from the line at right angles to the surface. An index says how many
times slower light moves in a material than in a vacuum.
"""

_constants = use("constants")
_counting = use("counting")
_c = _constants.speed_of_light
_electromagnetism = use("electromagnetism")

# Approximate, for yellow light, from Wikipedia, "Refractive index".
water_index, glass_index, diamond_index = exact("1.333"), exact("1.52"), exact("2.417")


def _wide(opening, wavelength, *_case):
    """The opening is over 100 wavelengths wide, so light can be drawn as rays."""
    return opening > 100 * wavelength


@law
def reflection(angle_in, angle_out):
    """A mirror sends light back at the angle at which it came."""
    return agrees(angle_in, angle_out)


@law
def snell(index_a, angle_a, index_b, angle_b):
    """Light bends where it changes speed."""
    return agrees(index_a * sin(angle_a), index_b * sin(angle_b))


def sine_after(index_a, angle_a, index_b):
    """The sine of the angle in the second material. Above 1, no light gets through."""
    return index_a * sin(angle_a) / index_b


def reflected_share(index_a, index_b):
    """The share of light that a surface reflects when light meets it head-on (Fresnel)."""
    return ((index_a - index_b) / (index_a + index_b)) ** 2


@law(when=_wide)
def thin_lens(opening, wavelength, focal, object_distance, image_distance):
    """A lens gathers the rays from each point of an object into a point of its image.

    Approximate: for a lens that is thin, and rays close to its axis.
    """
    return agrees(1 / focal, 1 / object_distance + 1 / image_distance)


def image_distance(focal, object_distance):
    """Where a thin lens forms the image. Negative means on the same side as the object."""
    return 1 / (1 / focal - 1 / object_distance)


@law
def grating(order, wavelength, spacing, angle):
    """Slits send light to the angles at which neighbouring paths differ by whole waves."""
    _counting.no_truth_values(order=order)
    return agrees(order * wavelength, spacing * sin(angle))


def two_slit_brightness(separation, angle, wavelength):
    """The brightness behind two very narrow slits, compared with the brightest direction."""
    return cos(pi * separation * sin(angle) / wavelength) ** 2


def one_slit_brightness(width, angle, wavelength):
    """The brightness behind one slit, compared with straight ahead, seen from far away.

    Straight ahead (an angle of exactly 0) it is 1, the limit of (sin x / x)^2 at 0. The answer
    then still carries the mark of a measured width. At an angle that is not exactly 0 but whose
    bound reaches 0, the division is refused.
    """
    half = pi * width * sin(angle) / wavelength
    if half == 0:
        return 1 + half  # Not a bare 1: `half` is 0, but it keeps the mark of a measurement.
    return (sin(half) / half) ** 2


def sharpest_angle(wavelength, opening):
    """The smallest angle that a round opening can tell apart (Rayleigh)."""
    return exact("1.22") * wavelength / opening


# Green light of 550 nm, and air, whose index is taken to be 1.
_green, _air = quantity("550 nm"), exact(1)


@theorem
def a_mirror_returns_the_angle():
    """Light that meets a mirror at 30 degrees leaves it at 30, at no other."""
    return reflection(pi / 6, pi / 6) and not reflection(pi / 6, pi / 5)


@theorem
def snell_keeps_the_waves_in_step():
    """Along the surface, the waves of `electromagnetism` on both sides must match."""
    angle = pi / 6
    sine = sine_after(_air, angle, glass_index)

    # Inside the glass the wavelength is shorter by its index. Along the
    # surface, the waves on both sides must still repeat alike.
    outside = _electromagnetism.plane_wave(quantity("1 V/m"), _green).wave_number
    inside = _electromagnetism.plane_wave(quantity("1 V/m"), _green / glass_index).wave_number
    return agrees(outside * sin(angle), inside * sine) and abs(sine - exact("0.329")) < exact(
        "0.001"
    )


@theorem
def window_glass_reflects_about_4_percent():
    """Both fields must match at the surface. Inside, the magnetic field is n times stronger."""
    incoming = quantity("1 V/m")

    # The electric field that comes back and the one that goes in, for light
    # that meets the glass head-on (Fresnel).
    back = incoming * (1 - glass_index) / (1 + glass_index)
    through = incoming * 2 / (1 + glass_index)

    # The magnetic field is E / c in air and n E / c in glass; the one that
    # comes back points the other way.
    magnetic = (incoming - back) / _c, glass_index * through / _c

    # Energy is kept: the share reflected, plus what goes in weighted by n, is
    # all of it.
    share = reflected_share(_air, glass_index)
    return (
        agrees(incoming + back, through)
        and agrees(*magnetic)
        and agrees((back / incoming) ** 2, share)
        and agrees(share + glass_index * (through / incoming) ** 2, 1)
        and exact("0.042") < share < exact("0.043")
    )


@theorem
def light_cannot_leave_water_at_a_shallow_angle():
    """Beyond about 48.6 degrees, all of it is reflected."""
    # Leaving water, the sine of the angle in air passes 1 between 48 and 49
    # degrees.
    steep, shallow = 48 * pi / 180, 49 * pi / 180
    return sine_after(water_index, steep, _air) < 1 < sine_after(water_index, shallow, _air)


@theorem
def a_lens_forms_an_image():
    """A 50 mm lens puts the image of a thing 2 m away 51.3 mm behind it.

    The further away the thing, the closer its image comes to the focus.
    """
    focal, away = quantity("50 mm"), quantity("2 m")
    image = image_distance(focal, away)
    return thin_lens(quantity("25 mm"), _green, focal, away, image) and (
        quantity("51.2 mm") < image < quantity("51.3 mm")
    )


@theorem
def rays_do_not_cover_a_narrow_slit():
    """Rays and lenses fail behind a slit 1 um wide: under two wavelengths."""
    return not thin_lens.applies(quantity("1 um"), _green, _green, _green, _green)


@theorem
def two_slits_are_bright_and_dark_where_paths_agree_or_cancel():
    """Here the paths to 30 degrees differ by one wave, or by half a wave."""
    angle = pi / 6
    return (
        grating(1, _green, 2 * _green, angle)
        and agrees(two_slit_brightness(2 * _green, angle, _green), 1)
        and agrees(two_slit_brightness(_green, angle, _green), 0)
        and agrees(one_slit_brightness(2 * _green, angle, _green), 0)
    )


@theorem
def a_good_eye_can_tell_apart_headlights_at_7_kilometres():
    """Headlights 1.5 m apart, and a pupil 4 mm wide."""
    # 1.5 m seen from 7 km is about 2.1e-4 radians. The eye tells apart
    # 1.22 x 550 nm / 4 mm, about 1.7e-4.
    return quantity("1.5 m") / quantity("7 km") > sharpest_angle(_green, quantity("4 mm"))


@theorem
def light_bends_towards_the_denser_side():
    """From 45 to 30 degrees, when the index rises by the square root of two."""
    return snell(_air, pi / 4, sqrt(2), pi / 6) and not snell(sqrt(2), pi / 4, _air, pi / 6)


@theorem
def one_slit_fades_to_four_over_pi_squared_halfway_to_dark():
    """A slit one wavelength wide gives 4 / pi^2 at 30 degrees of what it gives
    straight ahead.

    There the waves from its two edges are half a wave apart. The first dark
    angle is where they are a whole wave apart.
    """
    brightness = one_slit_brightness(_green, pi / 6, _green)
    return agrees(brightness, 4 / pi**2)
