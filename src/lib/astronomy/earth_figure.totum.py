"""The Earth's crust floats on its mantle: mountains have roots, or are made of lighter rock.

The rock under the crust flows over long times, so at some depth the weight of every column
above is the same, as in a liquid. That is isostasy. Two models make it so. Airy (1855) gives the
crust one density and lets it be thicker where it stands higher: a mountain sinks a root into the
denser mantle, and an ocean is floored by a thinner crust. Pratt (1855) keeps the bottom of the
crust level and lets the rock be lighter where it stands higher. Real ranges are a mixture of
both, and the stiff plate on top spreads a narrow load over a wider area, which neither model
has. Heights here are of rock above sea level, or depths of water below it, and the densities are
those of the rock, in kg/m^3.

The densities of the theorems, 2750 kg/m^3 for crust, 3300 for mantle and 1000 for water, are the
round figures that Wikipedia's article on isostasy uses, and not measurements.
"""

_LENGTH, _DENSITY = quantity("1 m"), quantity("1 kg m^-3")

_SOURCE = (
    "Airy, Phil. Trans. R. Soc. Lond. 145, 101 (1855), doi:10.1098/rstl.1855.0003; Pratt, Phil."
    " Trans. R. Soc. Lond. 145, 53 (1855), doi:10.1098/rstl.1855.0002; in the form of Wikipedia,"
    " Isostasy, https://en.wikipedia.org/wiki/Isostasy, read on 2026-12-27"
)


def _need(unit, **named):
    """Refuse a length or a density that is not above zero, or in the wrong unit."""
    for name, value in named.items():
        if not value > 0 * unit:
            raise ChemError(f"the {name.replace('_', ' ')} must be above zero: it is {value}")


def _mantle_below_crust(crust, mantle):
    """Refuse a mantle that is not denser than the crust: the crust would not float."""
    if not mantle > crust:
        raise ChemError(f"the mantle must be denser than the crust: {mantle} and {crust}")


def airy_root(height, crust, mantle):
    """How deep the root under land of this height reaches into the mantle, by Airy.

    The extra rock above, of the crust's density, weighs as much as the mantle that the root
    pushes aside: root = height crust / (mantle - crust).
    """
    _need(_LENGTH, height=height)
    _need(_DENSITY, crust=crust, mantle=mantle)
    _mantle_below_crust(crust, mantle)
    return height * crust / (mantle - crust)


def airy_antiroot(depth, crust, mantle, water):
    """How much thinner the crust is under an ocean this deep, by Airy.

    Water is lighter than the crust it stands in for, so the mantle rises to make up the
    weight: antiroot = depth (crust - water) / (mantle - crust).
    """
    _need(_LENGTH, depth=depth)
    _need(_DENSITY, crust=crust, mantle=mantle, water=water)
    _mantle_below_crust(crust, mantle)
    if not water < crust:
        raise ChemError(f"the water must be lighter than the crust: {water} and {crust}")
    return depth * (crust - water) / (mantle - crust)


def pratt_density(height, thickness, reference):
    """The density of a column of this height above sea level, by Pratt.

    Every column reaches down to the same level, `thickness` below the sea, and weighs as much as
    one of rock of the `reference` density that stops at sea level: reference thickness /
    (thickness + height).
    """
    _need(_LENGTH, height=height, thickness=thickness)
    _need(_DENSITY, reference=reference)
    return reference * thickness / (thickness + height)


def column_weight(layers):
    """The mass above each square metre of a column, from its layers of (thickness, density)."""
    return sum((thickness * density for thickness, density in layers), 0 * _LENGTH * _DENSITY)


def _floating_crust(root, height, crust, mantle):
    """The root is not below zero, the height and both densities are above zero, and the mantle
    is denser than the crust."""
    return root >= 0 * _LENGTH and height > 0 * _LENGTH and crust > 0 * _DENSITY and mantle > crust


@law(when=_floating_crust, source=_SOURCE)
def airy_isostasy(root, height, crust, mantle):
    """Land of a height stands on a root of crust in the mantle, `airy_root` deep.

    Approximate: the crust has one density, each column floats by itself, and the mantle has had
    time to flow. A stiff plate holds up narrow loads without a full root, and land that has
    not had time to settle is out of balance.
    """
    return agrees(root, airy_root(height, crust, mantle))


def _level_bottomed_crust(density, height, thickness, reference):
    """The density, the height, the thickness, and the reference density are above zero."""
    return (
        density > 0 * _DENSITY
        and height > 0 * _LENGTH
        and thickness > 0 * _LENGTH
        and reference > 0 * _DENSITY
    )


@law(when=_level_bottomed_crust, source=_SOURCE)
def pratt_isostasy(density, height, thickness, reference):
    """Land of a height is made of rock of the density `pratt_density` gives, down to one level.

    Approximate: the bottom of every column is at the same depth, each column floats by itself,
    and its density is the same all the way down.
    """
    return agrees(density, pratt_density(height, thickness, reference))


# Round densities, from Wikipedia's article on isostasy, and not measurements.
_CRUST, _MANTLE, _WATER = (quantity(x) for x in ("2750 kg m^-3", "3300 kg m^-3", "1000 kg m^-3"))
_THICK = quantity("35000 m")  # A crust 35 km thick at sea level, to compare columns with.


@theorem
def a_mountain_floats_on_a_root_five_times_its_height():
    """Land 5 km high sinks a root 25 km deep, five times its height, with these densities.

    Down to the bottom of the root, the column under the mountain is all crust, 65 km of it, and
    the column at sea level is 35 km of crust over 25 km of mantle, below 5 km of air that weighs
    nothing here. Counted layer by layer, both weigh 178,750 tonnes for each square metre.
    """
    height = quantity("5000 m")
    root = airy_root(height, _CRUST, _MANTLE)
    mountain = column_weight([(height + _THICK + root, _CRUST)])
    lowland = column_weight([(_THICK, _CRUST), (root, _MANTLE)])
    return (
        root == 5 * height
        and mountain == lowland
        and mountain == quantity("178750000 kg m^-2")
        and airy_isostasy(root, height, _CRUST, _MANTLE)
        and not airy_isostasy(root / 2, height, _CRUST, _MANTLE)
    )


@theorem
def an_ocean_floor_rests_on_a_thinner_crust():
    """Under 4 km of water, Airy's crust is 12.7 km thinner, about 3.2 times the depth.

    Down to the bottom of the crust on land, the ocean column is water, the thinner crust, and the
    mantle that has risen into the space: it weighs as much as the column of land at sea level.
    """
    depth = quantity("4000 m")
    rise = airy_antiroot(depth, _CRUST, _MANTLE, _WATER)
    ocean = column_weight([(depth, _WATER), (_THICK - depth - rise, _CRUST), (rise, _MANTLE)])
    land = column_weight([(_THICK, _CRUST)])
    return (
        ocean == land
        and rise == depth * exact("35/11")
        and quantity("12700 m") < rise < quantity("12800 m")
    )


@theorem
def pratt_makes_high_land_of_light_rock_down_to_one_level():
    """Land 5 km high over a crust whose bottom stays 35 km below the sea is 2406.25 kg/m^3.

    The column of 40 km of that rock weighs as much as 35 km at the reference density. Airy and
    Pratt both balance the same mountain, one with a root and the other with lighter rock.
    """
    height = quantity("5000 m")
    density = pratt_density(height, _THICK, _CRUST)
    high = column_weight([(height + _THICK, density)])
    low = column_weight([(_THICK, _CRUST)])
    return (
        high == low
        and density == quantity("2406.25 kg m^-3")
        and pratt_isostasy(density, height, _THICK, _CRUST)
        and not pratt_isostasy(_CRUST, height, _THICK, _CRUST)
    )


@theorem
def a_crust_heavier_than_its_mantle_is_refused():
    """A crust that is denser than the mantle sinks, and land of no height has no range."""
    height = quantity("5000 m")
    root = airy_root(height, _CRUST, _MANTLE)
    return not airy_isostasy.applies(root, height, _MANTLE, _CRUST) and not (
        pratt_isostasy.applies(_CRUST, 0 * height, _THICK, _CRUST)
    )
