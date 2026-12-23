"""The light boson that would settle why the strong force treats matter and its mirror alike.

A new field whose value is free to slide cancels the angle that would let the strong force tell left
from right. Sliding costs energy once the quarks have mass, and that cost gives the boson a mass of
its own: the heavier the scale `f_a` where the field lives, the lighter the boson, with the product
of the two fixed. The same slide lets it turn into two photons, by an amount that depends on which
charges carry the field's anomalies.

The product and the photon coupling are both written as the precise calculation of Grilli di
Cortona et al. gives them, with its errors. A theorem derives the product from the pion's mass and
decay constant and the ratio of the two light quark masses, which is the original leading-order
relation, and says how far the two lie apart.
"""

from totum.numbers.units import middle

_constants = use("constants")
_particles = use("particles")
_strong = use("strong_force")

_WEINBERG = (
    "S. Weinberg, A New Light Boson?, Phys. Rev. Lett. 40, 223 (1978), "
    "doi:10.1103/PhysRevLett.40.223, and F. Wilczek, Problem of Strong P and T Invariance in the "
    "Presence of Instantons, Phys. Rev. Lett. 40, 279 (1978), doi:10.1103/PhysRevLett.40.279"
)
_PRECISE = (
    "G. Grilli di Cortona, E. Hardy, J. Pardo Vega and G. Villadoro, The QCD axion, precisely, "
    "J. High Energy Phys. 2016(1), 034, doi:10.1007/JHEP01(2016)034"
)

_c = _constants.speed_of_light

# The scale the precise calculation quotes its numbers at.
_REFERENCE = quantity("1e12 GeV")

# The mass at that scale, and so the product of mass and scale, which is the same at every scale.
mass_at_the_reference_scale = measured("5.70(7) ueV", "grilli-di-cortona-2016") / _c**2
_PRODUCT = mass_at_the_reference_scale * _REFERENCE

# How much of the coupling to photons the strong force takes back through the pion. A field whose
# anomalies stand in this ratio hardly couples to light at all.
pion_share = measured("1.92(4)", "grilli-di-cortona-2016")

# Both sides of the coupling below carry the error of the pion's share, three standard deviations
# of 0.04 each, so they can agree no more sharply than twice that, in units of the fine structure
# constant. A quarter of that constant is a little over the sum of the two.
_COUPLING_ROOM = middle(_constants.fine_structure) / 4

# What the leading-order relation is built from: the pion, and how much lighter the up quark is
# than the down quark. The ratio is the lattice average the precise calculation uses; the particle
# tables in `particles` give the same ratio, which a theorem below checks.
_pion = _particles.neutral_pion.mass * _c**2 * _strong.pion_constant
quark_ratio = measured("0.48(3)", "grilli-di-cortona-2016")


def _share():
    """sqrt(z)/(1 + z) for the quark mass ratio z: the share of the pion the boson takes."""
    return sqrt(quark_ratio) / (1 + quark_ratio)


def leading_order_product():
    """The product of mass and scale from the pion and the quark ratio (Weinberg, Wilczek).

    m_a f_a = sqrt(z)/(1 + z) m_pi f_pi, the leading order of the chiral expansion.
    """
    return _share() * _pion / _c**2


def _a_scale_above_zero(mass, scale):
    """The mass and the scale are above zero."""
    return mass > 0 * mass and scale > 0 * scale


@law(when=_a_scale_above_zero, source=_PRECISE)
def mass_from_the_scale(mass, scale):
    """The boson's mass times the scale it lives at is 5.70(7) micro-eV times 10^12 GeV, whatever
    the scale is.

    So a heavier scale means a lighter boson, in exact proportion. The number is the chiral
    calculation carried to the next order, with the lattice ratio of the light quark masses; the
    leading-order relation it comes from is `leading_order_product`, which gives the same product
    two parts in a hundred higher.
    """
    return agrees(mass * scale, _PRODUCT)


def mass_at(scale):
    """The boson's mass for a given scale."""
    return _PRODUCT / scale


def _a_coupling_to_photons(coupling, scale, anomaly):
    """The scale is above zero, and the ratio of the anomalies is not below zero."""
    return scale > 0 * scale and anomaly >= 0


@law(when=_a_coupling_to_photons, source=_PRECISE)
def photon_coupling(coupling, scale, anomaly):
    """The coupling to two photons is (alpha/2 pi f_a)(E/N - 1.92(4)), for the ratio E/N of the
    electromagnetic to the colour anomaly of the charges that carry the field.

    The 1.92 is what the strong force takes back through the pion, so a field whose anomalies stand
    in that ratio is nearly blind to light however heavy it is. The two sides are held to agree
    within a quarter of the fine structure constant, which is all the error on 1.92(4) leaves once
    it is carried through both of them. A ratio below zero is refused: both
    anomalies are counted from the same charges, so E/N carries the sign itself, and the models in
    use run from 0 upwards.
    """
    return agrees(
        coupling * 2 * pi * scale,
        _constants.fine_structure * (anomaly - pion_share),
        within=_COUPLING_ROOM,
    )


def coupling_at(scale, anomaly):
    """That coupling, for a scale and a ratio of anomalies."""
    return _constants.fine_structure * (anomaly - pion_share) / (2 * pi * scale)


@theorem
def the_pion_and_the_quark_ratio_give_the_same_product():
    """The leading-order relation gives 5.82 micro-eV at 10^12 GeV against the 5.70(7) of the
    precise calculation: two parts in a hundred apart, and higher, which is what the next order
    takes off.

    The two are not independent below that: both use the same lattice quark mass ratio, and the
    precise one adds the low-energy constants the leading order leaves out. What is independent is
    the pion's mass and decay constant, measured without any thought of this boson. Comparing the
    whole error balls can only say that the two agree within a third, because the quark ratio is
    known to six parts in a hundred, the relation takes its square root, and the engine carries
    three standard deviations through both; the sharper figure above compares the middles, and is
    stated as such.
    """
    leading = leading_order_product()
    apart = abs(middle(leading) - middle(_PRODUCT)) / middle(_PRODUCT)
    return (
        agrees(leading, _PRODUCT, within=middle(_PRODUCT) / 3)
        and exact("15/1000") < apart < exact("25/1000")
        and middle(leading) > middle(_PRODUCT)
    )


@theorem
def the_particle_tables_weigh_the_two_light_quarks_in_that_ratio():
    """The up and down quark masses of `particles`, 2.16(7) and 4.70(7) MeV, divide to 0.46, which
    agrees with the 0.48(3) the relation uses.

    They come from the particle tables and the ratio from lattice averages, so this holds one
    against the other and is not a definition. Their errors are wide enough together, a sixth of
    the ratio, that the comparison needs that much room; the middles lie four parts in a hundred
    apart.
    """
    tables = _particles.up.mass / _particles.down.mass
    apart = abs(middle(tables) - middle(quark_ratio)) / middle(quark_ratio)
    return agrees(tables, quark_ratio, within=middle(quark_ratio) / 3) and apart < exact("1/20")


@theorem
def a_heavier_scale_makes_a_lighter_boson_in_proportion():
    """At 10^12 GeV the mass is 5.70 micro-eV, and a scale a thousand times heavier leaves
    5.70 nano-eV. A scale of zero is refused: there is no boson to speak of."""
    light = mass_at(quantity("1e15 GeV")) * _c**2
    return (
        mass_from_the_scale(mass_at(_REFERENCE), _REFERENCE)
        and agrees(light, quantity("5.70 neV"), within=quantity("0.25 neV"))
        and not mass_from_the_scale.applies(mass_at(_REFERENCE), quantity("0 GeV"))
        and mass_from_the_scale.applies(mass_at(_REFERENCE), _REFERENCE)
    )


@theorem
def the_three_usual_models_couple_to_light_as_the_precise_calculation_says():
    """E/N of 0, 8/3 and 2 give -2.227(44), 0.870(44) and 0.095(44) in units of 1e-3/f_a.

    Each middle is checked against the published number within three of its errors. The third is
    the model whose anomalies nearly cancel the pion's share, which is why its coupling is twenty
    times smaller than the first's while nothing else about it is, and why its own error is half
    of it.
    """
    unit = quantity("1e-3") / _REFERENCE
    wanted = ((0, exact("-2.227")), (exact("8/3"), exact("0.870")), (2, exact("0.095")))
    return all(
        photon_coupling(coupling_at(_REFERENCE, anomaly), _REFERENCE, anomaly)
        and abs(middle(coupling_at(_REFERENCE, anomaly) / unit) - number) < 3 * exact("0.044")
        for anomaly, number in wanted
    )


@theorem
def a_field_whose_anomalies_match_the_pions_share_hardly_sees_light():
    """At E/N = 1.92 the coupling is zero to the precision of that number, and a ratio below zero
    is refused, as is a scale of zero.
    """
    blind = coupling_at(_REFERENCE, pion_share) * _REFERENCE / quantity("1e-3")
    return (
        agrees(blind, exact(0), within=exact("1/1000"))
        and not photon_coupling.applies(coupling_at(_REFERENCE, 2), _REFERENCE, -1)
        and photon_coupling.applies(coupling_at(_REFERENCE, 2), _REFERENCE, 2)
    )
