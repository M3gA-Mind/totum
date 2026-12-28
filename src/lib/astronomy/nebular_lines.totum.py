"""Glowing gas round hot stars: Case B recombination and the Balmer decrement.

Hydrogen ionized by a hot star catches electrons back and cascades down its levels, giving off
the Balmer lines on the way. In most nebulae the gas is thick enough to swallow every Lyman
photon and give it back as other lines; that is Case B. Then the share of each Balmer line is
fixed by atomic physics and depends only a little on the heat and the density: H-alpha is 2.86
times H-beta at 10^4 K and 100 electrons per cubic centimetre, as Storey and Hummer tabulated.
Dust reddens the light, taking more of the bluer H-beta, so the ratio seen, the Balmer
decrement, tells how much dust lies in front.

The extinction curve here is Calzetti's, with k(H-alpha) = 3.327 and k(H-beta) = 4.598, as
Sun and Yan use it. The ratios of the theorems are round numbers, not measured ones.
"""

_SOURCE = (
    "Sun and Yan, arXiv:2503.21896 (2025), doi:10.48550/arXiv.2503.21896, section II.3, eq. 1,"
    " with Calzetti's k(H-alpha) = 3.327 and k(H-beta) = 4.598 and the Case B ratio 2.86 at"
    " 10^4 K and 10^2 cm^-3; the 5 to 6 per cent spread of the ratio from 5000 to 30000 K and"
    " 10 to 500 cm^-3 from Sandles et al., arXiv:2306.03931 (2023),"
    " doi:10.48550/arXiv.2306.03931; after Storey and Hummer, MNRAS 272, 41 (1995),"
    " doi:10.1093/mnras/272.1.41"
)

# H-alpha over H-beta in Case B, at 10^4 K and 100 electrons per cubic centimetre.
case_b_ratio = exact("2.86")
_K_ALPHA, _K_BETA = exact("3.327"), exact("4.598")
_TEN = log(10)
# A 6% change of the intrinsic ratio, the most the heat and density give, in magnitudes of
# E(B-V): log10(1.06) / (0.4 (k_beta - k_alpha)) is 0.0498.
_SPREAD = exact("0.05")
_PLAIN = (quantity("1 m") / quantity("1 m")).dimension


def _plain(x):
    """Whether `x` is a plain number, and not True or False."""
    return not isinstance(x, bool) and (
        isinstance(x, int | type(exact(1))) or getattr(x, "dimension", None) == _PLAIN
    )


def colour_excess(observed, intrinsic=case_b_ratio):
    """E(B-V) = log10(observed / intrinsic) / (0.4 (k_beta - k_alpha)), in magnitudes (eq. 1).

    `observed` and `intrinsic` are ratios of H-alpha to H-beta. Dust dims a line by k E(B-V)
    magnitudes, so it lowers H-beta by 1.271 E(B-V) magnitudes more than H-alpha, and the
    ratio rises by 10^(0.4 * 1.271 E(B-V)).
    """
    if not (_plain(observed) and _plain(intrinsic)):
        raise ChemError("a Balmer decrement is a plain number, H-alpha over H-beta")
    if not (observed > 0 and intrinsic > 0):
        raise ChemError("a Balmer decrement must be above zero")
    return log(observed / intrinsic) / _TEN / (exact("0.4") * (_K_BETA - _K_ALPHA))


def _a_case_b_nebula(excess, observed, temperature, density):
    """The ratio is above zero, the gas is from 5000 to 30000 K, and it has from 10 to 500
    electrons per cubic centimetre."""
    try:
        if not (_plain(observed) and observed > 0 and _plain(excess)):
            return False
        return quantity("5000 K") <= temperature <= quantity("30000 K") and (
            quantity("10 cm^-3") <= density <= quantity("500 cm^-3")
        )
    except ChemError, TypeError, AttributeError:
        return False


@law(when=_a_case_b_nebula, source=_SOURCE)
def balmer_decrement(excess, observed, temperature, density):
    """The dust in front of a Case B nebula reddens it by E(B-V) = 2.5 log10(R / 2.86) / 1.271.

    The ratio is above zero, the gas is from 5000 to 30000 K, and it has from 10 to 500
    electrons per cubic centimetre. R is H-alpha over H-beta as seen. Approximate: to 0.05
    magnitudes, as the true ratio moves by up to 6% over that heat and density. A ratio below
    2.86 by more than that cannot come from dust, which only reddens.
    """
    return abs(excess - colour_excess(observed)) <= _SPREAD


_WARM, _THIN = quantity("10000 K"), quantity("100 cm^-3")


@theorem
def a_nebula_with_the_case_b_ratio_has_no_dust():
    """A ratio of exactly 2.86 gives an excess of exactly zero."""
    return colour_excess(case_b_ratio) == 0 and balmer_decrement(0, case_b_ratio, _WARM, _THIN)


@theorem
def a_ratio_of_four_means_0_29_magnitudes_of_reddening():
    """H-alpha four times H-beta is log10(4 / 2.86) / 0.5084 = 0.287 magnitudes of E(B-V).

    The dust then dims H-alpha by 3.327 * 0.287 = 0.95 magnitudes, to 42% of its light.
    """
    excess = colour_excess(exact(4))
    left = exp(-exact("0.4") * _K_ALPHA * excess * _TEN)
    return (
        exact("0.286") < excess < exact("0.288")
        and exact("0.41") < left < exact("0.43")
        and balmer_decrement(excess, exact(4), _WARM, _THIN)
        and not balmer_decrement(excess + exact("0.1"), exact(4), _WARM, _THIN)
    )


@theorem
def hotter_denser_gas_shifts_the_excess_by_less_than_the_law_allows():
    """At 20000 K and 300 cm^-3 Sandles et al. give 2.75; reading it with 2.86 is 0.034 off."""
    hot = colour_excess(exact(4), exact("2.75"))
    shift = hot - colour_excess(exact(4))
    return exact("0.033") < shift < exact("0.035") and balmer_decrement(
        hot, exact(4), quantity("20000 K"), quantity("300 cm^-3")
    )


@theorem
def gas_too_bare_or_too_odd_is_outside_the_decrement():
    """A ratio of zero, gas at 50000 K or with 1e4 electrons per cubic centimetre is refused."""
    return (
        not balmer_decrement.applies(0, 0, _WARM, _THIN)
        and not balmer_decrement.applies(0, exact(3), quantity("50000 K"), _THIN)
        and not balmer_decrement.applies(0, exact(3), _WARM, quantity("1e4 cm^-3"))
        and not balmer_decrement.applies(0, True, _WARM, _THIN)
        and colour_excess(exact("2.5")) < -_SPREAD
    )
