"""What the solution, bonding, and spectrum programs refuse, and the cases that used to be wrong."""

from typing import Any

import pytest

from totum import ChemError, exact, quantity, use

K = quantity("1 K")


def _refused(match: str, ask: object) -> None:
    with pytest.raises(ChemError, match=match):
        ask()  # type: ignore[operator]


@pytest.mark.parametrize("seed", range(1, 7))
def test_the_dice_of_langmuir_stay_within_three_percent_of_the_formula_at_the_edge(
    seed: int,
) -> None:
    """The first gas has half of the landings; 117,000 events keep every seed inside `within`."""
    c = use("catalysts")
    ads = [quantity("2 bar^-1 s^-1")] * 2
    off = [quantity("4 s^-1")] * 2
    bar = [quantity("1 bar")] * 2
    shares = c.shares_covered(ads, off, bar)
    dice = c.share_covered.raw(ads, off, bar, seed=seed)
    assert abs(dice / shares[0].value - 1) < exact("0.03")
    assert c.share_covered.within == exact("0.03")


def test_langmuir_dice_are_refused_where_the_first_gas_has_under_half_of_the_landings() -> None:
    c = use("catalysts")
    quarter = (
        [quantity("2 bar^-1 s^-1"), quantity("6 bar^-1 s^-1")],
        [quantity("4 s^-1"), quantity("2 s^-1")],
        [quantity("1 bar"), quantity("1 bar")],
    )
    assert not c.share_covered.applies(*quarter)


def test_the_brusselator_needs_a_feed_above_zero() -> None:
    c = use("catalysts")
    _refused("above zero", lambda: c.steady_point(exact(0), exact(1)))
    _refused("above zero", lambda: c.swing(exact(-1), exact(3)))


def test_a_negative_distance_is_refused_by_the_weak_pulls() -> None:
    w = use("weak_attractions")
    sigma, eps = quantity("0.335 nm"), quantity("2e-21 J")
    _refused("sigma must be above zero", lambda: w.lennard_jones_energy(eps, 0 * sigma, sigma))
    _refused("distance must be above zero", lambda: w.lennard_jones_energy(eps, sigma, -sigma))
    _refused(
        "temperature must be above zero",
        lambda: w.keesom_c6(quantity("1 C m"), quantity("1 C m"), 0 * K),
    )


def test_the_bent_atom_formula_needs_25_gaps_of_distance() -> None:
    """At 0.2 nm the raw side was 1.04e-3 away, over its `within` of 1e-3."""
    w = use("weak_attractions")
    p = 2 * exact("1e-21") / 299792458 * quantity("1 C m")
    a = quantity("1.5e-30 m^3")
    assert not w.debye_induction.applies(p, a, quantity("0.2 nm"))
    assert w.debye_induction.applies(p, a, quantity("0.2501 nm"))
    assert w.debye_induction.gap(p, a, quantity("0.2501 nm")).value < exact("0.001")


def test_a_small_molality_is_counted_without_rounding_the_solute_to_whole_molecules() -> None:
    """At 0.001 mol/kg the lattice held 1.8 solutes, rounded to 2, and the gap was 2.4%."""
    s = use("solutions")
    assert s.freezing_drop.gap(s.water, quantity("0.001 mol/kg")).value < exact("0.001")
    assert s.osmotic_pressure.gap(quantity("0.001 mol/L"), quantity("350 K")).value < exact("0.001")


def test_a_negative_amount_of_solute_or_a_fraction_over_one_is_refused() -> None:
    s = use("solutions")
    _refused("below zero", lambda: s.freezing_drop.formula(s.water, quantity("-1 mol/kg")))
    _refused("above zero", lambda: s.osmotic_pressure.formula(quantity("1 mol/L"), -300 * K))
    _refused("above zero", lambda: s.solubility(quantity("0"), 1, 1))
    _refused("below zero", lambda: s.activity_coefficient(quantity("-0.001 mol/kg"), 1, 1))
    assert not s.raoult.applies(quantity("3000 Pa"), quantity("3000 Pa"), exact("11/10"))


def test_a_reaction_cannot_be_added_zero_times_and_no_electrons_gives_no_voltage() -> None:
    o = use("oxidation")
    _refused("at least 1", lambda: o.voltage_from_gibbs(0, quantity("-100 kJ/mol")))
    _refused(
        "at least 1",
        lambda: o.add_reactions(o.half_reaction("Cu2+/Cu"), o.half_reaction("Zn2+/Zn"), 0, 1),
    )


def test_the_strongest_line_is_not_offered_where_the_61_levels_cannot_hold_it() -> None:
    """At 8000 times hcB the peak is past J = 60 and the raw side ran off its table."""
    m = use("molecular_spectra")
    b = m.co_turn
    k = use("constants")
    hot = 8000 * k.planck * k.speed_of_light * b / k.boltzmann
    assert not m.strongest_line.applies(b, hot)
    assert not m.strongest_line.applies(-b, quantity("300 K"))
    assert not m.strongest_line.applies(b, -quantity("300 K"))


def test_a_turn_number_must_be_a_whole_number_from_zero() -> None:
    m = use("molecular_spectra")
    _refused(
        "J is a whole number from 0, and",
        lambda: m.rotation_lines_are_two_b_apart(m.co_turn, m.co_turn, m.co_stretch, -1),
    )
    _refused("J must be", lambda: m.rotor_level(m.co_turn, m.co_stretch, exact("1/2")))
    _refused("above zero", lambda: m.well_depth(m.co_swing, 0 * m.co_anharmonic))


def test_a_born_exponent_of_one_and_an_unknown_salt_are_refused() -> None:
    i = use("ionic_crystals")
    pm = quantity("282 pm")
    _refused("from 5", lambda: i.allowed_gap(1))
    _refused("above 1", lambda: i.born_lande_energy(i.rock_salt_madelung, 1, 1, pm, 0))
    _refused("must be under", lambda: i.born_mayer_energy(i.rock_salt_madelung, 1, 1, pm, pm))
    _refused(
        "radius_ratio_rule.*does not cover this case.*one of those listed",
        lambda: i.radius_ratio_rule("NaI3"),
    )
    _refused("at least 1", lambda: i.naive_sum(0))


def test_eleven_d_electrons_and_an_unknown_ligand_are_refused() -> None:
    c = use("metal_complexes")
    gap, pairing = quantity("20000 m^-1"), quantity("15000 m^-1")
    _refused("0 to 10", lambda: c.ground_filling("octahedral", 11, gap, pairing))
    _refused("0 to 10", lambda: c.ground_filling("octahedral", -1, gap, pairing))
    _refused("must be above zero", lambda: c.ground_filling("octahedral", 5, -gap, pairing))
    _refused("unknown arrangement", lambda: c.ground_filling("cubic", 5, gap, pairing))


def _p() -> object:
    return quantity("3169.9 Pa")


def test_a_pure_solvent_obeys_raoult_with_nothing_dissolved() -> None:
    """Both sides of the check were 0 and the test was 0 < 0."""
    s = use("solutions")
    p: Any = _p()
    assert s.raoult.applies(p, p, exact(1))
    assert s.raoult(p, p, exact(1))
    assert not s.raoult(p, p, exact("98/100"))


def test_solubility_finds_constants_far_below_and_above_one() -> None:
    """The halving began at 1 mol/L and ended after 40 steps, so it saw only 1e-12 and up."""
    s = use("solutions")
    tiny = s.solubility(exact("1e-38"), 1, 1) / quantity("1 mol/L")
    big = s.solubility(exact(100), 1, 1) / quantity("1 mol/L")
    assert abs(tiny / exact("1e-19") - 1) < exact("1e-9")
    assert abs(big / 10 - 1) < exact("1e-9")
    lead = s.solubility(exact("1e-30"), 1, 2) / quantity("1 mol/L")  # 4 s^3 = 1e-30
    assert abs(lead / exact("6.2996052494743658e-11") - 1) < exact("1e-9")


def _silver_chloride_in_salt(extra: str) -> tuple[Any, ...]:
    """Silver chloride dissolving in a solution of KBr that sets the ionic strength."""
    from totum import Ag, Br, Cl, K, ion, molecule, reaction

    chloride, silver = ion(Cl, -1), ion(Ag, 1)
    salt = molecule(Ag + Cl)
    r = reaction(salt >> silver + chloride)
    one = quantity("1 mol/L")
    background = quantity(extra + " mol/L")
    return r, salt, silver, chloride, {ion(K, 1): background, ion(Br, -1): background}, one


@pytest.mark.parametrize("strength", ["0.0099", "0.0065", "0.0075"])
def test_the_solubility_product_is_not_offered_where_activities_are_over_a_fifth_away(
    strength: str,
) -> None:
    """By the program's own activity coefficient, AgCl is 18% off at 0.005 and 26% at 0.0099."""
    s = use("solutions")
    r, salt, silver, chloride, others, one = _silver_chloride_in_salt(strength)
    ksp = exact("16/100000000000")
    root = s.solubility(exact("16/100000000000") * exact("1.26"), 1, 1)
    concentrations = {salt: one, silver: root, chloride: root, **others}
    assert not s.solubility_product.applies(r, concentrations, ksp)


def test_the_solubility_product_holds_to_a_fifth_where_it_is_offered() -> None:
    s = use("solutions")
    r, salt, silver, chloride, others, one = _silver_chloride_in_salt("0.005")
    ksp = exact("16/100000000000")
    # Saturated at activity: the ion product is Ksp over gamma squared, 1.18 times Ksp here.
    root = s.solubility(exact("16/100000000000") * exact("1.18"), 1, 1)
    concentrations = {salt: one, silver: root, chloride: root, **others}
    assert s.solubility_product.applies(r, concentrations, ksp)
    assert s.solubility_product(r, concentrations, ksp)


def test_the_common_ion_effect_is_not_offered_where_activities_are_over_a_tenth_away() -> None:
    """With 0.003 mol/L of chloride, 1/gamma^2 is 13.7% above 1, and the claim is a tenth."""
    s = use("solutions")
    ksp, added = exact("16/100000000000"), quantity("0.003 mol/L")
    dissolved = s.solubility(ksp, 1, 1, added)
    assert not s.common_ion_effect.applies(dissolved, ksp, 1, 1, added, 1, 1)
    assert s.common_ion_effect.applies(dissolved, ksp, 1, 1, quantity("0.001 mol/L"), 1, 1)


def test_the_common_ion_effect_counts_the_charges_of_its_ions() -> None:
    """Ions of charge two make the cloud stronger, so the same amount of salt is further out."""
    s = use("solutions")
    ksp, added = exact("1e-10"), quantity("0.001 mol/L")
    dissolved = s.solubility(ksp, 1, 1, added)
    assert s.common_ion_effect.applies(dissolved, ksp, 1, 1, added, 1, 1)
    assert not s.common_ion_effect.applies(dissolved, ksp, 1, 1, added, 2, 2)


def _enzyme_case(
    substrate: str, enzyme: str, binds: str, unbinds: str, turns: str
) -> tuple[Any, ...]:
    return (
        quantity(substrate),
        quantity(enzyme),
        quantity(binds + " L/mol/s"),
        quantity(unbinds + " s^-1"),
        quantity(turns + " s^-1"),
    )


def test_the_enzyme_rate_is_not_offered_where_the_substrate_runs_down_while_it_is_measured() -> (
    None
):
    """The sampled rate is about 0.69% off at 1 umol/L of enzyme with kcat 1000."""
    c = use("catalysts")
    runs_down = _enzyme_case("10 umol/L", "1 umol/L", "1000000", "1", "1000")
    assert not c.turnover_rate.applies(*runs_down)
    assert abs(c.turnover_rate.gap(*runs_down)) > c.turnover_rate.within
    kept = _enzyme_case("10 umol/L", "0.3 umol/L", "1000000", "1", "1000")
    assert c.turnover_rate.applies(*kept)
    assert abs(c.turnover_rate.gap(*kept)) < c.turnover_rate.within


def test_the_noisiest_langmuir_case_in_the_range_stays_inside_within_for_forty_seeds() -> None:
    """The first of two gases leaves 30 times sooner: the widest spread found, 0.84%."""
    c = use("catalysts")
    ads = [quantity("2 bar^-1 s^-1")] * 2
    off = [quantity("120 s^-1"), quantity("4 s^-1")]
    bar = [quantity("1 bar")] * 2
    assert c.share_covered.applies(ads, off, bar)
    formula = c.shares_covered(ads, off, bar)[0].value
    worst = max(abs(c.share_covered.raw(ads, off, bar, seed=n) / formula - 1) for n in range(1, 41))
    assert worst < c.share_covered.within


def test_the_surface_refuses_a_negative_pressure_unequal_lists_and_a_gas_that_never_leaves() -> (
    None
):
    c = use("catalysts")
    a, d, p = quantity("1 bar^-1 s^-1"), quantity("1 s^-1"), quantity("1 bar")
    _refused("pressure cannot be below zero", lambda: c.shares_covered([a], [d], [-p]))
    _refused("one sticking constant", lambda: c.shares_covered([a, a], [d], [p]))
    _refused("at least one gas", lambda: c.shares_covered([], [], []))
    _refused("leaving rate must be above zero", lambda: c.shares_covered([a], [0 * d], [p]))
    _refused("pressure cannot be below zero", lambda: c.share_covered.applies([a], [d], [-p]))


def test_the_meeting_rate_refuses_a_negative_radius_and_a_temperature_of_zero() -> None:
    c = use("catalysts")
    eta, nm = quantity("0.89 mPa s"), quantity("1 nm")
    _refused("radius must be above zero", lambda: c.meeting_rate(eta, quantity("300 K"), -nm, nm))
    _refused("temperature must be above zero", lambda: c.meeting_rate(eta, 0 * K, nm, nm))
    _refused("viscosity must be above zero", lambda: c.meeting_rate(0 * eta, 300 * K, nm, nm))


def test_the_meeting_limit_is_not_asked_of_two_charged_molecules() -> None:
    """A pull between charges can raise the limit, which the docstring always said."""
    c = use("catalysts")
    floor = c.meeting_rate(
        quantity("0.89 mPa s"), quantity("298.15 K"), quantity("1 nm"), quantity("1 nm")
    )
    fast = 2 * floor
    assert not c.no_faster_than_meeting.applies(fast, floor, 1, -1)
    assert c.no_faster_than_meeting.applies(fast, floor, 0, -1)
    assert not c.no_faster_than_meeting(fast, floor, 0, -1)


@pytest.mark.parametrize(
    ("a", "b"),
    [("1/2", "11/10"), ("1/2", "6/5"), ("1", "11/10"), ("1", "6/5"), ("2", "11/10"), ("2", "6/5")],
)
def test_the_brusselator_simulation_records_the_late_swing(a: str, b: str) -> None:
    c = use("catalysts")
    big_a = exact(a)
    big_b = exact(b) * (1 + big_a * big_a)
    low, high = c.swing(big_a, big_b)
    assert low > 0 and high > 2 * low


def test_the_brusselator_simulation_needs_at_least_two_steps() -> None:
    c = use("catalysts")
    _refused("at least 2 steps", lambda: c.swing(exact(1), exact(3), 0))


def test_a_plain_number_for_a_molality_is_refused_in_words() -> None:
    s = use("solutions")
    _refused("must be a quantity in mol/kg", lambda: s.freezing_drop(s.water, 1))
    _refused("must be a quantity in mol/L", lambda: s.osmotic_pressure(1, quantity("300 K")))


def test_sugar_pressures_depart_from_van_t_hoff_in_five_known_steps() -> None:
    """The sizes in the theorem: 0.4% at 0.1 mol/L, rising to 10.5% at 0.99 mol/L."""
    s = use("solutions")
    cold = quantity("273.15 K")
    water_per_kg = quantity("999.79 kg/m^3")
    sucrose = 342.3  # g/mol, so that this test does not use the program under test
    rows = [
        ("3.3927", "2.23"),
        ("10.184", "6.85"),
        ("20.525", "14.21"),
        ("30.608", "21.87"),
        ("33.945", "24.55"),
    ]
    ratios = []
    for grams, atm in rows:
        molal = exact(grams) * 10 / exact(str(sucrose)) * quantity("1 mol/kg")
        formula = s.osmotic_pressure(molal * water_per_kg, cold)
        ratios.append(float((exact(atm) * quantity("1 atm") / formula).value))
    assert [round(r, 2) for r in ratios] == [1.0, 1.03, 1.06, 1.09, 1.1]
    assert ratios == sorted(ratios)


def test_the_eyring_law_and_its_fit_refuse_zero_kelvin_and_a_hot_end_below_the_cold() -> None:
    b = use("barriers")
    cold, hot, k = quantity("500 K"), quantity("600 K"), quantity("1e-6 L/mol/s")
    _refused(
        "temperature must be above zero", lambda: b.eyring_constant(quantity("80 kJ/mol"), 0 * K)
    )
    _refused("hot temperature must be above", lambda: b.eyring_fit(hot, k, cold, 2 * k, 2))
    _refused("must be above zero", lambda: b.eyring_fit(0 * K, k, hot, 2 * k, 2))
    nothing = quantity("0 J/mol/K")
    assert not b.eyring.applies(quantity("1 s^-1"), quantity("80 kJ/mol"), nothing, 0 * K, 1)


def test_a_negative_radius_or_rate_is_refused_by_the_meeting_and_steady_state_programs() -> None:
    b = use("barriers")
    nm, d, s = quantity("1 nm"), quantity("1e-9 m^2/s"), quantity("1 s^-1")
    _refused("radius_a must be above zero", lambda: b.meeting_rate(d, d, -nm, nm))
    _refused("cannot be below zero", lambda: b.meeting_rate(-d, d, nm, nm))
    _refused(
        "radius must be above zero", lambda: b.stokes_einstein(-nm, 300 * K, quantity("1 mPa s"))
    )
    _refused(
        "cannot be below zero",
        lambda: b.steady_state_product.applies(-s, 20 * s, 30 * s, 5 * s / s * quantity("1 s")),
    )
    _refused(
        "time must be above zero",
        lambda: b.slowest_step_product.applies(s, 60 * s, 0 * quantity("1 s")),
    )


def test_an_ordinary_methyl_stretch_gives_a_higher_isotope_ceiling_than_the_diatomic_ch() -> None:
    """At 298 K the diatomic CH (2861 and 2101 cm^-1) gives 6.25, and a methyl group (2960) 6.7."""
    b = use("barriers")
    room = quantity("298.15 K")
    diatomic = b.isotope_ceiling(quantity("2860.751 cm^-1"), quantity("2101.05 cm^-1"), room)
    methyl = b.isotope_ceiling(quantity("2960 cm^-1"), quantity("2173.3 cm^-1"), room)
    assert exact("6.2") < diatomic < exact("6.3")
    assert exact("6.6") < methyl < exact("6.75")
    warm = quantity("323.15 K")  # the ketone, 5.56, is under the ceiling of a methyl group at 50 C
    assert b.kinetic_isotope_ceiling(
        exact("5.56"), quantity("2960 cm^-1"), quantity("2173.3 cm^-1"), warm
    )
    assert not b.kinetic_isotope_ceiling(
        exact("5.56"), quantity("2860.751 cm^-1"), quantity("2101.05 cm^-1"), warm
    )


def test_the_diffusion_limit_is_not_asked_of_two_charged_molecules() -> None:
    b = use("barriers")
    d, r, k = quantity("2.3e-5 cm^2/s"), quantity("2.2e-8 cm"), quantity("1e10 L/mol/s")
    assert not b.diffusion_limit.applies(k, d, d, r, r, 1, -1)
    assert b.diffusion_limit.applies(k, d, d, r, r, 0, -1)


def test_a_metal_is_a_metal_couple_and_a_chain_of_no_steps_is_nothing() -> None:
    o = use("oxidation")
    assert not o.dissolves_in.applies("H2O2/H2O", "H+/H2")
    assert not o.dissolves_in.applies("Cu2+/Cu+", "NO3-/NO")
    assert not o.dissolves_in.applies("Zn2+/Zn", "Cu2+/Cu")
    assert o.dissolves_in.applies("Zn2+/Zn", "H+/H2")
    assert not o.gibbs_energy_adds.applies((), "Cu2+/Cu")


def test_the_sign_of_a_charge_does_not_hide_the_added_salt() -> None:
    """With chloride as -1 the added salt did not count, so 0.0099 mol/L was let in, 26% off."""
    s = use("solutions")
    ksp, added = exact("16/100000000000"), quantity("0.0099 mol/L")
    dissolved = s.solubility(ksp, 1, 1, added)
    few = quantity("0.00001 mol/L")
    for charges in ((1, 1), (1, -1), (2, 2), (2, -2)):
        assert not s.common_ion_effect.applies(dissolved, ksp, 1, 1, added, *charges)
        assert s.common_ion_effect.applies(dissolved, ksp, 1, 1, few, *charges)


def test_a_common_ion_without_a_charge_or_in_an_unbalanced_salt_is_out_of_range() -> None:
    s = use("solutions")
    ksp, added = exact("16/100000000000"), quantity("0.00001 mol/L")
    dissolved = s.solubility(ksp, 1, 1, added)
    for charges in ((1, 0), (0, -1), (0, 0), (2, -1)):
        assert not s.common_ion_effect.applies(dissolved, ksp, 1, 1, added, *charges)
    assert s.common_ion_effect.applies(dissolved, ksp, 1, 2, added, 2, -1)


def test_a_solubility_constant_with_a_unit_is_refused() -> None:
    """It gave 10 mol/m^3 for 1e-10 mol^2/L^2, a thousand times too much."""
    s = use("solutions")
    _refused("no unit", lambda: s.solubility(quantity("1e-10 mol^2/L^2"), 1, 1))


def test_an_isotope_ceiling_with_the_heavy_bond_first_is_refused() -> None:
    b = use("barriers")
    light, heavy, warm = quantity("2960 cm^-1"), quantity("2170 cm^-1"), quantity("298 K")
    assert b.isotope_ceiling(light, heavy, warm) > 6
    _refused("light bond first", lambda: b.isotope_ceiling(heavy, light, warm))


def test_rrkm_needs_open_channels_and_levels_and_whole_quanta() -> None:
    b = use("barriers")
    density = quantity("1e20 J^-1")
    with pytest.raises(ChemError, match="open channels must not be below zero"):
        b.rrkm_rate(-1, density)
    with pytest.raises(ChemError, match="density of levels must be a quantity in 1/J"):
        b.rrkm_rate(1, quantity("1 J"))
    with pytest.raises(ChemError, match="the modes must be a whole number from 1"):
        b.oscillator_levels(0, 3)
    # Two oscillators share 5 quanta in 6 ways; one alone in only 1.
    assert b.oscillator_levels(2, 5) == 6
    assert b.oscillator_levels(1, 5) == 1
    assert not b.rrkm.applies(quantity("1 s^-1"), 1, quantity("0 J^-1"))
