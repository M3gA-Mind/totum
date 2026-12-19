"""The first atomic bomb, from one neutron to a ball of fire 260 metres wide.

It was tested in New Mexico on 16 July 1945, and its fuel was plutonium. This follows it in three
parts. One neutron splits a nucleus, the neutrons from that split others, and each split frees the
energy that the masses of its parts say. Then that energy goes into a ball of hot air, and shells of
air push each other outwards. At the end stand photographs with a scale and a clock, which nothing
before has used.

One thing is put in by hand: 2 of 3 neutrons find a nucleus to split. It only sets how many
generations are needed, not what comes out. What holds a bomb together long enough, and
what stops the chain, is not part of this. The chain is stopped at the energy that was found later,
in what was left of the fuel in the glass on the ground: 24.8 +- 2 kilotons of TNT (Selby et al.,
Nuclear Technology 207, 321, 2021).
"""

from itertools import accumulate

# The library's laws of blast waves, of fission, of nuclei, and of moving gas.
source("selby-2021", "Selby et al. 2021", year=2021)

blast_waves = use("blast_waves")
constants = use("constants")
fission = use("fission")
isotope = use("isotopes").isotope
moving_gas = use("moving_gas")
reactions = use("nuclear_reactions")
simulation = use("simulation")

# Chance that can be repeated: the same seed always gives the same neutrons.
dice = simulation.Dice(1945)
plutonium = fission.plutonium_239
kiloton = quantity("4.184 TJ")  # By convention, 1000 tonnes of TNT.

# The measurement of the energy, from what was left in the glass (see the top).
found_later = measured("24.8(20)", "selby-2021") * kiloton
whole = simulation.middle(found_later)

# Part one: the chain, neutron by neutron.
# Each neutron splits a nucleus with a chance of 2 in 3, and then throws out
# 0 to 8 new ones, 2.876 on average. Each way to split frees its own energy.
finds_a_nucleus = exact("2/3")
at_once = fission.likely_neutrons(exact("2.876"))  # The mean is from Holden and Zucker, 1984.
thrown_out = simulation.piled(at_once)
ways = fission.ways_to_split[plutonium]
freed = {way: simulation.middle(fission.energy_of(plutonium, way)) for way in ways}


def next_generation(neutrons, tally):
    """Send each neutron on its way. If it splits a nucleus, what that throws out takes over."""
    # Note how each split went, and count the neutrons of the next generation.
    born = 0
    for _ in range(neutrons):
        if dice.happens(finds_a_nucleus):
            tally.append(ways[dice.below(len(ways))])
            born += dice.pick(thrown_out)
    return born


def chain(most):
    """Follow all neutrons that come from one, until none is left or there are very many."""
    sizes, tally = [1], []
    while 0 < sizes[-1] < most:
        sizes.append(next_generation(sizes[-1], tally))
    return sizes, tally


# 1500 chains, each from one neutron, to see how many die out by themselves.
# The sum over all histories says what share should.
starts = [chain(most=100)[0] for _ in range(1500)]
died = exact(sum(1 for sizes in starts if sizes[-1] == 0)) / len(starts)
expected_to_die = fission.dies_out(
    {0: 1 - finds_a_nucleus + finds_a_nucleus * at_once[0]}
    | {n: finds_a_nucleus * chance for n, chance in at_once.items() if n}
)

while True:  # A source keeps sending neutrons, until one of them starts a chain that lives.
    sizes, tally = chain(most=20_000)
    if sizes[-1]:
        break

# With many neutrons, luck evens out, and each generation is the one before times the same number.
# That number is the chance to split times the mean number of neutrons.
factor = simulation.middle(finds_a_nucleus * sum(n * chance for n, chance in at_once.items())).value

# The mean energy of a split, over all those followed one by one.
each = sum(freed[way] for way in tally) / len(tally)
splits = [size * finds_a_nucleus for size in sizes[:-1]]
neutrons, energy = exact(sizes[-1]), sum(splits) * each
while energy < whole:
    sizes.append(neutrons)

    # The chain is stopped once enough has split, which is partway through the last generation.
    splits.append(min(neutrons * finds_a_nucleus, ((whole - energy) / each).value))
    energy += splits[-1] * each
    neutrons = simulation.middle(neutrons * factor)

# How much energy has been freed by the end of each generation.
energy_so_far = list(accumulate(split * each for split in splits))

# Part two: the air. Its density in Taylor's paper is 1.25 kg for each cubic metre.
air_density, air_pressure = quantity("1.25 kg m^-3"), quantity("1 atm")

# Taylor's table 1: milliseconds after the explosion, and the radius of the ball in metres.
table = """
0.10 11.1; 0.24 19.9; 0.38 25.4; 0.52 28.8; 0.66 31.9; 0.80 34.2; 0.94 36.3; 1.08 38.9; 1.22 41.0;
1.36 42.8; 1.50 44.4; 1.65 46.0; 1.79 46.9; 1.93 48.7; 3.26 59.0; 3.53 61.1; 3.80 62.9; 4.07 64.3;
4.34 65.6; 4.61 67.3; 15.0 106.5; 25.0 130.0; 34.0 145.0; 53.0 175.0; 62.0 185.0
"""
# The measurement: the radius of the ball in each photograph.
photographs = [
    (quantity(f"{time} ms"), quantity(f"{radius} m"))
    for time, radius in (row.split() for row in table.split(";"))
]

# The first is too early, as Taylor says: the ball must first sweep up far more than the bomb and
# its tower weighed, and only air is followed here. He trusts his formula from a radius of 20 m.
early, *late = photographs
times, seen = [time for time, _ in late], [radius for _, radius in late]


def fireball(energy):
    """The radius of the front at the time of each photograph, for this much energy in the air."""
    # 230 shells of air, each 1 m thick, with all the energy in the 4 innermost.
    air = moving_gas.Burst(energy, air_density, air_pressure, 4, quantity("1 m"), 230)
    return air.radii(times)


# The first prediction, to set against the photographs.
# All of the energy from the nuclei, put into air.
followed = fireball(whole)

# Part three: the other way round, as Taylor did it. How much energy do the photographs need? The
# best line through their logarithms gives the mean of the logarithms.
read_off = [blast_waves.blast_energy(air_density, radius, time) for time, radius in late]
blast = exp(sum(log(e / kiloton) for e in read_off) / len(read_off)) * kiloton

# The ball of fire again, with only the energy that the photographs need.
refollowed = fireball(simulation.middle(blast))


def off(radii):
    """How far each radius is from the photograph, as a share of it."""
    return [(a / b - 1).value for a, b in zip(radii, seen, strict=True)]


@theorem
def many_chains_die_at_once():
    """About 4 in 10 neutrons start nothing lasting. The share fits the sum over all histories."""
    # How far luck may move a share of 1500 chains: within three of these.
    chance = sqrt(expected_to_die * (1 - expected_to_die) / len(starts))
    return abs(died - expected_to_die) < 3 * chance and exact("0.3") < died < exact("0.5")


@theorem
def each_split_keeps_every_proton_and_neutron():
    """Every way that a nucleus split, of over 10,000 splits, keeps every
    proton and neutron that went in.
    """
    return len(tally) > 10_000 and all(
        fission.split_is_complete(plutonium, way) for way in set(tally)
    )


@theorem
def one_neutron_is_enough_after_about_90_generations():
    """For 3.4e24 splits. `nuclear_reactions` gives the growth, and luck shifts the start."""
    # The number of generations, and of nuclei split in all of them.
    return 80 < len(sizes) < 95 and quantity("3e24") < sum(splits) < quantity("4e24")


@theorem
def nearly_all_the_energy_comes_in_the_last_few():
    """Five generations before the end, 4% of it is free. The first sixty free next to nothing."""
    # Five before the end, under 6%. After sixty, under a millionth.
    return energy_so_far[-6] < whole * exact("0.06") and energy_so_far[59] < whole / 10**6


@theorem
def a_bit_over_a_kilogram_split_and_a_gram_is_gone():
    """The energy was worked out from that gram, by E = mc^2. All the rest is now lighter atoms."""
    # The plutonium that split, and the mass that the energy was made from.
    used = sum(splits) * plutonium.mass
    gone = energy / constants.speed_of_light**2
    return quantity("1.3 kg") < used < quantity("1.4 kg") and quantity("1.1 g") < gone < quantity(
        "1.2 g"
    )


@theorem
def the_ball_of_fire_grows_as_photographed():
    """From 20 m to 185 m. Nothing was fitted: the energy is from the nuclei, the rest is Newton.

    The front is ahead of every photograph, by 10% on average. It should be ahead: a part of the
    energy left as light and heat rays, which the shells of air here do not let go. Their
    thickness adds about 2%.
    """
    # Ahead of every photograph, and by less than a tenth on average.
    shares = off(followed)
    return all(share > 0 for share in shares) and sum(shares) / len(shares) < exact("0.1")


@theorem
def the_front_was_strong_enough_in_every_photograph():
    """Even at 185 m it pushed with over 10 times the pressure of the air, as the formula needs."""
    return all(
        blast_waves.blast_wave.applies(energy_, air_density, radius, time, air_pressure)
        for energy_, (time, radius) in zip(read_off, late, strict=True)
    )


@theorem
def the_photographs_need_about_17_kilotons_in_the_air():
    """Taylor found 16.8 thousand tons, of 4.25 GJ each, by hand. That is 71.4 TJ."""
    return abs(blast / quantity("71.4 TJ") - 1) < exact("0.02") and blast < found_later


@theorem
def with_that_energy_the_front_follows_the_photographs():
    """It is within 2.6% of those from 0.4 to 4.6 ms, about what shells of 1 m allow.

    Of the others, the one at 20 m is 7% off, and the late ones up to 6%. On their own these need
    only 14 to 15 kilotons. So a fixed energy in simple air is not the whole story. The early ball
    was heavy with the tower, and very hot air stores heat in ways left out here.
    """
    # The photograph at 20 m, those from 0.4 to 4.6 ms, and the last five.
    first, *middle_ones = off(refollowed)
    late_ones = middle_ones[-5:]
    return (
        all(abs(share) < exact("0.026") for share in middle_ones[:-5])
        and all(0 < share < exact("0.06") for share in late_ones)
        and exact("0.06") < first < exact("0.08")
    )


# Prints:
#
#     neutrons in each generation:
#         0:         1 neutrons,    2e-25 of the energy
#         3:        17 neutrons,  5.5e-24 of the energy
#         6:        94 neutrons,  4.1e-23 of the energy
#         9:       791 neutrons,  3.2e-22 of the energy
#        12:  6.19e+03 neutrons,  2.5e-21 of the energy
#        15:  2.23e+04 neutrons,  1.8e-20 of the energy
#        20:  5.79e+05 neutrons,  4.6e-19 of the energy
#        40:  2.65e+11 neutrons,  2.1e-13 of the energy
#        60:  1.22e+17 neutrons,  9.6e-08 of the energy
#        80:  5.57e+22 neutrons,    0.044 of the energy
#        86:  2.78e+24 neutrons,        1 of the energy
#     3.4e+24 nuclei split, 191 MeV each
#     the ball of fire, in metres:   all 24.8 kt   17.3 kt   photograph
#         0.24 ms         23.1         21.4         19.9
#         0.66 ms         34.3         32.1         31.9
#         1.08 ms         41.9         39.0         38.9
#         1.50 ms         47.4         44.2         44.4
#         1.93 ms         52.3         49.0         48.7
#         3.80 ms         68.4         64.0         62.9
#         4.61 ms         74.1         69.0         67.3
#        34.00 ms        164.2        153.0        145.0
#
@main
def follow_the_chain_and_the_fireball():
    """Prints the chain, generation by generation, then the ball of fire with
    each energy beside the photographs.
    """
    # The first generations, then every twentieth, and the last.
    print("neutrons in each generation:")
    for number in (*range(0, 16, 3), *range(20, len(sizes), 20), len(sizes) - 1):
        share = float((energy_so_far[min(number, len(splits) - 1)] / whole).value)
        print(f"  {number:3}: {float(sizes[number]):9.3g} neutrons, {share:8.2g} of the energy")
    print(f"{float(sum(splits)):.2g} nuclei split, {float(each.to('MeV')):.0f} MeV each")

    # Every third photograph after the first, with the two predictions of it.
    print("the ball of fire, in metres:   all 24.8 kt   17.3 kt   photograph")
    for number in range(0, len(late), 3):
        row = (followed[number], refollowed[number], seen[number])
        print(
            f"  {float(times[number].to('ms')):6.2f} ms"
            + "".join(f"{float(r.value):13.1f}" for r in row)
        )
