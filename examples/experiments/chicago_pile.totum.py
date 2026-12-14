"""The first chain reaction that people started: 45 tons of uranium in a heap of graphite.

On 2 December 1942, under the stands of a football field in Chicago, Enrico Fermi and 48 others
pulled a strip of cadmium out of the pile and watched the neutrons grow. This follows the neutrons.

First, one block of the lattice is built: a lump of uranium oxide in graphite. A neutron is born
fast when a nucleus splits. It slows down by bouncing off carbon, and uranium-238 may swallow it
on the way. Then it wanders until some nucleus catches it. If that is uranium-235 and it splits, new
neutrons are born. Counting them gives the one number that decides everything.

Then the whole pile is run in time, with the few neutrons that come late. Sizes and the measured
growth are from Fermi's report (AECD-3269, 1942; Am. J. Phys. 20, 536, 1952).
"""

# The laws this experiment rests on, each a program in the library.
constants = use("constants")
decay = use("decay")
fission = use("fission")
isotope = use("isotopes").isotope
reactions = use("nuclear_reactions")
simulation = use("simulation")

# `middle` drops the error bound of an estimate. The dice start from 1942, so
# every run throws the same numbers and prints the same.
middle = simulation.middle
dice = simulation.Dice(1942)

# The set-up. Each block is a cube of 8.25 inches, with a lump of 4.72 pounds in the middle.
side = exact("8.25") * quantity("2.54 cm")
lump_mass, lump_density = exact("4.72") * quantity("0.45359237 kg"), quantity("6.10 g/cm^3")
graphite_density = quantity("1.62 g/cm^3")

# The lump is taken as a ball of the same volume: its radius is the cube root of
# 3 V / (4 pi).
lump_volume = lump_mass / lump_density
lump_radius = exp(log(3 * lump_volume / (4 * pi) / quantity("1 cm^3")) / 3) * quantity("1 cm")

# A mole is 6.022e23 of anything, so this turns a mass in g/mol into the mass of
# one molecule. Each molecule of UO2 holds one uranium atom.
mole = quantity("1 g/mol") / constants.avogadro
uranium_crowd = lump_density / (mass(U + O * 2) * mole)  # Atoms in each cubic metre.
carbon_crowd = graphite_density / (mass(C) * mole)

# The share of natural uranium that is uranium-235, about 1 atom in 139.
share = fission.uranium_235.abundance

# How often a slow neutron is stopped for each metre of its way, and by what.
in_lump = {
    "splits uranium-235": uranium_crowd * share * fission.split_area[fission.uranium_235],
    "stays in uranium-235": uranium_crowd * share * fission.capture_area[fission.uranium_235],
    "stays in uranium-238": uranium_crowd * (1 - share) * fission.capture_area[fission.uranium_238],
    # UO2 has two oxygen atoms for each atom of uranium.
    "bounces": uranium_crowd * (fission.bounce_area[U] + 2 * fission.bounce_area[O]),
}
in_graphite = {
    "stays in carbon": carbon_crowd * fission.capture_area[C],
    "bounces": carbon_crowd * fission.bounce_area[C],
}

# Part one: slowing down.
# A neutron is born with about 2 MeV, and it is slow at 0.025 eV, about the
# energy of motion of the atoms around it at room temperature.
fast, slow = quantity("2 MeV"), quantity("0.025 eV")


def slowed():
    """The energies of a neutron that bounces off carbon until it is as slow as the atoms.

    In each bounce it keeps between (11 / 13)^2 and all of its energy, each share as likely as
    any other, because it may hit the nucleus head-on or graze it.
    """
    energies = [fast]
    while energies[-1] > slow:
        keeps = exact("121/169") + exact("48/169") * dice.share()
        energies.append(middle(energies[-1] * keeps))
    return energies


# Slow 300 neutrons down, and count the bounces that each one takes.
paths = [slowed() for _ in range(300)]
bounces, _ = simulation.average(len(path) - 1 for path in paths)

# Uranium-238 swallows neutrons of certain energies, from 6.7 eV upwards. How much it takes depends
# on how much surface the lump shows, because the inside is shaded. The area is measured, summed
# over the logarithm of the energy (Hellstrand, J. Appl. Phys. 28, 1493, 1957).
# The rule takes the lump's surface for each gram of it, in cm^2/g, and gives an
# area in barns.
surface = 4 * pi * lump_radius**2 / lump_mass / quantity("1 cm^2/g")
swallowing = (exact("4.15") + exact("26.6") * sqrt(surface)) * fission.barn

# How many atoms of uranium, and of carbon, one block holds.
uranium_atoms, carbon_atoms = (
    uranium_crowd * lump_volume,
    carbon_crowd * (side**3 - lump_volume),
)

# The risk for each bounce off carbon, while the energy falls through the range of these traps.
steps_per_bounce = reactions.slowing_per_hit(12)
risk = uranium_atoms * swallowing / (carbon_atoms * fission.bounce_area[C] * steps_per_bounce)


def escapes(path):
    """Whether a neutron passes the traps, which are spread here evenly from 5 eV to 10 keV."""
    top, bottom = quantity("10 keV"), quantity("5 eV")

    # Each bounce that leaves the neutron with an energy among the traps is a
    # chance to be caught.
    inside = sum(1 for energy in path if bottom < energy < top)
    chance = middle(risk * steps_per_bounce / log(top / bottom))
    return not any(dice.happens(chance) for _ in range(inside))


# Each path is run past the traps ten times. This is the share of neutrons that
# gets through.
escaped = sum(escapes(path) for _ in range(10) for path in paths) / exact(10 * len(paths))

# Part two: wandering. Flights have random directions and lengths. They are made as long as in
# graphite, the denser of the two for neutrons, and in the lump some of them end in nothing.
densest = middle(sum(in_graphite.values()))
grid = 1_000_000  # The side of the block in whole steps, so that a million flights take seconds.


def flight():
    """One flight, as three whole numbers of steps."""
    # Flights end at random, so their lengths spread out as exp(-rate x): this
    # draws one of them.
    length = -log(dice.share()) / densest
    return tuple(round(middle(length * part / side).value * grid) for part in dice.direction())


# 4096 flights, made once and then drawn from again and again, which saves time.
flights = [flight() for _ in range(4096)]


def endings(rates):
    """What may happen at the end of a flight, with the chances piled up as whole numbers."""
    # Each chance is the rate of that ending over the rate in graphite, the
    # highest. What is left over is "nothing": the flight goes on. That happens
    # in the lump, which stops fewer neutrons.
    piled, total = [], exact(0)
    for what, rate in rates.items():
        total += middle(rate / densest).value
        piled.append((round(total * 2**32), what))
    return [*piled, (2**32, "nothing")]


# The endings in each part, and `reach`: the lump's radius, squared, in steps. A
# point closer to the middle than that is in the lump.
lump_endings, graphite_endings = endings(in_lump), endings(in_graphite)
reach = round((middle(lump_radius / side).value * grid) ** 2)


def wander():
    """Follow one slow neutron from somewhere in the graphite until a nucleus catches it."""
    while True:
        # Start at a random place in the block, outside the lump, in the
        # graphite that slows it.
        x, y, z = (dice.below(grid) - grid // 2 for _ in range(3))
        if x * x + y * y + z * z > reach:
            break
    flown = 0
    while True:
        a, b, c = flights[dice.below(4096)]

        # Leaving a block on one side is entering the next one on the other.
        x, y, z = ((p + grid // 2) % grid - grid // 2 for p in (x + a, y + b, z + c))
        flown += 1

        # At the end of each flight, a throw of the dice decides what the
        # nucleus there does.
        mark = dice.below(2**32)
        here = lump_endings if x * x + y * y + z * z <= reach else graphite_endings
        what = next(what for end, what in here if mark < end)
        if what not in ("bounces", "nothing"):
            return what, flown


# Follow 6000 slow neutrons, count how each one ends, and keep the share that
# split uranium-235.
fates = [wander() for _ in range(6000)]
counted = {}
for what, _ in fates:
    counted[what] = counted.get(what, 0) + 1
splitting = exact(counted["splits uranium-235"]) / len(fates)

# The new neutrons: thrown one split at a time, and the late ones added.
late = sum(part for _, part in fission.late_neutrons)
thrown_out = simulation.piled(fission.neutrons_at_once)
born, _ = simulation.average(dice.pick(thrown_out) for _ in range(20_000))

# The table counts the neutrons that come at once. The late ones add their share
# on top of these.
born = born / (1 - late)

# The one number: how many new neutrons each neutron gives rise to. The blocks
# repeat without end, so no neutron is lost through the border here.
factor = escaped * splitting * born

# How long a generation lasts: the way that a slow neutron flies, at its usual speed.
way = sum(flown for _, flown in fates) / exact(len(fates)) / densest
generation = middle(way / fission.slow_speed)

# Part three: the pile as a whole, in time. With every strip out, Fermi saw the neutrons double each
# minute. That fixes by how much the pile was above 1, once its borders had lost their share.
# Doubling each minute is growing by a factor of e in 1 min / ln 2, about 87 s.
growth = quantity("1 min") / log(2)


def needed(late_neutrons):
    """The factor, above 1, with which the neutrons grow e-fold in this time (Nordheim, 1946)."""
    # Each group of late neutrons adds its share, less the longer it waits
    # compared with the growth.
    waits = sum(
        part / (1 + growth / decay.mean_life(half_life)) for half_life, part in late_neutrons
    )
    return 1 + middle(generation / growth + waits).value


# What the factor of the whole pile must have been, to grow as fast as Fermi
# saw.
strips_out = needed(fission.late_neutrons)


def run(factor, late_neutrons, seconds):
    """Follow the neutrons in the pile, one generation at a time, and note them each second.

    A part of the new neutrons does not come at once. It waits in nuclei that have yet to decay. The
    pile has been steady before, so as many wait as that takes.
    """
    # Whole numbers, scaled by 2^64 and 2^40, keep the sums exact and fast.
    unit = 2**64
    fade = [middle(generation / decay.mean_life(half_life)).value for half_life, _ in late_neutrons]
    parts = [part for _, part in late_neutrons]
    waiting = [round(part / rate * unit) for part, rate in zip(parts, fade, strict=True)]
    neutrons, history = unit, [exact(1)]
    gains = [round(part * factor * 2**40) for part in parts]
    at_once = round((1 - sum(parts)) * factor * 2**40)
    fades = [round(rate * 2**40) for rate in fade]
    per_second = round((quantity("1 s") / generation).value)

    # In each generation, some of the waiting nuclei let their neutron go, and
    # the new neutrons are split between those that come at once and those that
    # join each group of waiting nuclei.
    for _ in range(seconds):
        for _ in range(per_second):
            freed = [w * rate >> 40 for w, rate in zip(waiting, fades, strict=True)]
            waiting = [
                w - out + (neutrons * gain >> 40)
                for w, out, gain in zip(waiting, freed, gains, strict=True)
            ]
            neutrons = (neutrons * at_once >> 40) + sum(freed)
        history.append(exact(neutrons) / unit)
    return history


# Four minutes with the late neutrons, and ten seconds as if every neutron came
# at once.
history = run(strips_out, fission.late_neutrons, 240)
all_at_once = run(strips_out, [], 10)


@theorem
def about_115_bounces_slow_a_neutron_down():
    """Followed bounce by bounce, as the law of averages in `nuclear_reactions` says."""
    return abs(bounces - reactions.hits_to_slow(12, fast, slow)) < 2


@theorem
def most_neutrons_get_past_uranium_238():
    """Lumps shade their inside. This was the idea of Fermi and Szilard that made it work."""
    return exact("0.85") < escaped < exact("0.93")


@theorem
def about_half_of_the_slow_neutrons_split_a_nucleus():
    """The graphite, though a hundred times heavier in atoms, takes one in ten or so."""
    lost = exact(counted["stays in carbon"]) / len(fates)
    return exact("0.45") < splitting < exact("0.55") and exact("0.05") < lost < exact("0.15")


@theorem
def each_neutron_gives_rise_to_slightly_more_than_one():
    """Fermi measured 1.039 for blocks like this. Counting neutrons here gives that to 5%.

    The table of areas is for pure graphite, and his was not quite. The neutrons that fast ones
    knock out of uranium-238, about 3 in 100, are left out here.
    """
    # 1.039 is Fermi's measurement. `factor` is what counting neutrons here
    # predicts.
    return factor > 1 and abs(factor / exact("1.039") - 1) < exact("0.05")


@theorem
def the_pile_doubles_every_minute():
    """Once the start has settled. Fermi wrote: a factor of 2 every minute."""
    # The measured doubling set `strips_out`. Run in time, the pile must show
    # that doubling back.
    return all(
        abs(history[second + 60] / history[second] - 2) < exact("0.05")
        for second in range(120, 181, 20)
    )


@theorem
def it_was_less_than_a_thousandth_above_one():
    """His estimate was 1.0006. Late neutrons were not known as well then."""
    # The factor follows from the doubling that Fermi measured, and from the
    # late neutrons.
    return exact("1.0005") < strips_out < exact("1.001")


@theorem
def without_late_neutrons_nobody_could_have_steered_it():
    """The same pile would have grown 69-fold in ten seconds, instead of by 37%.

    With no late ones, each generation simply multiplies the one before it.
    """
    # Ten seconds of generations, each multiplying the neutrons by the same
    # factor.
    generations = round((quantity("10 s") / generation).value)
    law = reactions.neutrons_after(generations, middle(strips_out))
    return (
        abs(all_at_once[10] / law - 1) < exact("0.01")
        and 65 < all_at_once[10] < 75
        and exact("1.3") < history[10] < exact("1.4")
    )


# Prints:
#
#     one block: 20.955 cm wide, with a lump 8.75171354 ± 1.9e-10 cm across
#     bounces to slow down: 116, and 90% get past the traps
#       splits uranium-235    48.4%
#       stays in carbon       10.9%
#       stays in uranium-235  9.2%
#       stays in uranium-238  31.5%
#     each neutron gives rise to 1.055 (measured: 1.039)
#     a generation lasts 1.73 ms
#     with all strips out the factor is 1.00073
#        0 s    1.00  ###
#       30 s    1.80  #####
#       60 s    2.59  ########
#       90 s    3.67  ###########
#      120 s    5.20  ################
#      150 s    7.36  ######################
#      180 s   10.40  ###############################
#      210 s   14.72  ############################################
#      240 s   20.81  ##############################################################
#
@main
def run_the_pile():
    """Print the block, the bounces, the fates, and the pile in time."""
    print(f"one block: {side.show('cm')} wide, with a lump {(2 * lump_radius).show('cm')} across")
    print(
        f"bounces to slow down: {float(bounces):.0f}, and {float(escaped):.0%} get past the traps"
    )
    for what, number in sorted(counted.items()):
        print(f"  {what:21} {float(exact(number) / len(fates)):.1%}")
    print(f"each neutron gives rise to {float(factor):.3f} (measured: 1.039)")
    print(f"a generation lasts {float(generation.value) * 1000:.2f} ms")
    print(f"with all strips out the factor is {float(strips_out):.5f}")
    for second in range(0, 241, 30):
        print(f"{second:4} s  {float(history[second]):6.2f}  " + "#" * round(history[second] * 3))
