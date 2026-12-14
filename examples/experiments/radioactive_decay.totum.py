"""Radioactive decay: every nucleus decides alone, and together they keep time."""

# The library's laws of decay, its table of isotopes, and its rules of chance.
decay = use("decay")
isotope = use("isotopes").isotope
probability = use("probability")

# Carbon-14, with its half-life from the library's table. Each step is a
# thousand years, and `survives` is the chance that one nucleus lasts through
# one step.
carbon = isotope(C, 14)
step = quantity("1000 yr")
survives = decay.chance_to_survive(step, carbon.half_life)


def watch(nuclei, steps, seed):
    """Follow nuclei one by one, and count how many are left after each step."""
    left = [nuclei]
    for i in range(steps):
        # Each nucleus left draws its own fate, by chance.
        outcomes = sample({"stays": survives, "decays": 1 - survives}, left[-1], seed + i)
        left.append(outcomes.count("stays"))
    return left


# Watch 5000 nuclei for 20 steps, twenty thousand years.
START = 5000
left = watch(START, 20, seed=1)


def expected(steps):
    """The average number left."""
    return START * decay.chance_to_survive(steps * step, carbon.half_life)


@theorem
def the_crowd_follows_the_law():
    """Each count strays from the average by less than four spreads."""

    def allowed(steps):
        """Four spreads of a count by chance, for that many steps."""
        chance = expected(steps) / START
        return 4 * sqrt(START * chance * (1 - chance))

    # The spread is the square root of n p (1 - p), for n nuclei that each last
    # with chance p.
    return all(abs(left[i] - expected(i)) < allowed(i) for i in range(1, len(left)))


@theorem
def a_nucleus_does_not_age():
    """One that has already lasted 10,000 years has the same chance as a new one."""
    # Lasting 11 steps is lasting 10 and then one more, as if the two were not
    # linked.
    life = carbon.half_life
    both = decay.chance_to_survive(11 * step, life)
    return probability.independent(both, decay.chance_to_survive(10 * step, life), survives)


@theorem
def carbon_14_becomes_nitrogen():
    """In beta decay a neutron becomes a proton: carbon-14 turns into nitrogen.

    It frees energy, as it must for the decay to happen.
    """
    return decay.beta_decay(carbon).name == "N-14" and decay.beta_energy(carbon) > quantity("0 J")


@theorem
def the_count_tells_the_age():
    """Read the clock backwards, as archaeologists do. This sample is 10,000 years old."""
    # The share left after 10 steps gives an age, which must be within 600 years
    # of the truth.
    found = decay.age(exact(left[10]) / START, carbon.half_life)
    return abs(found - 10 * step) < quantity("600 yr")


# Prints:
#
#          0 years:  5000 ##################################################
#       2000 years:  3908 #######################################
#       4000 years:  3090 ##############################
#       6000 years:  2406 ########################
#       8000 years:  1873 ##################
#      10000 years:  1463 ##############
#      12000 years:  1144 ###########
#      14000 years:   883 ########
#      16000 years:   702 #######
#      18000 years:   547 #####
#      20000 years:   428 ####
#
@main
def watch_carbon_decay():
    """Draw how many nuclei are left every two thousand years, as a bar of #."""
    for i in range(0, len(left), 2):
        print(f"{i * 1000:>6} years: {left[i]:>5} " + "#" * (left[i] * 50 // START))
