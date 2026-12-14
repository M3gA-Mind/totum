"""Air is not an element, and nothing is lost when things burn (Lavoisier, 1789).

Lavoisier kept mercury near its boiling point for twelve days, under a bell of air. Red flakes
formed, and a part of the air was gone. Then he heated the flakes harder, and got back mercury and
a gas in which a candle burns brightly. He called it oxygen, and so ended the theory that burning
things give something off (Elements of Chemistry, translated by Robert Kerr, part I, chapter 3).

His balance is tested here against weights of atoms that nobody knew for another century.

Then the same bell is filled with molecules. Flakes form whenever oxygen meets hot mercury, and fall
apart again when they are hot enough. How often is fixed only up to the unit of time, as nobody
measured it. Which of the two wins follows from pressures measured over the flakes in 1913.
"""

# The laws this experiment builds on.
conservation = use("conservation")
constants = use("constants")
equilibrium = use("equilibrium")
gases = use("gases")
matter = use("matter")
simulation = use("simulation")

# French measures, from the tables at the back of the same book.
grain = exact("0.8194") * quantity("64.79891 mg")
cubic_inch = exact("1.211278") * quantity("2.54 cm") ** 3

# What Lavoisier measured, in the chapter named above: 45 grains of red flakes
# gave back 41.5 grains of mercury and 7 to 8 cubic inches of gas. His 50 cubic
# inches of air had shrunk to 42 or 43.
flakes, mercury_back = 45 * grain, exact("41.5") * grain
gas_least, gas_most = 7 * cubic_inch, 8 * cubic_inch
air_before, air_after = 50 * cubic_inch, (42 * cubic_inch, 43 * cubic_inch)

# "28 inches of the barometer and 10 degrees", which Kerr gives as 54.5 degrees Fahrenheit. A French
# inch of mercury is 1.065977 English ones.
pressure = (
    quantity("13595.1 kg m^-3")
    * constants.standard_gravity
    * (28 * exact("1.065977") * quantity("2.54 cm"))
)
temperature = quantity("285.65 K")

# Mercury, and the red flakes, which are mercury oxide.
mercury = molecule(Hg)
red_flakes = molecule(Hg + O)

# The flakes form from mercury and oxygen. `balance` finds how many of each, and
# the reverse gives the mercury back.
burn = balance(mercury + oxygen >> red_flakes)
undo = burn.reverse()


# What stands over red flakes that are heated on their own, in millimetres of mercury (Taylor and
# Hulett, J. Phys. Chem. 17, 565, 1913). A third of it is oxygen, and the rest is mercury.
celsius = exact("273.15")
over_flakes = {360: 90, 400: 231, 450: 810, 480: 1581}


def balance_point(total):
    """Mercury pressure squared times oxygen pressure, where as many flakes form as fall apart."""
    return (exact(2 * total) / 3) ** 2 * exact(total) / 3


# The logarithm is a straight line in 1 / temperature, if the heat of the reaction is the same
# at each. The line is drawn through the points at 400 and 480 degrees. The one at 360 is off it, as
# a theorem below shows.
def _line(t):
    """One over the temperature in kelvin, for one in degrees Celsius."""
    return 1 / (t + celsius)


# The slope of the line. Turned negative and times the gas constant, it is the
# heat that the reaction takes in.
slope = log(balance_point(1581) / balance_point(231)) / (_line(480) - _line(400))


def balance_at(t):
    """The same product at any temperature, in degrees Celsius."""
    return simulation.middle(balance_point(231) * exp(slope * (_line(t) - _line(400)))).value


# The bell, with 5000 molecules of air. 1 of 5 is oxygen: that is 0.2095 of 760 mm, less what the
# vapour of mercury, near its boiling point at 350 degrees, pushes aside, which is not counted.
vapour = 673  # CRC Handbook.
molecules, share = 5000, exact("0.2095")


def bell(t, flakes, oxygen_, rounds, dice, mercury_vapour=vapour):
    """Let things happen one by one: an oxygen molecule turns into two flakes, or the reverse.

    For each molecule the chance to be caught grows as the square of the mercury pressure. The
    chance that a pair of flakes falls apart is as large as the balance point demands, with a
    surface that stays the same while there are flakes. Gives the oxygen after each round.
    """
    each = 760 / exact(molecules)  # The pressure that one molecule makes.
    ready = balance_at(t) / mercury_vapour**2 / each  # Molecules of oxygen that would balance.
    left = [oxygen_]
    for _ in range(rounds):
        # Oxygen is caught in proportion to how much is left, and flakes fall
        # apart at the rate `ready` while there are any. One of the two happens,
        # picked at random.
        falls_apart = ready if flakes else 0
        if dice.share() * (oxygen_ + falls_apart) < oxygen_:
            flakes, oxygen_ = flakes + 2, oxygen_ - 1
        elif flakes:
            flakes, oxygen_ = flakes - 2, oxygen_ + 1
        left.append(oxygen_)
    return left


# Chance that repeats: the same seed gives the same run each time. The bell
# starts with its share of oxygen, and no flakes.
dice = simulation.Dice(1789)
at_first = round(molecules * share)
warm = bell(350, 0, at_first, 4000, dice)  # Near the boiling point of mercury, as in the bell.

# The flakes alone in a small retort, where their vapour is led away and cools down.
hot = bell(480, 2000, 0, 4000, dice, mercury_vapour=300)


def turns_at(oxygen_pressure, mercury_pressure):
    """The temperature at which flakes are as likely to form as to fall apart, to a tenth."""
    wanted = mercury_pressure**2 * oxygen_pressure
    return next(exact(t) / 10 for t in range(3000, 6000) if balance_at(exact(t) / 10) > wanted)


def off_the_line(t):
    """How much higher the measured pressure is than that of the line, as a share."""
    return exp(log(balance_point(over_flakes[t]) / balance_at(t)) / 3) - 1


@theorem
def three_of_the_four_pressures_lie_on_one_line():
    """At 450 degrees it fits to 1%. At 360 they found a fifth more, and it is not known why."""
    return abs(off_the_line(450)) < exact("0.01") and (
        exact("0.2") < off_the_line(360) < exact("0.25")
    )


@theorem
def the_same_heat_is_found_with_a_calorimeter():
    """From the line, and from the heats of formation in the JANAF tables: 304 kJ each, to 1%.

    So the line is to be trusted, and not the point at 360 degrees. With that one the heat
    would be 7% too low.
    """
    # The heat that the line of measured pressures gives.
    from_pressures = -slope * quantity("1 K") * constants.gas_constant

    # Heats of formation from the JANAF tables: of the red flakes, and of
    # mercury vapour. Two flakes make two of vapour and one oxygen, whose heat
    # of formation is zero.
    flakes_, vapour_ = quantity("-90.789 kJ/mol"), quantity("61.38 kJ/mol")
    return abs(from_pressures / (2 * (vapour_ - flakes_)) - 1) < exact("0.01")


@theorem
def in_the_bell_the_air_loses_its_oxygen():
    """Nearly all would go in the end. Lavoisier saw it stop after a sixth of the air was gone.

    So his bell had not come to its balance, though he thought so. This model does not say why.
    """
    gone = exact(warm[0] - warm[-1]) / molecules
    return gone > exact("0.2") > gas_most / air_before


@theorem
def heated_harder_the_flakes_give_everything_back():
    """All 2000 fall apart into 1000 molecules of oxygen, one for two, as the equation says."""
    return max(hot) == hot[-1] == 1000


@theorem
def the_same_two_things_go_one_way_or_the_other():
    """In air, with mercury vapour at 1 atmosphere, it turns around at some 450 degrees."""
    turn = turns_at(760 * share, 760)
    return 440 < turn < 465


@theorem
def the_balance_is_the_one_of_the_law():
    """`equilibrium` uses the equation of the reaction: 2 Hg + O2, with the flakes left out."""
    one = quantity("1 mol/L")  # Solids are left out, so the flakes count as 1.

    # 540 and 270 make the 810 mm measured over the flakes at 450 degrees, two
    # thirds of it mercury.
    gas = {mercury: 540 * one, oxygen: 270 * one, red_flakes: one}
    quotient = equilibrium.reaction_quotient(reaction(2 * red_flakes >> 2 * mercury + oxygen), gas)
    return quotient == balance_point(810)


@theorem
def the_reaction_can_go_both_ways_and_loses_nothing():
    """Balanced, it is 2 Hg + O2 -> 2 HgO, and no mass is lost either way."""
    return burn == reaction(2 * mercury + oxygen >> 2 * red_flakes) and all(
        conservation.mass_is_conserved(r) for r in (burn, undo)
    )


@theorem
def the_flakes_give_back_their_mercury():
    """He got 41.5 grains out of 45, or 92.2%. The weights of the atoms say 92.6%."""
    share = mass(mercury) / mass(red_flakes)
    return abs(mercury_back / flakes - share) < exact("0.005")


@theorem
def the_missing_weight_is_the_gas():
    """What the flakes lost, as oxygen, fills 6.9 cubic inches. He collected 7 or 8.

    That is just outside, but he gives weights to half a grain, so each may be off by a quarter.
    The loss is then from 3 to 4 grains, or from 5.9 to 7.9 cubic inches.
    """

    def volume(grains):
        """The volume that so many grains of oxygen fill, at his pressure and
        temperature."""
        moles = grains * grain / (mass(oxygen) * quantity("1 g/mol"))
        return gases.ideal_gas_volume(pressure, moles, temperature)

    # The middle of the loss, 3.5 grains, and the least and most it can be.
    middle = volume(exact("3.5"))
    return abs(middle - exact("6.9") * cubic_inch) < cubic_inch / 10 and (
        volume(3) < gas_least < volume(4) < gas_most
    )


@theorem
def the_air_lost_what_the_flakes_gave_back():
    """It shrank by 7 to 8 cubic inches too."""
    lost = [air_before - after for after in air_after]
    return min(lost) == gas_least and max(lost) == gas_most


@theorem
def not_all_the_oxygen_was_used():
    """A sixth of the air was gone. A little over a fifth is oxygen, so some had been left."""
    return gas_most / air_before < exact("0.2095")


# Prints:
#
#     to make the flakes: 2 Hg + O2 -> 2 HgO
#     to undo it:         2 HgO -> 2 Hg + O2
#     mercury in the flakes: 92.2% weighed, 92.6% from atoms
#     oxygen in the bell, as a share of the air, while the mercury is kept hot:
#       21.0%, 11.0%, 1.0%, 0.0%, 0.0%, 0.0%, 0.0%, 0.0%, 0.0%
#     above 452 degrees the flakes fall apart in air
#
@main
def heat_the_mercury():
    """Print the reaction, the weights, the model bell, and where the flakes
    fall apart."""
    print(f"to make the flakes: {burn}")
    print(f"to undo it:         {undo}")

    # The share of mercury that Lavoisier weighed, beside the one from the
    # weights of atoms.
    weighed, from_atoms = (mercury_back / flakes).value, mass(mercury) / mass(red_flakes)
    print(
        f"mercury in the flakes: {float(weighed):.1%} weighed, {float(from_atoms):.1%} from atoms"
    )

    # Every 500th step of the bell kept near the boiling point of mercury.
    print("oxygen in the bell, as a share of the air, while the mercury is kept hot:")
    print("  " + ", ".join(f"{left / molecules:.1%}" for left in map(float, warm[::500])))
    print(f"above {float(turns_at(760 * share, 760)):.0f} degrees the flakes fall apart in air")
