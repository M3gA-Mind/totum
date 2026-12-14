# Learn Totum

This tour takes about fifteen minutes. Every program in it is complete. On the website, you can
change each one and check it in your browser. A test runs them all, so they work as written.

You need no chemistry beyond knowing that water is H2O, and only a little Python.

## Balance a reaction

A reaction moves atoms around. It never makes or destroys them, so both sides must have the same
atoms. This one does not balance. Check it, read what is off, and fix the numbers:

```python totum fails
burn = reaction(methane + oxygen >> carbon_dioxide + water)


@main
def burn_methane():
    """Print the reaction, once it balances."""
    print(burn)
```

Methane needs two molecules of oxygen, and gives two of water. Write `2 * oxygen` and `2 * water`,
and the error goes away.

`methane` and `water` are ready to use, like other common molecules. `@main` marks where the
program starts. It runs last, and only if everything else holds.

## Let it find the numbers

`balance` works out the smallest whole numbers for you:

```python totum
@main
def balance_some_reactions():
    """Print three reactions, each balanced with the smallest whole numbers."""
    print(balance(propane + oxygen >> carbon_dioxide + water))
    print(balance(glucose >> ethanol + carbon_dioxide))
    print(balance(hydrogen_sulfide + sulfur_dioxide >> molecule(S * 8) + water))
```

`S` is an atom of sulfur, and every element is there under its symbol. Adding and multiplying atoms
gives a formula, and `molecule` makes a substance of it.

## Claim something

An `assert` is a claim on one line. A theorem is a claim with a name, and can take several steps.
The checker reports every claim that is false:

```python totum fails
assert mass(water) == exact("18.015")
assert mass(methane) < mass(water)
assert mass(ethanol) < mass(water)


@theorem
def the_oxygen_runs_out():
    """5 methane burn in 6 oxygen until the oxygen is gone. 2 are left."""
    burn = reaction(methane + 2 * oxygen >> carbon_dioxide + 2 * water)
    after = simulate([burn], 5 * methane + 6 * oxygen, steps=100)
    return amount(oxygen, after) == 0 and amount(methane, after) == 2
```

One of these is wrong, as ethanol is heavier than water. Turn its `<` around.

Numbers are exact. `18.015` would be rounded by the computer, so write `exact("18.015")`, and
`1 / 10 + 2 / 10 == 3 / 10` is simply true.

## Draw a molecule

Two molecules can have the same atoms and still differ in how these are joined. Draw the bonds with
`-`, and hang atoms from others with brackets:

```python totum
# Drinking alcohol, and an old anaesthetic.
drinkable = molecule(C(H * 3) - C(H * 2) - O - H)
anaesthetic = molecule(C(H * 3) - O - C(H * 3))

# The same atoms, joined differently. SMILES writes a molecule as text.
assert formula(drinkable) == formula(anaesthetic)
assert drinkable != anaesthetic
assert drinkable == ethanol == read_smiles("CCO")


@main
def compare_them():
    """Print both molecules as SMILES, the way chemists write them as text."""
    print(write_smiles(drinkable))
    print(write_smiles(anaesthetic))
```

Leave out a hydrogen and the checker notices that an atom is missing a bond.

## Let a molecule react

Chemists draw reactions with curly arrows, which show where electrons go. A `site` is an atom that takes
part, an `arrow` moves a pair of electrons, and a `mechanism` is the two together. Here a base takes a
hydrogen, bromine leaves, and a double bond forms between two carbons:

```python totum
# The atoms that take part: a base, the hydrogen it takes, two carbons,
# and the bromine.
base, hydrogen, near, far, leaving = site(O, charge=-1), site(H), site(C), site(C), site(Br)

# The base takes the hydrogen, its bond becomes a double bond,
# and the bromine leaves.
elimination = mechanism(
    (base, hydrogen - near - far - leaving),
    arrow(base, base - hydrogen),
    arrow(hydrogen - near, near - far),
    arrow(far - leaving, leaving),
)

# Hydroxide, OH-, meets 2-bromobutane.
hydroxide = ion(O(H, charge=-1))
bromide = molecule(C(H * 3) - C(H, Br) - C(H * 2) - C(H * 3))

# Each way to fit the sites onto these molecules gives one outcome.
ways = elimination(hydroxide, bromide)

assert len(ways) == 2


@main
def see_where_the_double_bond_can_go():
    """Print what each way makes, as SMILES."""
    for way in ways:
        for product in way.products.amounts:
            print(write_smiles(product))
```

Nothing says what comes out. The charges and bonds follow from the arrows. It finds both places for the
double bond, and not which one forms more. That depends on energy, which the library has laws for.

## Use units

A quantity is a number with a unit. Units follow along in every step, and adding joules to kelvin
is an error:

```python totum
# A mug of tea, the heat to warm 1 g of water by 1 degree, and a kettle.
tea = quantity("250 g")
heat_for_water = quantity("4.184 J/g/K")
kettle = quantity("2 kW")

# The heat to warm the tea by 80 degrees, over the power, is a time.
time = tea * heat_for_water * quantity("80 K") / kettle

assert quantity("41 s") < time < quantity("42 s")


@main
def boil_water_for_tea():
    """Print how long the kettle takes, in seconds."""
    print(time.show("s"))
```

## Use what was measured

Measurements are never exact. `measured` keeps the error, and each later step carries it along.
Where the errors leave a question open, the checker refuses to guess:

```python totum
# The speed of light is exact, by definition. The electron mass is measured.
speed_of_light = quantity("299792458 m/s")
electron_mass = measured("9.1093837139(28)e-31 kg", "CODATA 2022")

# Einstein's E = m c^2: the energy that the mass of an electron stands for.
energy = electron_mass * speed_of_light**2


@theorem
def an_electron_holds_almost_511_kiloelectronvolts():
    """The energy of an electron's mass is within 1 eV of 510.999 keV."""
    return abs(energy - quantity("510.999 keV")) < quantity("1 eV")


@main
def weigh_an_electron():
    """Print that energy, with the error the measurement leaves."""
    print(energy.show("keV"))
```

The result says that this theorem rests on a measurement. If the measurement is wrong, so may the
theorem be.

## Repeat a measurement

A bound is the worst case, so repeating a measurement does not shrink it. What chance does is
another question, and `errors` answers it. Some errors differ each time and average out. Others, such
as a ruler that is too short, are the same every time:

```python totum
errors = use("errors")

# Each reading scatters by 3 mm, and the ruler is off by up to 1 mm every time.
scatter, ruler = quantity("3 mm"), quantity("1 mm")


@theorem
def repeating_helps():
    """The mean of 100 readings scatters less than half as much as one."""
    return errors.spread_of_mean(scatter, ruler, 100) < scatter / 2


@theorem
def repeating_never_mends_the_ruler():
    """Even a million readings keep the whole error of the ruler."""
    return errors.spread_of_mean(scatter, ruler, 1000000) > ruler


@main
def measure_again_and_again():
    """Print the spread of the mean of 1, 10, 100 and 1000 readings."""
    for times in (1, 10, 100, 1000):
        print(times, errors.spread_of_mean(scatter, ruler, times).show("mm"))
```

Interference and noise move results too. `decoherence` says how stripes fade as something learns the
path, and `noise` how much a reading trembles from heat and from counting.

## Build on the laws of nature

The library describes the physical world, from quarks to the expansion of the universe. `use` brings
in one part of it:

```python totum
hydrogen_atom = use("hydrogen")
isotopes = use("isotopes")

# The light that ordinary hydrogen gives off when its electron falls
# from level 3 to level 2.
red = hydrogen_atom.wavelength(3, 2, isotopes.isotope(H, 1))


@theorem
def hydrogen_glows_red():
    """Its wavelength is between 620 and 750 nm, which the eye sees as red."""
    return quantity("620 nm") < red < quantity("750 nm")


@main
def look_at_a_hydrogen_lamp():
    """Print the wavelength in nanometres."""
    print(red.show("nm"))
```

The [map of the library](specs/world.md) shows every part and what it rests on.

## Make a black hole

Squeeze anything enough, and light can no longer leave it. How small would the Sun have to be, and
what stops it from getting there?

```python totum
curved = use("curved_spacetime")
dead = use("compact_stars")
sun = use("orbits").sun
solar_mass = use("stars").solar_mass

# How small the Sun would have to be to hold its light in,
# and how small its electrons let it be.
edge = curved.schwarzschild_radius(sun.pull)
dwarf = dead.white_dwarf_of(solar_mass)


@theorem
def the_sun_will_not_become_a_black_hole():
    """Its electrons hold the Sun up, far larger than a black hole."""
    return solar_mass < dead.heaviest_white_dwarf(2) and dwarf.radius > 1000 * edge


@main
def squeeze_the_sun():
    """Print both sizes, in kilometres."""
    print(f"a black hole: {float(edge.value) / 1000:.1f} km")
    print(f"a white dwarf: {float(dwarf.radius.value) / 1000:.0f} km")
```

It would have to fit within 3 km. But when it has burned out, its electrons stop it at about 5,700
km, as no two of them can share a state. A star that leaves over 1.46 suns behind has no such luck.

## Entangle two qubits

A qubit is anything with two states, called 0 and 1, such as a spin that points up or down. It can
also be in a *superposition*: both at once, each with an amplitude. A *gate* changes it. `qubits` has the gates:

```python totum
q = use("qubits")

# Two qubits, both 0. A Hadamard gate puts the first one in an even superposition of 0 and 1.
# The other gate flips the second one wherever the first is 1.
pair = q.run(q.start(2), q.hadamard(0), q.controlled_not(0, 1))


@theorem
def they_always_agree():
    """Each is 0 or 1 by chance, but never one of each."""
    return q.chances(pair) == {(0, 0): 1 / 2, (1, 1): 1 / 2}


@theorem
def one_answer_settles_the_other():
    """Once the first is found to be 1, the second surely is 1 too."""
    chance, after = q.measure(pair, 0)[(1,)]
    return chance == 1 / 2 and q.chances(after) == {(1, 1): 1}


@theorem
def it_is_more_than_two_coins_that_match():
    """Coins glued together also agree, so ask a second question: a Hadamard gate on each first.

    The pair still always agrees. Two qubits that are surely 00, or surely 11, then give all four
    outcomes equally often, and so does any mixture of the two. So the pair is entangled.
    """
    look = (q.hadamard(0), q.hadamard(1))
    coins = [q.chances(q.run(q.basis(side, side), *look)) for side in (0, 1)]
    return q.chances(q.run(pair, *look)) == q.chances(pair) and all(
        set(chances.values()) == {1 / 4} and len(chances) == 4 for chances in coins
    )


@main
def show_the_pair():
    """Print each outcome with its chance."""
    for outcome, chance in q.chances(pair).items():
        print(outcome, float(chance))  # (0, 0) 0.5, and (1, 1) 0.5
```

The claims say `==` and not "nearly", because the square root of 1/2 inside the Hadamard gate is kept
exactly. A state may have at most 4096 outcomes, which is 12 qubits if all of them can happen.

From here, [`quantum_information`](../src/lib/information/quantum_information.totum.py) moves a state
without sending it, [`quantum_algorithms`](../src/lib/information/quantum_algorithms.totum.py) finds
the factors of 15, and [`physical_qubits`](../src/lib/information/physical_qubits.totum.py) works out
which pulse makes a gate on a real electron. The
[first teleportation](../examples/experiments/teleportation.totum.py) compares all this with a
laboratory.

## Let time run

Laws say what holds. To see what happens, put things into a world and say which rules act. Its clock
ticks in milliseconds, and you can go to any tick, forwards or back:

```python totum
bodies = use("moving_bodies")

# A ball of 1 kg, 20 m up and still, in a world where it moves and falls.
ball = bodies.body(quantity("1 kg"), [quantity("20 m")], [quantity("0 m/s")])
start = world().add("ball", ball).let(bodies.moves, bodies.falls)
later = start.after(quantity("2 s"))


@theorem
def after_two_seconds_it_is_almost_down():
    """Dropped from 20 m, the ball is below 0.4 m after two seconds."""
    return quantity("0 m") < later.ball.place[0] < quantity("0.4 m")


@theorem
def going_back_leads_to_the_start():
    """Two seconds back from there, the world is just as it started."""
    return later.before(quantity("2 s")) == start


@main
def watch_it_fall():
    """Print the height of the ball at four moments."""
    for time in ("0 s", "500 ms", "1 s", "2 s"):
        print(time, start.at(quantity(time)).ball.place[0].show("m"))
```

The first theorem rests on steps in time: the world moved tick by tick, which is close to the truth
but has no bound on its error. The second does not, because the world remembers where it started.

## Respect the limits of a law

Most laws hold only within a range. Newton's rule for the energy of motion fails for fast things,
and the checker does not let you use it there:

```python totum fails
mechanics = use("mechanics")

# Newton's energy of motion, half m v^2, at a third of the speed of light.
mass_of_ball = quantity("1 kg")
speed = quantity("100000 km/s")
energy = mass_of_ball * speed**2 / 2


@theorem
def a_ball_at_a_third_of_the_speed_of_light():
    """Newton's half m v^2, for a ball too fast for his law."""
    return mechanics.energy_of_motion(energy, mass_of_ball, speed)
```

Try `100 km/s`, which is slow enough. For the fast ball, use `relativity`, the deeper theory.

## Search, and keep every guess

To look for something nobody told you, let a program guess. Guesses are cheap, so what counts is a
strict judge and a list of everything that was tried:

```python totum
# The cases are four molecules. A claim known to hold and one known
# to fail test the judge.
@question(holds=["hydrogen <= 4 * carbon"], fails=["hydrogen >= 2 * carbon"])
def hydrocarbons():
    """How many hydrogen atoms can carbon atoms hold?"""
    known = {"methane": methane, "ethane": ethane, "ethylene": ethylene, "benzene": benzene}
    return {name: {"carbon": count(C, m), "hydrogen": count(H, m)} for name, m in known.items()}


# Every guess and its fate is kept in this file.
tried = record(hydrocarbons, "hydrocarbons.jsonl")


@main
def guess():
    """Try 12 guesses, hydrogen <= a * carbon + b, and print their fates."""
    for a in range(1, 5):
        for b in range(3):
            tried.try_claim(f"hydrogen <= {a} * carbon + {b}")
    print(tried)
    print(tried["hydrogen <= 2 * carbon + 1"])
    print(tried["hydrogen <= 2 * carbon + 2"])
```

A question lists cases. One case that breaks a guess is enough to reject it, and is kept as the
reason. What is left was true four times, which is no proof. Add `propane` to the cases, and see
whether the last guess survives.

The guesses and their fates are in `hydrocarbons.jsonl`, which the program writes beside itself. They are
judged again each time the file is read, so a false fate in it is found.
[Records of a search](specs/records.md) has the details, and
[an example](../examples/searching_graphs.totum.py) searches for laws about flat molecules.
[A longer search](research/flat-molecules/README.md) of that kind ended with six laws.
An AI wrote proofs of them, which no mathematician has checked. Five related claims are still open.
[Another](research/invented-forces/README.md) made up forces, and asked which ones give two bodies a rhythm.

## Leave a step open

Some claims are too hard for one sitting. Write the plan first, and let `sorry` stand in for what is missing.
Calling a theorem inside another one uses it as a step:

```python totum
known = [methane, ethane, propane, butane, isobutane, ethylene, acetylene, benzene]


@theorem
def carbon_holds_few_hydrogens():
    """A molecule of n carbons holds at most 2 n + 2 hydrogens."""
    seen = all(count(H, m) <= 2 * count(C, m) + 2 for m in known)
    return seen and sorry("one more carbon makes room for at most two more hydrogens")


@theorem
def ten_carbons_hold_at_most_22():
    """A step that waits for the one above: 10 carbons hold at most 22 H."""
    return carbon_holds_few_hydrogens() and 2 * 10 + 2 == 22
```

`totum --sorries carbon.totum.py` does not call it `ok`, and lists each missing step and what waits for it:

```text
carbon.totum.py: not finished (2 theorems; resting 2 on sorry)
  carbon.totum.py:7: theorem 'carbon_holds_few_hydrogens'
    to show: one more carbon makes room for at most two more hydrogens
    waiting for it: theorem 'ten_carbons_hold_at_most_22'
```

[Unfinished proofs](specs/sorry.md) has the rest.

## Prove it for every case

A number from `unknown` is one that nobody has chosen. A claim about it needs a proof, and not an example:

```python totum
# Two masses above zero, and a number, that nobody has chosen.
m, n = unknown("m", "kg", above=0), unknown("n", "kg", above=0)
x = unknown("x")


@theorem
def two_masses_move_like_less_than_either():
    """The reduced mass, which stands in for both when two bodies circle each other."""
    return m * n / (m + n) < m


@theorem
def a_size_is_the_number_or_its_opposite():
    """An `if` takes cases: this is run where `x > 0`, and again where it is not."""
    if x > 0:
        return show(abs(x) == x)
    return show(abs(x) == -x)
```

The second theorem has to hold on both runs, and then it holds in every case.
[Proofs for every case](specs/every-case.md) shows how to say that something lasts for ever.
If you do not want to trust the prover, `totum --proofs FILE` writes each proof down, and
[a small program](specs/certificates.md) checks it step by step.

## Where next

- Read [the language reference](specs/language.md). It is one page, and beside it are
  [the values](specs/values.md) that its words give back, and [the command](specs/command.md).
- Open an experiment, such as the
  [double slit](../examples/experiments/double_slit.totum.py), and change it.
- Ask on [Discord](https://discord.tinyhumans.ai/) when something is unclear.
