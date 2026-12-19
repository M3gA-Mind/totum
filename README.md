# Totum

**A formal programming language to understand our entire world, with the laws of nature built in.**

Totum checks whether a reaction balances or a satellite stays in orbit. If a claim fails, it points to the line and explains why.
Python files ending in `.totum.py` can build on over 180 programs, from quarks to the expansion of the universe.
Euclidean points use exact coordinates, so the squared distance from `(0, 0)` to `(3, 4)` is `25`.
The `tumour_populations` library checks mathematical claims under stated assumptions. See the [limits of cell models](https://tinyhumansai.github.io/totum/specs/cell-model-limits/).

- [Learn it](https://tinyhumansai.github.io/totum/learn/) in fifteen minutes
- [Try it in your browser](https://tinyhumansai.github.io/totum/play/), with nothing to install
- [Read the documentation](https://tinyhumansai.github.io/totum/)
- [Use it with an agent](https://tinyhumansai.github.io/totum/agents/) with [llms.txt](https://tinyhumansai.github.io/totum/llms.txt) or the [full guide](https://tinyhumansai.github.io/totum/llms-full.txt), also available through `totum --llms`, which includes what annotated library unknowns mean
- [Ask in the forum](https://github.com/tinyhumansai/totum/discussions) or [on Discord](https://discord.tinyhumans.ai/)

## A first program

This one burns methane, the main part of natural gas. Save it as `burn.totum.py`:

```python totum
# Build molecules from atoms. `H * 4` is four hydrogen atoms.
methane = molecule(C + H * 4)
oxygen = molecule(O * 2)
carbon_dioxide = molecule(C + O * 2)
water = molecule(H * 2 + O)

# `>>` is the arrow of a reaction. This line is an error unless both sides have
# the same atoms and the same charge.
burn = reaction(methane + 2 * oxygen >> carbon_dioxide + 2 * water)

# An assert is a claim on one line. `exact` keeps 18.015 from being rounded.
assert mass(water) == exact("18.015")


# A theorem is a claim with a name, and can take several steps.
@theorem
def oxygen_runs_out():
    """5 methane burn in 6 oxygen until the oxygen is gone. 2 are left."""
    # Start with 5 methane and 6 oxygen, and let the reaction happen until it stops.
    after = simulate([burn], 5 * methane + 6 * oxygen, steps=100)
    # Each methane uses two oxygen, so three burn and two are left over.
    return amount(oxygen, after) == 0 and amount(methane, after) == 2


# The program starts here, but only if every claim above is true.
@main
def burn_methane():
    """Print the reaction balanced, with the smallest whole numbers."""
    # `balance` finds the numbers for you.
    print(balance(methane + oxygen >> carbon_dioxide + water))  # CH4 + 2 O2 -> CO2 + 2 H2O
```

Then check it. With [uv](https://docs.astral.sh/uv/) there is nothing to install first:

```sh
uvx totum burn.totum.py
```

```text
CH4 + 2 O2 -> CO2 + 2 H2O
burn.totum.py: ok (1 assertions, 1 theorems)
```

Now forget the two numbers in the reaction, and write
`burn = reaction(methane + oxygen >> carbon_dioxide + water)`. The checker counts the atoms and
tells you which ones do not add up:

```text
burn.totum.py:9: error: not balanced: CH4 + O2 -> CO2 + H2O
  H: 4 on the left, 2 on the right
  O: 2 on the left, 3 on the right
```

An [integral](https://tinyhumansai.github.io/totum/specs/integrals/) can reach positive infinity when
the checker can show that the tail decays. Here the derivative of `-exp(-t)` is `exp(-t)`.

```python totum
t = unknown("t")
assert integral(-exp(-t), [(t, 1)], by=t, start=0, end=None) == 1
```

## Install it

```sh
uv tool install totum   # the `totum` command, on its own
pip install totum       # or into a Python 3.14 or later environment
```

It has no other dependencies. Totum used to be called Chemlean. To move an older program, rename `x.chem.py` to `x.totum.py` and delete its `from chemlean import *` line.

Run it on a file with `totum burn.totum.py` or a folder with `totum my_programs`.
Checking a program runs it as Python, so only check programs you trust.

## What you can write

[Indexed sums](https://tinyhumansai.github.io/totum/specs/series/#indexed-families-sums-and-products) can prove a formula for every prefix length.

```python totum
n = unknown("n")


@theorem
def odd_numbers_add_to_a_square():
    return indexed(n, lambda i: i.sum(2 * i.position + 1) == n**2)
```

### Molecules with bonds

A formula is enough to balance a reaction or weigh something. But drinking alcohol and an old anaesthetic have the same formula, and only their bonds tell them apart. Draw bonds with `-`:

```python totum
# Brackets hang atoms from another atom, so `C(H * 3)` is a carbon with three hydrogens.
drinking_alcohol = molecule(C(H * 3) - C(H * 2) - O - H)
anaesthetic = molecule(C(H * 3) - O - C(H * 3))

# The same atoms, joined differently.
assert formula(drinking_alcohol) == formula(anaesthetic)
assert drinking_alcohol != anaesthetic

# SMILES is how chemists write molecules as text. It can be read too.
assert drinking_alcohol == read_smiles("OCC")
```

`network([({"A": 1}, {"B": 1})])` gives the exact stoichiometry, conserved pools, and mass-action rates of a [formal reaction network](https://github.com/tinyhumansai/totum/blob/main/docs/specs/networks.md).
A network can also declare what crosses its boundary. For example, `exchange("feed", taken_up=quantity("2 mmol/s"))` caps uptake at 2 mmol/s. A named [medium](https://github.com/tinyhumansai/totum/blob/main/docs/specs/networks.md#a-network-with-a-boundary) groups these bounds.

### Numbers with units

Units follow every step. Adding joules to kelvin is an error. Division is exact for whole numbers, so `1 / 10` is one tenth. Use `//` to count whole things.
Very large exact results can hit the [size limit](https://tinyhumansai.github.io/totum/specs/language/numbers/#size-of-exact-results).

Some units name a kind. Hertz is frequency, becquerel is activity, and joule is energy. Kinds stay distinct when dimensions match.
Write `quantity("1 N m", kind="torque")` for torque and use `.as_kind(...)` to change the interpretation.

```python totum
# How long does a kettle take to heat a mug of water from 20 to 100 degrees?
water_in_mug = quantity("250 g")
heat_needed = quantity("4.184 J/g/K")  # to warm one gram by one degree
kettle = quantity("2 kW")

time = water_in_mug * heat_needed * quantity("80 K") / kettle

# Grams and degrees cancel, and watts are joules per second, so a time is left.
assert quantity("41 s") < time < quantity("42 s")
```

Measured numbers carry their error with them. If the error is too large to decide a claim, the checker says so and does not guess.

## The laws of nature

They are built in. [`src/lib/`](https://github.com/tinyhumansai/totum/blob/main/src/lib) describes the world in the language itself. There is a folder each for particles, quantum mechanics, nuclei, atoms, chemistry, the chemistry of life, genes, information, matter in bulk, fields, motion, astronomy, and the cosmos. `use` brings in one program by name. [Derived laws](https://tinyhumansai.github.io/totum/reference/laws/#core-derived-and-empirical-laws) carry a proof from named premises. Follow them in the [derivation graph](https://tinyhumansai.github.io/totum/derivations/).

```python totum
gases = use("gases")
catalysts = use("catalysts")
# The two-state binding equations give half occupancy at unit activity.
assert catalysts.hill_occupancy(1, 1 / 2, 1 / 2)
assert catalysts.saturation(1, 1, 2, 1) == 1  # Half speed at the Michaelis constant.
# A square lattice returns after four quarter turns.
assert use("crystals").crystallographic_restriction(((0, -1), (1, 0)), ((1, 0), (0, 1)), 4)

# How much room does a mole of gas take, at freezing point and normal pressure?
volume = gases.ideal_gas_volume(quantity("1 bar"), quantity("1 mol"), quantity("273.15 K"))
assert quantity("22.7 L") < volume < quantity("22.8 L")

# Is it a liquid or a gas in an ordinary room?
phases = use("phases")
assert phases.state(water) == phases.liquid
assert phases.state(oxygen) == phases.gas
# A refrigerator can remove at most one joule per joule of work at these temperatures.
assert use("thermodynamics").refrigerator_carnot_limit(1, quantity("600 K"), quantity("300 K"))

# A free rigid body spinning about its middle principal axis is unstable.
rigid = use("rigid_bodies")
inertia, spin = quantity("1 kg m^2"), quantity("1 s^-1")
growth_squared = rigid.intermediate_axis_growth_squared(2 * inertia, 3 * inertia, 4 * inertia, spin)
assert growth_squared == spin**2 / 8
