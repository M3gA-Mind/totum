"""Every nuclide known in 2020: 3340 of them, from a lone neutron to oganesson-294.

Masses of neutral atoms are from AME2020. Half-lives, spins, abundances, and ways to decay are
from NUBASE2020 (both at https://www-nds.iaea.org/amdc/). Only measured values are here. Where
those tables give an estimate or a limit, or a spin that is not firmly known, this one leaves a
gap, and asking for the property is an error. It also leaves out the spin of 0 listed for
tellurium-145, which an odd number of nucleons cannot have, and the rarest decays of lithium-11
and uranium-235.

Use `isotopes` to look one up by its element, such as `isotope(C, 14)`.
"""

_counting = use("counting")

# The two tables that every number below comes from.
_sources = use("sources")
_AME = _sources.ame_2020
_NUBASE = _sources.nubase_2020


def _fraction_of(text):
    """A share written in percent, such as "86.3", as a fraction of one."""
    return exact(text) / 100


def _spin(text):
    """Read "7/2-" as the spin 7/2 and the parity -1."""
    return exact(text[:-1]), 1 if text[-1] == "+" else -1


def _read(row):
    """The nuclide that one row of the table describes, with what it gives.

    A "?" or "-" in a column leaves that property out. A number written with its
    uncertainty in brackets, such as "12.32(2)", is a measurement from the
    tables.
    """
    protons = int(row["protons"].value)
    symbol = row["symbol"]
    mass_number = int(row["mass_number"].value)
    known = {"protons": protons, "neutrons": mass_number - protons, "mass_number": mass_number}
    daltons = row["daltons"]
    if daltons is not None:
        # Carbon-12 defines the scale on which the others are measured, so it is exact.
        known["daltons"] = daltons
    half_life = row["half_life"]
    half_life_unit = row["half_life_unit"]
    known["stable"] = half_life_unit == "stable"
    if half_life is not None:
        known["half_life"] = half_life * quantity(f"1 {half_life_unit}")

    # Spin is the angular momentum of the nucleus; parity says whether its wave
    # changes sign when it is reflected through the centre.
    spin = row["spin"]
    if spin is not None:
        known["spin"], known["parity"] = _spin(spin)

    # The share of the element's atoms in nature that are this isotope.
    abundance = row["abundance"]
    if abundance is not None:
        known["abundance"] = abundance.value

    # Each way to decay, with the share of nuclei that take it, as far as it was measured.
    modes = row["decays"]
    shares = [mode.replace("~", "=").split("=") for mode in modes.split(";")] if modes else []
    known["decays"] = {way: _fraction_of(share) for way, share in shares}
    return thing(f"{symbol}-{mass_number}", **known)


# The data file keeps the numerical columns typed by their units and sources.
_data = read_csv_table("nuclides.csv", {"daltons": _AME, "half_life": _NUBASE})
_table = {(int(row["protons"].value), int(row["mass_number"].value)): row for row in _data.rows}

_found = {}


def nuclide(protons, mass_number):
    """Look up a nuclide by its protons and its total number of protons and neutrons."""
    _counting.no_truth_values(protons=protons, mass_number=mass_number)
    key = (protons, mass_number)
    if key not in _table:
        raise ChemError(f"no nuclide with {protons} protons and mass number {mass_number} is known")
    if key not in _found:
        _found[key] = _read(_table[key])
    return _found[key]


def nuclides(protons=None):
    """Every known nuclide, or every one with this many protons."""
    _counting.no_truth_values(protons=protons)
    return [nuclide(z, a) for z, a in _table if protons is None or z == protons]


def knows(nuclide_, *names):
    """Whether all of these properties of a nuclide were measured."""
    return all(name in nuclide_.properties for name in names)


@theorem
def there_are_3340_of_them():
    """This is the count that NUBASE2020 gives for nuclides known by experiment."""
    return len(_table) == 3340


@theorem
def two_elements_below_bismuth_have_no_stable_form():
    """Technetium and promethium. Every other element up to lead has at least one."""
    return [z for z in range(1, 83) if not any(n.stable for n in nuclides(z))] == [43, 61]


@theorem
def nothing_heavier_than_lead_is_stable():
    """No nuclide with more than 82 protons lasts for ever.

    Even bismuth-209 decays, though its half-life in the table is 2.01e19 years.
    """
    return all(n.protons <= 82 for n in nuclides() if n.stable)


@theorem
def an_even_number_of_nucleons_gives_a_whole_spin():
    """Each proton and neutron brings half a unit, so an odd number cannot add to a whole one."""
    spins = [(n.mass_number, n.spin) for n in nuclides() if knows(n, "spin")]

    # 2 * spin - a is even exactly when the spin is whole for even a, and half
    # for odd a.
    return len(spins) > 2000 and all((2 * spin - a) % 2 == 0 for a, spin in spins)


@theorem
def paired_protons_and_neutrons_have_no_spin_left_over():
    """No exception is known when both numbers are even."""
    even = [n for n in nuclides() if n.protons % 2 == n.neutrons % 2 == 0 and knows(n, "spin")]
    return len(even) > 500 and all((n.spin, n.parity) == (0, 1) for n in even)


@theorem
def mass_numbers_are_close_to_the_mass():
    """This is why they are useful: no atom is off by more than a quarter of a dalton."""
    weighed = [n for n in nuclides() if knows(n, "daltons")]
    return all(abs(n.daltons - n.mass_number) < exact("0.25") for n in weighed)


@theorem
def what_was_not_measured_is_missing():
    """Oganesson-294 has only an estimated mass, so it has none here.

    Uranium-238 was weighed, and has one.
    """
    return not knows(nuclide(118, 294), "daltons") and knows(nuclide(92, 238), "daltons")
