"""Molecules from the equation of Schrodinger: orbitals shared by several nuclei.

Nuclei are thousands of times heavier than electrons, so the electrons settle as if the nuclei
stood still (Born and Oppenheimer). For each shape of a molecule that gives one energy, and the
shape with the lowest energy is the one that the molecule takes.

As in `many_electrons`, each electron gets an orbital of its own in the average field of the
others, and by the rule of Ritz the true energy is below the result. Here every orbital is a
mixture of the orbitals that the atoms bring, and of nothing else (Pople's STO-3G set). That is
rough: energies are 1% too high, and bonds are too weak. But shapes, charges, and magnetism
come out, and nothing about a molecule goes in except its nuclei and its number of electrons.

Lengths are in Bohr radii and energies in hartrees.
"""

from collections.abc import Iterable as _Iterable
from functools import lru_cache as _remembered
from itertools import compress as _compress
from operator import itemgetter as _itemgetter

from totum.numbers.exactness import integer_sumprod as _sumprod

_atoms = use("many_electrons")
_constants = use("constants")
_counting = use("counting")
_gaussians = use("gaussian_orbitals")
_hydrogen = use("hydrogen")
_isotopes = use("isotopes")
_molecules = use("molecules")
_variation = use("variation")

# Numbers in the search are whole numbers of steps of 2^-128, as in
# `variation`.
_BITS, _ONE = _variation.BITS, _variation.ONE

# The units of this program: the hartree for energy, the Bohr radius for
# length, and the angstrom, 10^-10 m, in which bond lengths are measured.
hartree = _atoms.hartree
bohr = _hydrogen.bohr_radius
angstrom = quantity("1e-10 m")

# Three Gaussians stand in for each orbital of an atom: Hehre, Stewart, and Pople, J. Chem. Phys.
# 51, 2657 (1969), from basissetexchange.org. First the exponents for 1s, then for 2s and 2p.
_EXPONENTS = {
    H: ("3.425250914 0.6239137298 0.168855404", ""),
    He: ("6.362421394 1.158922999 0.3136497915", ""),
    Li: ("16.11957475 2.936200663 0.794650487", "0.6362897469 0.1478600533 0.0480886784"),
    C: ("71.61683735 13.04509632 3.53051216", "2.941249355 0.6834830964 0.2222899159"),
    N: ("99.10616896 18.05231239 4.885660238", "3.780455879 0.8784966449 0.2857143744"),
    O: ("130.7093214 23.80886605 6.443608313", "5.033151319 1.169596125 0.38038896"),
}

# The weights of the three Gaussians of the same STO-3G set, alike for every
# atom: for an inner s orbital, an outer s orbital, and an outer p orbital.
_INNER = [exact(x) for x in ["0.1543289673", "0.5353281423", "0.4446345422"]]
_OUTER = [exact(x) for x in ["-0.09996722919", "0.3995128261", "0.7001154689"]]
_TILTED = [exact(x) for x in ["0.155916275", "0.6076837186", "0.3919573931"]]


# A richer set, 6-31G*, also from basissetexchange.org: Hehre, Ditchfield, and Pople, J. Chem.
# Phys. 56, 2257 (1972), and Hariharan and Pople, Theor. Chim. Acta 28, 213 (1973). Outer
# electrons get two sizes of each orbital, and d functions let the cloud lean to one side. Each
# row has exponents, the weights for s, and those for p if there are any.
_RICH = {
    H: [
        ("18.73113696 2.825394365 0.6401216923", "0.0334946043 0.2347269535 0.8137573261"),
        ("0.1612777588", "1"),
    ],
    C: [
        (
            "3047.52488 457.369518 103.948685 29.2101553 9.28666296 3.16392696",
            "0.0018347371 0.0140373228 0.0688426223 0.2321844432 0.4679413484 0.3623119853",
        ),
        (
            "7.86827235 1.88128854 0.544249258",
            "-0.1193324198 -0.1608541517 1.143456438",
            "0.0689990666 0.316423961 0.7443082909",
        ),
        ("0.1687144782", "1", "1"),
    ],
    N: [
        (
            "4173.51146 627.457911 142.902093 40.2343293 12.8202129 4.39043701",
            "0.0018347722 0.013994627 0.0685865518 0.232240873 0.4690699481 0.3604551991",
        ),
        (
            "11.62636186 2.716279807 0.7722183966",
            "-0.1149611817 -0.1691174786 1.145851947",
            "0.0675797439 0.3239072959 0.7408951398",
        ),
        ("0.2120314975", "1", "1"),
    ],
    O: [
        (
            "5484.67166 825.234946 188.046958 52.9645 16.8975704 5.79963534",
            "0.0018310744 0.0139501722 0.0684450781 0.232714336 0.470192898 0.358520853",
        ),
        (
            "15.53961625 3.599933586 1.01376175",
            "-0.1107775495 -0.1480262627 1.130767015",
            "0.0708742682 0.3397528391 0.7271585773",
        ),
        ("0.2700058226", "1", "1"),
    ],
}
_LEANING = exact("0.8")  # The exponent of the d functions of carbon, nitrogen, and oxygen.


_LEANING_HYDROGEN = exact("1.1")  # The same for the p functions of hydrogen, in 6-31G**.


# The widest set, 6-31+G(2df,p). For each atom, one far-reaching s and p, as in 6-31+G (Clark,
# Chandrasekhar, Spitznagel, and Schleyer, J. Comput. Chem. 4, 294 (1983)), two sizes of d, and one
# f, as in 6-31G(2df,p) (Frisch, Pople, and Binkley, J. Chem. Phys. 80, 3265 (1984)). Both are in
# version 0.12 of the Basis Set Exchange. Hydrogen keeps the p functions of 6-31G**.
_WIDE = {
    C: ("0.0438", ("1.252", "0.313"), "0.8"),
    N: ("0.0639", ("1.826", "0.4565"), "1"),
    O: ("0.0845", ("2.584", "0.646"), "1.4"),
}


def brought(atom, place, rich=False, leaning=False, wide=False):
    """The orbitals that an atom brings: those of its filled and its outer shells, or more.

    `leaning` adds p functions to the rich orbitals of hydrogen, so that its cloud can lean too.
    `wide` is for carbon, nitrogen, and oxygen more than twice as many as `rich`. An
    atom that stays where it was brings the very same ones again. `gaussian_orbitals` then remembers
    what it worked out for them.
    """
    return _brought(atom, place, rich, leaning, wide)


@_remembered(maxsize=256)
def _brought(atom, place, rich, leaning, wide, /):
    """The shells of `brought`, kept so the same atom gets the same ones."""
    if wide:
        return _brought_wide(atom, place)

    if leaning and not rich:
        raise ChemError("only the rich orbitals have functions that lean")
    if atom not in (_RICH if rich else _EXPONENTS):
        raise ChemError(f"there are no orbitals here for {atom}")

    # 6-31G*: one shell for each row of `_RICH`, and d functions on heavy
    # atoms, which have more rows than hydrogen.
    if rich:
        shells = [
            _gaussians.Shell(place, *([exact(x) for x in part.split()] for part in row))
            for row in _RICH[atom]
        ]
        heavy = len(_RICH[atom]) > 2
        if heavy:
            return [*shells, _gaussians.Shell(place, [_LEANING], d=[1])]
        return shells + ([_gaussians.Shell(place, [_LEANING_HYDROGEN], p=[1])] if leaning else [])

    # STO-3G: a 1s shell, and for atoms past helium a shell of 2s and 2p that
    # share their exponents.
    inner, outer = ([exact(x) for x in text.split()] for text in _EXPONENTS[atom])
    shells = [_gaussians.Shell(place, inner, _INNER)]
    if outer:
        shells.append(_gaussians.Shell(place, outer, _OUTER, _TILTED))
    return shells


def _brought_wide(atom, place):
    """The rich orbitals, with others in place of the d functions, and leaning hydrogen."""
    shells = brought(atom, place, rich=True, leaning=True)
    if atom not in _WIDE:
        return shells

    # Drop the one d shell of the rich set, and add the far s and p, the two
    # sizes of d, and the f.
    far, sizes, turned = _WIDE[atom]
    return [
        *shells[:-1],
        _gaussians.Shell(place, [exact(far)], [1], [1]),
        *(_gaussians.Shell(place, [exact(size)], d=[1]) for size in sizes),
        # A function may have any size, as the state decides how much of it to take. With 1 here,
        # x^3 would have size 15, and pushes would be too large for `tensors`.
        _gaussians.Shell(place, [exact(turned)], f=[exact("0.25")]),
    ]


def _whole(number):
    """Python takes True and False for 1 and 0, but they count nothing."""
    return isinstance(number, int) and not isinstance(number, bool)


class Molecule:
    """The best state found for electrons around nuclei that stand still."""

    # How much of the exchange between orbitals counts. `density_functionals` takes less.
    exchange = 1

    def __init__(
        self,
        atoms,
        charge=0,
        unpaired=0,
        rich=False,
        leaning=False,
        wide=False,
        rounds=200,
        screen=None,
    ):
        """`atoms` lists pairs of an element and its place (x, y, z).

        `unpaired` is how many more electrons have spin up than down. `rich` gives each atom
        more orbitals to mix, which costs more time and gives a lower energy. `leaning` adds more
        to hydrogen, which matters wherever hydrogen changes partners. `wide` has all of these and
        more for carbon, nitrogen, and oxygen: a cloud that reaches far out, two sizes of d, and f.
        That is 35 functions instead of 15 for each, so carbon dioxide takes over a minute.

        It is an error if the electrons do not settle within this many `rounds`. Most take about 10,
        and the atoms of CO at 4 Bohr radii take 19.

        A state that has settled is not proved to be the lowest with one orbital each, and nothing
        warns if it is not. Nitrogen with its bond stretched is such a case: 4 Bohr radii apart
        there is a state 0.23 hartrees lower (found with PySCF), and 5 apart one that is 0.24 lower
        (found here from another start). The energy is still above the true one.

        `screen` is a number of hartrees, or `None`. With it, pushes that are provably below it
        are not worked out, and the bounds on every energy grow to cover them: see `Integrals`.
        """
        # `density_functionals` was compared with measurements in the rich set, and not in others.
        self.rich = rich and not wide
        self.atoms = [(atom, tuple(place)) for atom, place in atoms]
        self.protons = [_isotopes.atomic_number(atom) for atom, _ in self.atoms]
        self._fill(charge, unpaired)

        # Gather the functions of all atoms, note which atom owns each, and
        # work out every integral between them once.
        shells = [brought(atom, place, rich, leaning, wide) for atom, place in self.atoms]
        self.owner = [i for i, some in enumerate(shells) for shell in some for _ in shell.kinds]
        nuclei = [(z, place) for z, (_, place) in zip(self.protons, self.atoms, strict=True)]
        self.integrals = _gaussians.Integrals([x for some in shells for x in some], nuclei, screen)

        # Find the orbitals, then the energy and what else follows from them.
        self._search(rounds)
        self._settle()

    def _fill(self, charge, unpaired):
        """How many electrons of each spin there are."""
        if not (_whole(charge) and _whole(unpaired)):
            raise ChemError("a charge and a number of unpaired electrons are whole numbers")
        electrons = sum(self.protons) - charge
        if (electrons - unpaired) % 2 or not 0 <= unpaired <= electrons:
            raise ChemError(f"{electrons} electrons cannot leave {unpaired} unpaired")

        # Spin up gets the unpaired electrons, and both get half of the rest.
        self.filled = ((electrons + unpaired) // 2, (electrons - unpaired) // 2)

    def part(self, kept, charge=0, unpaired=0, rounds=200):
        """Some of the atoms by themselves, with the orbitals of all of them.

        `kept` lists the numbers of the atoms that stay, counted from 0. The others leave empty
        orbitals behind. To find how strongly two molecules hold each other, take these away from
        the whole. Molecules with their own orbitals alone come out too high, as each can borrow
        orbitals of the other only when both are there (Boys and Bernardi, Mol. Phys. 19, 553
        (1970)).

        It takes a small part of the time of the whole, as orbitals push each other as before.
        """
        kept = list(kept) if isinstance(kept, _Iterable) else []
        if not kept or not all(_whole(i) and 0 <= i < len(self.atoms) for i in kept):
            raise ChemError(f"name some of the atoms from 0 to {len(self.atoms) - 1} to keep")

        # The atoms that leave keep their functions, but their nuclei get no
        # charge: only the pull of the nuclei changes.
        found = Molecule.__new__(Molecule)
        found.rich, found.atoms, found.owner = self.rich, self.atoms, self.owner
        found.protons = [z if i in kept else 0 for i, z in enumerate(self.protons)]
        found._fill(charge, unpaired)
        found.integrals = self.integrals.around(
            [(z, place) for z, (_, place) in zip(found.protons, self.atoms, strict=True)]
        )
        found._search(rounds)
        found._settle()
        return found

    def _search(self, rounds):
        """Let the orbitals settle in the field of all electrons. The result is only a guess."""
        # The tables of pushes that `_fields` makes for the search are large: drop them after.
        try:
            self._rounds(rounds)
        finally:
            self.__dict__.pop("_kept_pushes", None)

    def _rounds(self, rounds):
        """The search itself: field, orbitals, cloud, and field again, until nothing moves."""
        if not _whole(rounds) or rounds < 1:
            raise ChemError(f"`rounds` is a whole number from 1 up, not {rounds!r}")

        # Below, only as many orbitals are filled as there are, so spare electrons would vanish.
        if max(self.filled) > self.integrals.count:
            raise ChemError("there are more electrons than places for them")

        # Start from the clouds of the separate atoms, and their fields.
        table = self.integrals
        clouds = self._start()
        self.fields, before, tried = self._fields(clouds), None, []
        last = self.fields, clouds

        for _ in range(rounds):
            # The orbitals of each spin in the present field, lowest first.
            # With as many electrons of each spin, both spins share them.
            found = [_variation.states(self.fields[0], table.overlaps)]
            same = self.filled[0] == self.filled[1]
            found.append(found[0] if same else _variation.states(self.fields[1], table.overlaps))
            self.levels = [[level for level, _ in kept] for kept in found]

            # Electrons fill the lowest orbitals, which make new clouds, and
            # those make new fields.
            self.shapes = [
                [shape for _, shape in kept[:n]] for kept, n in zip(found, self.filled, strict=True)
            ]
            clouds = [self._cloud(shapes) for shapes in self.shapes]
            new = self._fields(clouds)
            wrong = self._wrong(new, clouds)

            # Settled: the sum of the filled levels moved by under 2^-17 since
            # the last round, and each cloud stays put in its field to 2^-13.
            total = sum(sum(some[:n]) for some, n in zip(self.levels, self.filled, strict=True))
            still = before is not None and abs(total - before) < _ONE >> 17
            if still and max(map(abs, wrong), default=0) < _ONE >> 13:
                return

            # Not yet: mix what was tried into the fields for the next round.
            before = total
            tried.append((new, clouds, wrong))
            last = self._mixed(tried, last)
            self.fields = last[0]
        raise ChemError(
            f"the electrons of this molecule did not settle in {rounds} rounds, so its energy "
            "would mean little; bring its atoms closer together, leave more electrons `unpaired`, "
            "or allow more `rounds`"
        )

    def _wrong(self, fields, clouds):
        """How far the clouds are from staying as they are in their own fields.

        Once settled, F P S equals S P F for a field F, a cloud P, and the overlaps S: the field
        then only turns the cloud within itself.
        """
        size, wrong = range(self.integrals.count), []

        # F P S less its mirror image S P F: only the entries below the
        # diagonal are needed, as the rest are the same with a minus sign.
        for field, cloud in zip(fields, clouds, strict=True):
            half = _product(field, _product(cloud, self.integrals.overlaps))
            wrong += [half[i][j] - half[j][i] for i in size for j in range(i)]
        return wrong

    def _mixed(self, tried, last):
        """The fields and clouds for the next round, from the last mixture and what was tried.

        Taking the newest as it is can go back and forth for ever. So while there is much energy
        to gain, the next mixture lies between the last one and the newest, where the energy is
        lowest (Cances and Le Bris, Int. J. Quantum Chem. 79, 82 (2000)), and it never rises.
        Close to the end, the mixture for which `_wrong` is smallest is found much faster (Pulay,
        Chem. Phys. Lett. 73, 393 (1980)), but further out that can go anywhere.
        """
        new, newest, _ = tried[-1]
        moves = [_less(x, y) for x, y in zip(newest, last[1], strict=True)]

        # How the energy starts to change on the way to the newest.
        start = sum(map(_overlap, last[0], moves, strict=True))

        # Far from the end: the energy along the way is a parabola, so go to
        # its lowest point, or all the way to the newest if it is still
        # falling there. Start the list of what was tried afresh.
        if -start > _FAR:
            bend = sum(map(_overlap, map(_less, new, last[0], strict=True), moves, strict=True))
            part = -(start << _BITS) // bend if -start < bend else _ONE
            shares, kept = [_ONE - part, part], [last, (new, newest)]
            tried.clear()

        # Near the end: mix the last few tried, so that `_wrong` is smallest.
        else:
            del tried[:-_KEPT]
            shares = _smallest([wrong for _, _, wrong in tried])
            kept = [some[:2] for some in tried]

        # Mix the fields, then the clouds, for each spin, with the same shares.
        return tuple(
            [_together(shares, [some[kind][spin] for some in kept]) for spin in range(2)]
            for kind in range(2)
        )

    def _start(self):
        """For each spin, the clouds of the separate atoms, for half of the electrons.

        From bare nuclei the search can end in a state that is not the lowest.
        """
        cloud = [[0] * self.integrals.count for _ in range(self.integrals.count)]
        kinds = [kind for shell in self.integrals.shells for kind in shell.kinds]

        # How many functions of each kind each atom has had so far.
        met = {}
        for i, (atom, kind) in enumerate(zip(self.owner, kinds, strict=True)):
            # The first two s functions take two electrons each, and the first p functions the rest.
            z, number = self.protons[atom], met.get((atom, kind), 0)
            met[atom, kind] = number + 1

            # Halve each count, since each spin gets its own cloud. The three p
            # functions share what is left past four electrons equally, so
            # each gets a sixth of it for each spin.
            if sum(kind) == 0 and number < 2:
                cloud[i][i] = max(0, min(z - 2 * number, 2)) * _ONE // 2
            elif sum(kind) == 1 and number == 0:
                cloud[i][i] = max(0, z - 4) * _ONE // 6
        return [cloud] * 2

    def _cloud(self, shapes):
        """The cloud of these filled orbitals, as a table between functions.

        Its entry (i, j) adds up, over the orbitals, the weight of function i
        times the weight of function j.
        """
        columns = [[shape[i] for shape in shapes] for i in range(self.integrals.count)]
        return [[_sumprod(x, y) >> _BITS for y in columns] for x in columns]

    def _sides(self):
        """The functions in groups that never mix, as a plane through all nuclei tells them apart.

        Turning left into right at such a plane changes nothing in the molecule. Functions with an
        odd power of x then change their sign, and the others do not. So no energy connects the
        two, and orbitals are of one kind or the other.
        """
        shells = self.integrals.shells

        # An axis along which every shell has the same place: the plane across
        # it, through all nuclei, is a mirror.
        flat = [len({shell.place[axis] for shell in shells}) == 1 for axis in range(3)]

        # Group functions by whether their power along each such axis is odd.
        groups = {}
        for i, kind in enumerate(kind for shell in shells for kind in shell.kinds):
            key = tuple(power % 2 for power, same in zip(kind, flat, strict=True) if same)
            groups.setdefault(key, []).append(i)
        return list(groups.values())

    def _fields(self, clouds):
        """The energy of one electron among all others, between its functions, for each spin.

        Entry (i, j) is the energy of motion and of the nuclei, plus the push of the whole cloud,
        less the exchange with electrons of the same spin. For a cloud P of that spin, a cloud Q of
        the other, and a share x of the exchange, the push and exchange are

            sum over k and m of (ij|km) (P + Q) km  -  x (ik|jm) P km,

        where (ij|km) is the push of the pair of functions i, j on the pair k, m. A cloud is the
        same with k and m swapped, so the terms of k, m and of m, k are added up together. Each
        entry is then one sum of whole numbers, worked out exactly and rounded down once: see
        `_pushing`. So it is less than one step below the field of these integrals.
        """
        table, size = self.integrals, range(self.integrals.count)

        # One field for each spin, or one for both if the spins fill alike. If the
        # clouds of both spins are alike too, push and exchange are one sum.
        paired = self.filled[0] == self.filled[1]
        together = paired and clouds[0] == clouds[1]
        rows, columns, tables, below = self._pushing(together)

        # Each cloud listed by pair of functions k, m, with k not below m: the entry
        # (k, m) and its mirror (m, k) are added in, and one on the diagonal counts once.
        each = [
            [cloud[k][m] + cloud[m][k] if k != m else cloud[k][k] for k, m in columns]
            for cloud in clouds[: 1 if together else 2]
        ]

        fields = []
        if together:
            field = [[0] * len(size) for _ in size]
            for (i, j), row in zip(rows, tables, strict=True):
                field[i][j] = field[j][i] = table.energies[i][j] + _sumprod(row, each[0]) // below
            fields.append(field)
            return fields * 2

        # The push of the whole cloud, then the exchange of each spin. Both are in
        # the same steps as with `together`, so the shares add up as there.
        whole = list(map(int.__add__, *each, strict=True))
        p, q = self.exchange.numerator, self.exchange.denominator
        pushed = [2 * q * _sumprod(straight, whole) for straight, _ in tables]
        for amounts in each[: 1 if paired else 2]:
            field = [[0] * len(size) for _ in size]
            for (i, j), push, (_, crossed) in zip(rows, pushed, tables, strict=True):
                apart = p * _sumprod(crossed, amounts) if p else 0
                field[i][j] = field[j][i] = table.energies[i][j] + (push - apart) // below
            fields.append(field)
        return fields if len(fields) == 2 else fields * 2

    def _pushing(self, together):
        """The pushes that make a field, as tables between pairs of functions on one side.

        A cloud never mixes functions of two sides, and nor does a field: see `_sides`. So only
        pairs i, j on one side, with i not below j, are rows, and the same pairs k, m are columns.
        Each sum of `_fields` is a row times a cloud, divided by the number that comes last.

        For a share p / q of the exchange, (ij|km) counts 4q times, and (ik|jm) + (im|jk) counts
        p times, which is 2p (ik|jk) where k is m: so both orders of k and m are in one column.
        With `together`, if both spins have one cloud, that is one table, and the sum gives the
        whole field: the push of both spins, less the exchange of one. Without, there are two
        tables in each row, (ij|km) and (ik|jm) + (im|jk), and `_fields` weighs them itself.
        With no exchange and one cloud, the row is (ij|km) alone, taken once.

        Each search uses them in every round, so they are made once for it, and dropped after.
        """
        share = self.exchange
        key = p, q, together = share.numerator, share.denominator, together
        kept = self.__dict__.setdefault("_kept_pushes", {})
        if key in kept:
            return kept[key]

        table = self.integrals
        pushes, pair = table.pushes, table.pair
        alike = self._sides()

        # Rows and columns: pairs on one side, the larger function first. For each
        # function k, the functions m up to k on its side, and for each function j,
        # a getter for where the pairs (j, m) are.
        rows = [(i, j) for some in alike for i in some for j in some if j <= i]
        upto = [(k, [m for m in some if m <= k]) for some in alike for k in some]
        columns = [(k, m) for k, partners in upto for m in partners]
        places = _getter([pair[k][m] for k, m in columns])
        spots = [[_getter([line[m] for m in partners]) for _, partners in upto] for line in pair]

        found = []
        for i, j in rows:
            # (ij|km) for every column, and (ik|jm) and (im|jk) gathered one k at a time.
            straight, crossed = places(pushes[pair[i][j]]), None
            if p:
                first, second = [], []
                for (k, _), at_i, at_j in zip(upto, spots[i], spots[j], strict=True):
                    first += at_j(pushes[pair[i][k]])
                    second += at_i(pushes[pair[j][k]])
                crossed = list(map(int.__add__, first, second, strict=True))
            if not together:
                found.append((straight, crossed))
            elif p:
                found.append([4 * q * x - p * y for x, y in zip(straight, crossed, strict=True)])
            else:
                found.append(straight)

        # What each sum is divided by: q 2^129 for 2q times the energy in steps; with no
        # exchange and one cloud, the push of both spins is twice that of one, which is 2^127.
        below = q << _BITS + 1 if p or not together else 1 << _BITS - 1
        kept[key] = rows, columns, found, below
        return kept[key]

    def _settle(self):
        """The energy, the charges, and the dipole of the state found, with bounds."""
        table, size = self.integrals, range(self.integrals.count)

        # Pushes left out by `screen` are counted below, block by block, and not here.
        off = table.computed

        # Build each cloud again from the orbitals, now with a bound on each
        # entry, and add the two spins up into one. Spins with the same orbitals
        # have the very same cloud, which is built once.
        clouds = []
        for shapes in self.shapes:
            if clouds and shapes == self.shapes[0]:
                clouds.append(clouds[0])
                continue
            cloud = [(0, 0)] * len(size) ** 2
            for shape in _variation.independent(shapes, table.overlaps, off):
                more = _variation.products(shape, shape)
                cloud = [(x + y, e + f) for (x, e), (y, f) in zip(cloud, more, strict=True)]
            clouds.append(cloud)
        flat = [(x + y, e + f) for (x, e), (y, f) in zip(*clouds, strict=True)]

        def mean(entries):
            """How much of a table between functions all electrons hold."""
            return _variation.between([[x for row in entries for x in row]], _WHOLE, flat, off)

        # The energy of each electron alone with the nuclei, and half the push
        # of the whole cloud on itself, as each pair of electrons counts once.
        full = self._paired(flat)
        energy = mean(table.energies)
        energy = energy + _variation.between(table.pushes, full, full, off) / 2

        # Pushes that were left out are zero here, and each is off by at most its own bound.
        if table.dropped:
            energy = energy + _variation.number((0, table.coulomb_gap(full) // 2 + 1))

        # Electrons with equal spins keep apart. That takes off half of the push between their
        # cloud and itself, with the second place of one side and the first of the other swapped.
        if self.exchange:
            for apart in self._swapped_pushes(clouds):
                energy = energy - self.exchange * apart / 2

        # The nuclei push each other apart too.
        self.energy = energy + table.repulsion()

        # Each atom holds the electrons of the rows of its own functions, which
        # gives it half of what it shares with each other atom. Its charge is
        # its protons less those electrons.
        self.charges = []
        for atom, z in enumerate(self.protons):
            mine = [
                [x if self.owner[i] == atom else 0 for x in row]
                for i, row in enumerate(table.overlaps)
            ]
            self.charges.append(z - mean(mine))

        # The dipole: the charge of the nuclei times their places, less that
        # of the electrons, along each axis, in units of e times Bohr radii.
        self.dipole = tuple(
            sum(z * place[k] for z, (_, place) in zip(self.protons, self.atoms, strict=True))
            - mean(table.places[k])
            for k in range(3)
        )

    def _swapped_pushes(self, clouds):
        """The push between each cloud and itself with two places swapped, with bounds.

        This is `between` of `variation` for a table with the push of (i, k) on (j, m) in row (i, j)
        and column (k, m). That is too large to write down. Row (j, i) has the same entries as row
        (i, j) in another order, and a cloud is the same with i and j swapped, so half is enough.
        """
        table, size = self.integrals, range(self.integrals.count)
        spots = [_itemgetter(*row) if len(row) > 1 else list for row in table.pair]

        # The same cloud for both spins gives the same push: it is worked out once.
        alike = len(clouds) == 2 and clouds[1] is clouds[0]
        clouds = clouds[:1] if alike else clouds

        # What is multiplied by zero adds nothing, but still counts for the largest entry.
        kept = []
        for cloud in clouds:
            rows = [cloud[k * len(size) :][: len(size)] for k in size]
            kept.append([([bool(x) for x, _ in row], [x for x, _ in row if x]) for row in rows])

        # For each pair (i, j) with j not past i, add up the push of (i, k)
        # on (j, m) times the cloud at (k, m), and weigh it by the cloud at
        # (i, j); the pairs with j past i give the same, so they count twice.
        totals, largest = [0] * len(clouds), []
        for i in size:
            rows = [table.pushes[table.pair[i][k]] for k in size]
            for j in range(i + 1):
                parts = [spots[j](row) for row in rows]
                largest.append(max(max(map(max, parts)), -min(map(min, parts))))
                for number, cloud in enumerate(clouds):
                    share = cloud[i * len(size) + j][0]
                    if share:
                        found = sum(
                            _sumprod(_compress(part, some), amounts)
                            for part, (some, amounts) in zip(parts, kept[number], strict=True)
                            if amounts
                        )
                        totals[number] += found * share * (1 if i == j else 2)

        # Turn each total into a number with a bound, from the largest push
        # in each row and the bounds of the cloud.
        found = []
        for cloud, total in zip(clouds, totals, strict=True):
            most = [largest[table.pair[i][j]] for i in size for j in size]
            found.append(_variation.bounded(total, most, cloud, cloud, table.computed))
            if table.dropped:
                found[-1] = found[-1] + _variation.number((0, table.exchange_gap(cloud)))
        return found * 2 if alike else found

    def _paired(self, flat):
        """A table between functions, given row by row, as a list over pairs of them."""
        sums = [(0, 0)] * len(self.integrals.pushes)

        # (i, j) and (j, i) are one pair: add both of their entries, with
        # their bounds, into its place.
        for place, (x, e) in zip(
            (p for row in self.integrals.pair for p in row), flat, strict=True
        ):
            y, f = sums[place]
            sums[place] = x + y, e + f
        return sums

    def level(self, number, spin=0):
        """The energy of an orbital, counted from 1. This is a guess, and not a bound."""
        count = len(self.levels[spin])
        if not (_whole(number) and 1 <= number <= count):
            raise ChemError(f"orbitals are counted from 1 to {count}, not {number!r}")
        return _variation.as_fraction(self.levels[spin][number - 1])


# The number 1, with no error, as a table of one entry.
_WHOLE = [(_ONE, 0)]
_KEPT = 6  # How many of the last fields are mixed.
_FAR = _ONE // 100  # With more hartrees than this to gain, the search is far from settled.


def _getter(places):
    """Takes these places of a list, as a tuple, even if there is only one."""
    if len(places) == 1:
        (place,) = places
        return lambda row: (row[place],)
    return _itemgetter(*places)


def _product(a, b):
    """The product of two tables, as matrices, in steps of 2^-128."""
    columns = list(zip(*b, strict=True))
    return [[_sumprod(x, y) >> _BITS for y in columns] for x in a]


def _less(a, b):
    """The first table less the second, entry by entry."""
    return [list(map(int.__sub__, x, y, strict=True)) for x, y in zip(a, b, strict=True)]


def _overlap(a, b):
    """The sum of the products of all entries."""
    return sum(map(_sumprod, a, b, strict=True)) >> _BITS


def _together(shares, tables):
    """A mixture of tables."""
    return [
        [_sumprod(shares, xs) >> _BITS for xs in zip(*rows, strict=True)]
        for rows in zip(*tables, strict=True)
    ]


def _smallest(lists):
    """Shares that add up to 1, for which the mixture of these lists is smallest, in steps.

    Only a guess. Lists that say nothing new get no share.
    """
    n = len(lists)
    rows = [[exact(sum(map(int.__mul__, x, y, strict=True))) for y in lists] for x in lists]

    # Each product gets the same push (Lagrange), whose size then follows from the sum.
    shares, left = [exact(0)] * n, [[*row, exact(1)] for row in rows]
    for k in reversed(range(n)):
        pivot = left[k][k]

        # The newest go first. One that the others nearly make up is left out.
        if pivot * 10**20 <= rows[k][k] or not pivot:
            for row in left:
                row[k] = exact(0)
            left[k] = [exact(0)] * (n + 1)
            continue

        # Gauss-Jordan elimination, exact in fractions.
        left[k] = [x / pivot for x in left[k]]
        for i in range(n):
            if i != k and left[i][k]:
                times = left[i][k]
                left[i] = [x - times * y for x, y in zip(left[i], left[k], strict=True)]

    # Scale the shares to add up to 1. If nothing is left, take the newest.
    shares = [row[n] for row in left]
    total = sum(shares)
    if not total:
        return [0] * (n - 1) + [_ONE]
    return [round(x / total * _ONE) for x in shares]


def steps(length):
    """A length in Bohr radii, as a short fraction: places of nuclei are ours to choose."""
    return exact(round((length / bohr).value * 10**6)) / 10**6


def in_pairs(first, second, distance, **options):
    """Two atoms at a distance in Bohr radii."""
    return Molecule([(first, (0, 0, 0)), (second, (0, 0, distance))], **options)


def water(degrees, length):
    """A molecule of water with this angle, and bonds of this length in Bohr radii."""
    # Oxygen at the origin, and each hydrogen at half the angle from the z
    # axis, on either side, rounded to millionths of a Bohr radius.
    half = exact(degrees) * pi / 360
    side, up = (round((length * f(half)).value * 10**6) for f in (sin, cos))
    side, up = exact(side) / 10**6, exact(up) / 10**6
    return Molecule([(O, (0, 0, 0)), (H, (side, 0, up)), (H, (-side, 0, up))])


def lowest_point(points):
    """Where a curve through three points at equal steps, a parabola, is lowest."""
    (a, below), (b, middle), (c, above) = points
    if c - b != b - a:
        raise ChemError("the three points need equal steps")

    # The bottom of the parabola, from its slope and its bend at the middle.
    return b + (b - a) * (below - above) / (below - 2 * middle + above) / 2


# Energies of lone atoms already worked out, by element.
_alone = {}


def alone(atom, unpaired):
    """An atom by itself, with the same orbitals that it brings to a molecule."""
    _counting.no_truth_values(unpaired=unpaired)
    if atom not in _alone:
        _alone[atom] = Molecule([(atom, (0, 0, 0))], unpaired=unpaired).energy
    return _alone[atom]


# Measured shapes at rest: NIST CCCBDB, release 22, after Hoy and Bunker (1979) for water, and
# Huber and Herzberg (1979) for nitrogen and oxygen.
# Water: an angle of 104.478 degrees and bonds of 0.9578 angstroms; N2 and
# O2: bonds of 1.0977 and 1.2075 angstroms. Oxygen has two unpaired spins.
_water = water("104.478", steps(exact("0.9578") * angstrom))
_nitrogen = in_pairs(N, N, steps(exact("1.0977") * angstrom))
_oxygen_length = steps(exact("1.2075") * angstrom)
_oxygen = in_pairs(O, O, _oxygen_length, unpaired=2)


def _with_parts(molecule_, *parts):
    """There is at least one part."""
    return len(parts) > 0


@law(
    when=_with_parts,
    source=(
        "Wikipedia, Variational method (quantum mechanics), "
        "https://en.wikipedia.org/wiki/Variational_method_(quantum_mechanics), read on "
        "2026-12-20; Wikipedia, Bond-dissociation energy, "
        "https://en.wikipedia.org/wiki/Bond-dissociation_energy, read on 2026-12-20"
    ),
)
def is_bound(molecule_, *parts):
    """A molecule holds together if it has less energy than its parts (a list of energies).

    Both are upper bounds here, so this is evidence and not proof. `covalent_bonds` proves it
    for hydrogen, whose parts are known exactly.
    """
    # Start the sum at zero in the unit of the parts.
    return molecule_.energy < sum(parts, exact(0) * parts[0])


def frozen_ionization(molecule_, number):
    """Minus the energy of orbital `number`, counted from 1: a guess.

    It is what taking one electron out of that orbital costs if the other orbitals stay as they
    were. The level is the guess of the search, so this is a guess too.
    """
    return -molecule_.level(number) * hartree


def _closed_and_filled(molecule_, number, ionization):
    """Every electron is in a pair, and orbital `number`, counted from 1, holds two of them."""
    up, down = molecule_.filled
    return up == down and _whole(number) and 1 <= number <= up


@law(
    when=_closed_and_filled,
    source=(
        "Koopmans, Physica 1, 104 (1934), https://doi.org/10.1016/S0031-8914(34)90011-2; "
        "Wikipedia, Koopmans' theorem, https://en.wikipedia.org/wiki/Koopmans%27_theorem, "
        "read on 2026-12-27"
    ),
)
def koopmans_ionization(molecule_, number, ionization):
    """The energy to take one electron out of orbital `number` is minus the orbital's energy.

    This is exact if the other orbitals stay as they were (Koopmans). They do not: the ion
    lets them shrink, which makes it cheaper, and the dodging of electrons that orbitals leave
    out makes it dearer again. The two often nearly cancel.
    """
    return agrees(ionization, frozen_ionization(molecule_, number))


def _highest(molecule_):
    """The number of the highest filled orbital of a molecule whose electrons are in pairs."""
    return molecule_.filled[0]


def _ion(molecule_):
    """The same nuclei with one electron less, and its orbitals free to settle anew."""
    return Molecule(molecule_.atoms, charge=1, unpaired=1)


# Measured first ionization energies, NIST WebBook (evaluated, Lias).
_IONIZED = {
    "water": measured("12.621(2) eV", "nist-webbook"),
    "nitrogen": measured("15.581(8) eV", "nist-webbook"),
    "hydrogen": measured("15.42593(5) eV", "nist-webbook"),
}


@theorem
def hydrogen_gives_the_textbook_numbers():
    """Szabo and Ostlund, Modern Quantum Chemistry, chapter 3.

    At 1.4 Bohr radii the overlap is 0.6593, and the energy is -1.1167 hartrees.
    """
    molecule_ = in_pairs(H, H, exact("1.4"))

    # How much the 1s orbitals of the two atoms overlap.
    overlap = _variation.as_fraction(molecule_.integrals.overlaps[0][1])
    return abs(overlap - exact("0.6593")) < exact("1e-4") and (
        abs(molecule_.energy + exact("1.1167")) < exact("1e-4")
    )


@theorem
def water_is_bent():
    """The energy is lowest at 100 degrees. Measured: 104.5, and straight costs far more.

    `molecules` gets the same shape from counting pairs of electrons.
    """
    # The measured bond length, and the energy at 90, 100, and 110 degrees.
    length = steps(exact("0.9578") * angstrom)
    points = [(exact(a), water(a, length).energy) for a in (90, 100, 110)]
    straight = water(180, length).energy

    # The bottom of the parabola, and a straight molecule more than 0.05
    # hartrees higher.
    return (
        exact(99) < lowest_point(points) < exact(102)
        and straight - points[1][1] > exact("0.05")
        and _molecules.shape(_molecules.compound(O, H, H)) == "bent"
    )


@theorem
def oxygen_pulls_electrons_from_hydrogen():
    """Water gets a negative end. Its dipole is 1.73 debye, where 1.857 is measured (CCCBDB)."""
    oxygen, hydrogen, other = _water.charges

    # The debye, the usual unit of a dipole, is 3.33564e-30 coulomb metres.
    # Water is built with z as its axis of symmetry, so its dipole points
    # along z.
    debye = quantity("3.33564e-30 C") * quantity("1 m")
    size = _water.dipole[2] * _constants.elementary_charge * bohr / debye

    # Oxygen is negative, the two hydrogens are equally positive, the whole
    # is neutral, and the dipole is within 10% of the measured one.
    return (
        oxygen < exact("-0.3")
        and hydrogen > exact("0.15")
        and agrees(hydrogen, other)
        and agrees(oxygen + hydrogen + other, 0)
        and abs(size / exact("1.857") - 1) < exact("0.1")
    )


@theorem
def oxygen_is_magnetic():
    """Two of its electrons lie lowest with equal spins, alone in two orbitals of equal energy.

    So liquid oxygen sticks to a magnet. Drawn as O=O, with all electrons in pairs, it should
    not. Pairing them costs 2.3 eV here, and 0.98 eV when measured (7918 cm^-1, CCCBDB).
    """
    paired = in_pairs(O, O, _oxygen_length)
    cost = (paired.energy - _oxygen.energy) * hartree

    # Of 16 electrons, 9 have spin up; the 8th and 9th orbitals of that spin
    # have one energy, and each holds one of the unpaired electrons.
    top = abs(_oxygen.level(9) - _oxygen.level(8))
    return quantity("2 eV") < cost < quantity("2.5 eV") and top < exact("1e-6")


@theorem
def nitrogen_pairs_all_its_electrons():
    """Its three bonds are filled, and the next orbital is far above: it hardly reacts."""
    # 14 electrons fill 7 orbitals of each spin; the 8th is the first empty one.
    gap = (_nitrogen.level(8) - _nitrogen.level(7)) * hartree

    # A lone nitrogen atom has three unpaired electrons.
    return gap > quantity("15 eV") and is_bound(_nitrogen, *[alone(N, 3)] * 2)


@theorem
def helium_forms_no_molecule():
    """Two atoms have more energy together than apart, at every distance tried."""
    # Distances of 1 to 4 Bohr radii.
    return not any(is_bound(in_pairs(He, He, exact(d)), *[alone(He, 0)] * 2) for d in (1, 2, 3, 4))


@theorem
def helium_holds_a_bare_proton():
    """HeH+ was the first molecule in the universe. The proton alone has no electrons."""
    # The nuclei 1.46 Bohr radii apart; the parts are a helium atom and a
    # bare proton, whose energy is zero, so only helium is listed.
    return is_bound(in_pairs(He, H, exact("1.46"), charge=1), alone(He, 0))


@theorem
def methane_is_a_tetrahedron():
    """Its hydrogens are alike, and a flat square costs more than 5 eV.

    The bonds are 1.087 angstroms long, as measured (CCCBDB).
    """
    # A tetrahedron: hydrogens at four corners of a cube around the carbon,
    # whose half-edge is the bond over sqrt(3).
    side = steps(exact("1.087") * angstrom / sqrt(3))
    corners = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
    solid = Molecule([(C, (0, 0, 0))] + [(H, tuple(side * x for x in c)) for c in corners])

    # A flat square, with bonds of the same length.
    side = steps(exact("1.087") * angstrom)
    corners = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0)]
    flat = Molecule([(C, (0, 0, 0))] + [(H, tuple(side * x for x in c)) for c in corners])

    # The four hydrogens carry one charge, and the square costs over 5 eV.
    return (
        all(agrees(charge, solid.charges[1]) for charge in solid.charges[2:])
        and (flat.energy - solid.energy) * hartree > quantity("5 eV")
        and _molecules.shape(_molecules.compound(C, H, H, H, H)) == "tetrahedral"
    )


@theorem
def bonds_come_out_too_weak():
    """What orbitals leave out matters most here: electrons in a bond dodge each other.

    Breaking nitrogen takes 946 kJ per mole, but less than a fifth of that comes out.
    """
    # The energy to pull N2 apart into two atoms, per mole, against the
    # average triple bond of `molecules`.
    found = (2 * alone(N, 3) - _nitrogen.energy) * hartree * _constants.avogadro
    return found < _molecules.bond_energy(N, N, 3) / 5


@theorem
def more_freedom_only_lowers_the_energy():
    """Three Gaussians give helium -2.808, and the many functions of `many_electrons` -2.862."""
    # More functions to mix can only lower the energy, but never below the
    # best that one orbital for each electron can do.
    return alone(He, 0) > _atoms.lowest(He).energy > exact("-2.8617")


@theorem
def turning_a_molecule_changes_nothing():
    """Lithium hydride along an axis, and along a slanted line of the same length.

    This tests every integral with p orbitals, as they mix when the molecule turns.
    """
    # (1, 2, 2) is 3 Bohr radii from the origin, as 1 + 4 + 4 = 9.
    straight = in_pairs(Li, H, exact(3))
    slanted = Molecule([(Li, (0, 0, 0)), (H, (1, 2, 2))])
    return abs(straight.energy - slanted.energy) < exact("1e-7")


@theorem
def electrons_must_fit():
    """Three electrons cannot all be in pairs, and two cannot leave one alone."""
    # H2 with an extra electron, then H2 with one unpaired: both are refused.
    for options in ({"charge": -1}, {"unpaired": 1}):
        try:
            in_pairs(H, H, exact("1.4"), **options)
        except ChemError:
            continue
        return False
    return True


@theorem
def screening_moves_no_energy_by_more_than_its_bound():
    """Two molecules of water 12 Bohr radii apart, with pushes under 10^-8 left out.

    Over half of the blocks of pushes are not worked out, and the energy is the same within the
    bounds of both, which stay below 10^-6 hartrees.
    """
    # A second water, moved along y; once with every push, once screened.
    atoms = _water.atoms + [(a, (x, y + 12, z)) for a, (x, y, z) in _water.atoms]
    whole, screened = Molecule(atoms), Molecule(atoms, screen=exact("1e-8"))
    table = screened.integrals
    return (
        2 * len(table.dropped) > table.blocks
        and abs(whole.energy.value - screened.energy.value)
        <= whole.energy.error + screened.energy.error
        and screened.energy.error < exact("1e-6")
    )


@theorem
def a_molecule_with_no_parts_is_not_compared():
    """Water is compared with its parts, and with none the law refuses it."""
    return is_bound.applies(_water, _water.energy + 1) and not is_bound.applies(_water)


# The Jahn-Teller theorem: a shape that leaves two electronic states with one energy is no
# minimum, and the molecule bends away from it.
_JAHN_TELLER_SOURCE = (
    "Ribeiro and Yuen-Zhou, Continuous vibronic symmetries in Jahn-Teller models, "
    "J. Phys.: Condens. Matter (2018), doi:10.1088/1361-648X/aac89e, arXiv:1705.08104, "
    "equations (1) to (3), after Jahn and Teller, Proc. R. Soc. A 161 (1937) 220"
)
_FRACTION = type(exact(1))


def _a_pair_that_bends(coupling, stiffness, bend, cosine, sine):
    """The coupling is not zero, the stiffness is above zero, the bend is not below zero, and the
    cosine and sine of its direction are exact and lie on the unit circle.
    """
    return (
        coupling != 0
        and stiffness > 0
        and bend >= 0
        and all(
            not isinstance(x, bool) and isinstance(x, (int, _FRACTION))
            for x in (coupling, stiffness, bend, cosine, sine)
        )
        and cosine**2 + sine**2 == 1
    )


def jahn_teller_levels(coupling, stiffness, bend):
    """The two energies of an E pair bent by Q along an e mode: K Q² / 2 ∓ |F| Q.

    They are measured from the energy of the symmetric shape, in hartrees, with Q in Bohr radii,
    F in hartrees per Bohr radius and K in hartrees per square Bohr radius, all exact numbers.
    F is the linear vibronic coupling and K the stiffness of the e mode.
    """
    if not (stiffness > 0 and bend >= 0):
        raise ChemError("give a stiffness above zero and a bend that is not below zero")
    spring = stiffness * bend**2 / 2
    return spring - abs(coupling) * bend, spring + abs(coupling) * bend


def jahn_teller_energy(coupling, stiffness):
    """F² / (2 K): how far the molecule falls below its symmetric shape, at the bend |F| / K."""
    if not stiffness > 0:
        raise ChemError("give a stiffness above zero")
    return coupling**2 / (2 * stiffness)


@law(when=_a_pair_that_bends, source=_JAHN_TELLER_SOURCE)
def jahn_teller(coupling, stiffness, bend, cosine, sine):
    """A pair of electronic states with one energy splits as the molecule bends, so it bends.

    The coupling is not zero, the stiffness is above zero, the bend is not below zero, and the
    cosine and sine of its direction are exact and lie on the unit circle. All are exact numbers
    in hartrees and Bohr radii. In the linear E ⊗ e
    model, a bend Q in the direction φ adds F Q [[cos φ, sin φ], [sin φ, -cos φ]] to the pair,
    which has no trace and whose determinant is -F² Q², so its two energies are ±|F| Q whatever φ.
    With the spring K Q² / 2 the lower one is (K Q - |F|)² / (2 K) - F² / (2 K): never below
    -F² / (2 K), reached at Q = |F| / K, and below the symmetric shape for every Q between 0
    and 2 |F| / K. So the symmetric shape is no minimum and the ground state is not degenerate.
    Refused: F = 0, a mode that does not split the pair, such as any bend of a linear molecule,
    which the theorem leaves out.
    """
    split = (coupling * bend * cosine, coupling * bend * sine)
    determinant = -(split[0] ** 2) - split[1] ** 2
    lower, upper = jahn_teller_levels(coupling, stiffness, bend)
    depth = jahn_teller_energy(coupling, stiffness)
    spring = stiffness * bend**2 / 2
    zero = 0
    return (
        determinant == -((coupling * bend) ** 2)
        and lower - spring == -abs(coupling) * bend
        and upper - spring == abs(coupling) * bend
        and lower + depth == (stiffness * bend - abs(coupling)) ** 2 / (2 * stiffness)
        and lower + depth >= zero
        and (lower < zero) == (zero < bend < 2 * abs(coupling) / stiffness)
    )


@theorem
def a_bent_pair_falls_by_the_square_of_its_coupling_over_twice_its_stiffness():
    """F = 1/50 hartree/bohr, K = 1/5 hartree/bohr²: the minimum is at 1/10 bohr, 1/1000 hartree.

    Bending 1/10 bohr in any of three directions reaches the bottom; bending 1/5 bohr comes back
    to the symmetric energy, and 1/4 bohr goes above it. A pair with no coupling is refused.
    """
    coupling, stiffness = exact("1/50"), exact("1/5")
    bottom = exact("1/10")
    directions = ((1, 0), (0, -1), (exact("3/5"), exact("4/5")))
    return (
        jahn_teller_energy(coupling, stiffness) == exact("1/1000")
        and jahn_teller_levels(coupling, stiffness, bottom)[0] == -exact("1/1000")
        and all(jahn_teller(coupling, stiffness, bottom, c, s) for c, s in directions)
        and jahn_teller(-coupling, stiffness, 2 * bottom, 1, 0)
        and jahn_teller(coupling, stiffness, exact("5/2") * bottom, 0, 1)
        and jahn_teller_levels(coupling, stiffness, 2 * bottom)[0] == 0
        and not jahn_teller.applies(0, stiffness, bottom, 1, 0)
    )


@theorem
def one_orbital_cannot_relax():
    """With one function on each atom, H2 and its ion have one bonding orbital between them.

    The ion cannot change it, so taking out an electron costs just minus its energy, 15.7 eV.
    15.43 eV is measured. The gap is not the dodging of the two electrons, which would push the
    other way: the ion has one electron and nothing to dodge, so dodging lowers only the neutral
    molecule and makes ionizing dearer. It comes from the one function on each atom and from the
    nuclei held still, while the measured threshold lets the ion's bond stretch.
    """
    molecule_ = in_pairs(H, H, exact("1.4"))
    found = frozen_ionization(molecule_, 1)
    settled = (_ion(molecule_).energy - molecule_.energy) * hartree
    return abs(found - settled) < quantity("1e-6 eV") and abs(
        found / _IONIZED["hydrogen"] - 1
    ) < exact("0.03")


@theorem
def the_ion_settles_below_frozen_orbitals():
    """Letting the orbitals of the ion settle makes ionizing cheaper than Koopmans says.

    For water by 2.3 eV, for nitrogen by 0.2 eV.
    """
    return all(
        (_ion(molecule_).energy - molecule_.energy) * hartree
        < frozen_ionization(molecule_, _highest(molecule_))
        for molecule_ in (_water, _nitrogen)
    )


@theorem
def koopmans_beats_the_settled_ion():
    """The errors cancel in part: minus the highest level is nearer what is measured.

    Water: 10.6 eV by Koopmans and 8.4 eV with the ion settled, against 12.62 measured.
    Nitrogen: 14.7 and 14.4 eV, against 15.58.
    """
    for name, molecule_ in (("water", _water), ("nitrogen", _nitrogen)):
        measured_ = _IONIZED[name]
        found = frozen_ionization(molecule_, _highest(molecule_))
        settled = (_ion(molecule_).energy - molecule_.energy) * hartree
        if not abs(found - measured_) < abs(settled - measured_):
            return False
    return True


@theorem
def few_orbitals_give_too_little():
    """With three Gaussians an orbital, water's top level gives 10.6 eV, 16% under 12.62 eV."""
    found = frozen_ionization(_water, _highest(_water))
    return exact("0.8") < found / _IONIZED["water"] < exact("0.9")


@theorem
def koopmans_needs_electrons_in_pairs():
    """Oxygen has two unpaired electrons, and an empty orbital has none to give.

    Water's top filled orbital, the fifth, is taken, and the law holds for its own level.
    """
    top = frozen_ionization(_water, 5)
    return (
        not koopmans_ionization.applies(_oxygen, 8, top)
        and not koopmans_ionization.applies(_water, 6, top)
        and koopmans_ionization(_water, 5, top)
    )
