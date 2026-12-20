"""Atoms with any number of electrons, from the equation of Schrodinger.

The equation cannot be solved for more than one electron. Hartree and Fock found the best state
in which each electron has an orbital of its own: every electron then moves in the average
field of all others. Electrons with equal spins also keep apart, because they cannot share a
place (exchange).

Such a state has an energy that can be worked out with bounds, and by the rule of Ritz the true
energy is below it. The search for the orbitals may therefore round as it likes. What it leaves
out is how electrons dodge each other from moment to moment. That is about 1% of the energy,
but it matters for small differences.

Lengths are in Bohr radii and energies in hartrees. The nucleus is a still point, and electrons
are slow, which is wrong by more than 1% from about 30 protons on.
"""

from math import factorial as _factorial
from math import isqrt as _isqrt

_angular = use("angular_momentum")
_counting = use("counting")
_isotopes = use("isotopes")
_shells = use("shells")
_trends = use("periodic_trends")
_two = use("two_electrons")
_variation = use("variation")

# Numbers are kept as whole numbers of steps of 2^-128, as `variation` does.
_BITS, _ONE = _variation.BITS, _variation.ONE

# The unit of energy, about 27.2 eV, as in `two_electrons`.
hartree = _two.hartree

# An orbital is a mixture of functions r^(n-1) e^(-k r). Each row has the best energy known for
# a state of this kind, and then n, the letter for l, and the values of k: Bunge, Barrientos, and
# Bunge, At. Data Nucl. Data Tables 53, 113 (1993). The mixtures are found here.
_FUNCTIONS = {
    He: "-2.861679993 1s:1.4595 2s:2.6298,1.7504 3s:5.3244",
    Li: "-7.432726924 1s:4.3069,2.4573 2s:7.4527,1.8504,0.7667,0.6364 3s:6.7850",
    Be: "-14.57302313 1s:5.7531,3.7156 2s:4.4661,1.2919,0.8555 3s:9.9670,3.7128",
    B: (
        "-24.52906069 1s:7.0178,3.9468 2s:5.7420,1.5436,1.0802 3s:12.7297,2.7646 "
        "2p:5.7416,2.6341,1.8340,1.1919,0.8494"
    ),
    C: (
        "-37.68861890 1s:8.4936,4.8788 2s:7.0500,2.2640,1.4747,1.1639 3s:15.4660 "
        "2p:7.0500,3.2275,2.1908,1.4413,1.0242"
    ),
    N: (
        "-54.40093415 1s:9.9051,5.7429 2s:8.3087,2.7611,1.8223,1.4191 3s:17.9816 "
        "2p:8.3490,3.8827,2.5920,1.6946,1.1914"
    ),
    O: (
        "-74.80939840 1s:11.2970,6.5966 2s:9.5546,3.2482,2.1608,1.6411 3s:20.5019 "
        "2p:9.6471,4.3323,2.7502,1.7525,1.2473"
    ),
    F: (
        "-99.40934928 1s:12.6074,7.4101 2s:10.7416,3.7543,2.5009,1.8577 3s:23.2475 "
        "2p:11.0134,4.9962,3.1540,1.9722,1.3632"
    ),
    Ne: (
        "-128.5470980 1s:13.9074,8.2187 2s:11.9249,4.2635,2.8357,2.0715 3s:26.0325 "
        "2p:12.3239,5.6525,3.5570,2.2056,1.4948"
    ),
    Na: (
        "-161.8589113 1s:15.3319,9.0902 2s:13.2013,4.7444,3.1516,2.4047 "
        "3s:28.4273,1.3179,0.8911,0.6679 2p:13.6175,6.2193,3.8380,2.3633,1.5319"
    ),
    Mg: (
        "-199.6146361 1s:17.0241,10.0727 2s:14.6751,5.1514,3.4870,2.5249 "
        "3s:29.9018,1.7568,1.1659,0.8244 2p:14.9021,6.8076,4.1426,2.7152,1.4623"
    ),
    Al: (
        "-241.8767070 1s:18.1792,10.8835 2s:15.7593,5.7600,4.0085,2.8676 "
        "3s:33.5797,2.1106,1.3998,1.0003 2p:14.4976,6.6568,4.2183,3.0026 "
        "3p:11.0822,1.6784,1.0788,0.7494"
    ),
    Si: (
        "-288.8543622 1s:19.5017,11.7539 2s:16.9664,6.3693,4.5748,3.3712 "
        "3s:36.5764,2.4996,1.6627,1.1812 2p:15.7304,7.2926,4.6514,3.3983 "
        "3p:12.0786,2.0349,1.3221,0.9143"
    ),
    P: (
        "-340.7187806 1s:20.8264,12.6329 2s:18.1768,6.9865,5.1340,3.7311 "
        "3s:39.5397,2.9558,1.9407,1.3616 2p:20.2974,9.3161,5.5199,3.9517 "
        "3p:15.5633,2.2826,1.4968,1.0527"
    ),
    S: (
        "-397.5048955 1s:22.2949,13.5666 2s:19.4969,7.5145,5.7222,4.2264 "
        "3s:42.1787,3.3088,2.1707,1.5140 2p:22.6414,10.4197,6.1160,4.4156 "
        "3p:17.3448,2.6496,1.6975,1.1477"
    ),
    Cl: (
        "-459.4820719 1s:23.7918,14.4872 2s:20.8326,9.4342,6.4160,4.7671 "
        "3s:44.4484,3.5704,2.3743,1.6610 2p:24.4396,11.4909,6.6724,4.8559 "
        "3p:18.9808,2.9926,1.8970,1.2586"
    ),
    Ar: (
        "-526.8175122 1s:25.5708,15.6262 2s:22.3994,10.5300,7.0534,5.4120 "
        "3s:46.7052,3.7982,2.5495,1.7965 2p:26.6358,12.7337,7.3041,5.3353 "
        "3p:20.7765,3.3171,2.0947,1.3780"
    ),
    K: (
        "-599.1647831 1s:16.9317 2s:23.6708,6.7720 3s:20.5358,4.0061,2.4110 "
        "4s:8.4209,3.7899,1.4301,0.9450,0.6607 2p:26.2044,11.1009,5.6095,2.4374 "
        "3p:8.7158,1.9702,1.3184"
    ),
    Ca: (
        "-676.7581817 1s:17.6670 2s:24.5295,7.2525 3s:21.3493,3.6185,2.6126 "
        "4s:8.7808,6.0113,1.5770,1.0566,0.7584 2p:28.8909,11.9319,6.0967,2.5605 "
        "3p:9.4272,2.1782,1.3295"
    ),
    Cr: (
        "-1043.356368 1s:24.7292 2s:21.1386,9.9971 3s:30.4212,7.3629,5.1830,3.4391 "
        "4s:11.9538,2.1124,1.3241,0.8703 2p:37.4230,14.8415,7.8404,3.6199 "
        "3p:11.9471,2.9491,1.9545 3d:11.4813,5.8159,3.4526,1.9741,1.1473"
    ),
    Cu: (
        "-1638.963723 1s:29.6964 2s:25.2508,12.5550 3s:36.3548,9.2482,6.2646,4.1881 "
        "4s:14.8890,2.4698,1.4684,0.9292 2p:48.7948,18.4738,9.9976,4.7454 "
        "3p:15.1401,3.8217,2.5167 3d:14.1915,7.5450,4.4604,2.5096,1.4098"
    ),
}


def best_known(atom):
    """The energy of the best state of this kind, from the table."""
    return exact(_FUNCTIONS[atom].split()[0])


def functions(atom):
    """The functions for each l, as pairs of n and k in steps of 1 / 10000."""
    # Each part reads as "2p:5.7416,2.6341", the subshell and then its
    # values of k.
    found = {}
    for part in _FUNCTIONS[atom].split()[1:]:
        name, values = part.split(":")
        kept = found.setdefault("spd".index(name[1]), [])
        kept.extend((int(name[0]), int(exact(x) * 10000)) for x in values.split(","))
    return found


def direction_share(first, second, k):
    """What two directions (l, m) have in common with a pattern of order k (Gaunt).

    The result is the square and the sign of sqrt(4 pi / (2 k + 1)) times the integral of the
    two harmonics and the pattern over all directions.
    """
    _counting.no_truth_values(k=k)
    (a, m), (b, n) = first, second
    q = m - n

    # The rules of angular momentum: without them the integral is zero.
    if abs(q) > k or (a + b + k) % 2 or not abs(a - b) <= k <= a + b:
        return exact(0), 1
    # The integral over the cosine x of (1 - x^2)^p times the three polynomials.
    p = (abs(m) + abs(n) + abs(q)) // 2
    product = [exact(1)]
    for angular, part in ((a, m), (b, n), (k, q)):
        product = _multiplied(product, _legendre(angular, abs(part)))
    for _ in range(p):
        product = _multiplied(product, [1, 0, -1])

    # The integral of each even power x^i from -1 to 1 is 2 / (i + 1); odd
    # powers give nothing.
    area = sum(2 * x / (i + 1) for i, x in enumerate(product) if i % 2 == 0)

    # The sizes that make each harmonic have size 1.
    size = exact(1)
    for angular, part in ((a, m), (b, n), (k, q)):
        size *= exact(_factorial(angular - abs(part))) / _factorial(angular + abs(part))

    # Each harmonic with a positive m carries a sign of (-1)^m.
    flips = sum(part for part in (m, n, q) if part > 0)
    sign = -1 if (area < 0) != (flips % 2 == 1) else 1
    return size * area**2 * (2 * a + 1) * (2 * b + 1) / 4, sign


def _multiplied(p, q):
    """The product of two polynomials, each a list of its numbers, lowest power
    first."""
    out = [exact(0)] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            out[i + j] += x * y
    return out


def _legendre(angular, part):
    """The slope of order `part` of the Legendre polynomial, lowest power first."""
    powers = [exact(0)] * (angular + 1)
    for j in range(angular // 2 + 1):
        top = (-1) ** j * _factorial(2 * angular - 2 * j)
        below = 2**angular * _factorial(j) * _factorial(angular - j)
        powers[angular - 2 * j] = exact(top) / (below * _factorial(angular - 2 * j))
    for _ in range(part):
        powers = [i * x for i, x in enumerate(powers)][1:] or [exact(0)]
    return powers


class Tables:
    """Every integral that an atom needs, for its functions, good to one step of 2^-128.

    Each is a ratio of two whole numbers, and is rounded only once, when they are divided.
    """

    def __init__(self, protons, basis):
        """`basis` lists pairs of n and k for each l. Functions are scaled to about size 1."""
        self.basis = basis
        # Any scale will do, as states are scaled later. These are short fractions.
        self.scale = {
            a: [
                _isqrt(
                    (2 * k) ** (2 * n + 1) * 10**80 // (10000 ** (2 * n + 1) * _factorial(2 * n))
                )
                for n, k in members
            ]
            for a, members in basis.items()
        }  # In steps of 10^-40.

        # The energy and the overlap of each two functions of one l, for one
        # electron alone.
        self.h, self.s = {}, {}
        for a, members in basis.items():
            rows = [
                [self._single(protons, a, i, j) for j in range(len(members))]
                for i in range(len(members))
            ]
            self.h[a] = [[x for x, _ in row] for row in rows]
            self.s[a] = [[x for _, x in row] for row in rows]

        # Integrals that push two electrons apart, made only when they are first
        # asked for.
        self._pairs = {}
        self._known = {}

    def _single(self, protons, a, i, j):
        """The energy of one electron between two functions, and their overlap."""
        (n, k), (m, q) = self.basis[a][i], self.basis[a][j]
        k, q = exact(k) / 10000, exact(q) / 10000

        def area(power):
            """The integral of r^power e^(-(k + q) r), over r from 0 on."""
            return exact(_factorial(power)) / (k + q) ** (power + 1)

        # The kinetic energy, half the product of the two slopes, with the
        # l (l + 1) / r^2 of the orbit; then the pull of the nucleus, -Z / r.
        motion = (n * m + a * (a + 1)) * area(n + m - 2) - (n * q + m * k) * area(n + m - 1)
        motion = (motion + k * q * area(n + m)) / 2
        size = exact(self.scale[a][i] * self.scale[a][j]) / 10**80
        values = (motion - protons * area(n + m - 1)) * size, area(n + m) * size

        # Round once, to whole steps of 2^-128.
        return tuple(round(x * _ONE) for x in values)

    def push(self, k, a, b, c, d):
        """How pairs of functions push each other through the pattern of order k.

        The first electron is in a pair from l = a and b, and the second from c and d.
        """
        key = (k, a, b, c, d)
        if key not in self._known:
            first, second = self._pair(a, b), self._pair(c, d)
            self._known[key] = [[self._push(k, x, y) for y in second] for x in first]
        return self._known[key]

    def _pair(self, a, b):
        """The product of each function of l = a with each of l = b, with their
        scales."""
        return [
            (n + m, k + q, x * y)
            for (n, k), x in zip(self.basis[a], self.scale[a], strict=True)
            for (m, q), y in zip(self.basis[b], self.scale[b], strict=True)
        ]

    def _push(self, k, first, second):
        """The push between two products of functions, through the pattern of
        order k.

        It goes as r^k / R^(k + 1), with r the nearer and R the farther of the
        two electrons.
        """
        (p, a, size), (q, b, other) = first, second
        key = (k, p, a, q, b)
        if key not in self._pairs:
            # Split the space in two: the first electron farther out, or the
            # second.
            both = 10000 ** (p + q + 1)
            self._pairs[key] = [
                _nested(p - k - 1, a, q + k, b),
                _nested(q - k - 1, b, p + k, a),
                both,
            ]
        (top, below), (top2, below2), both = self._pairs[key]
        size = size * other * both
        return (size * top << _BITS) // (below * 10**160) + (size * top2 << _BITS) // (
            below2 * 10**160
        )


def _nested(a, fast, b, slow):
    """The integral of x^a e^(-fast x) over x > y, times y^b e^(-slow y), as top and bottom."""
    both = fast + slow
    top = sum(
        _factorial(a) // _factorial(i) * _factorial(b + i) * fast**i * both ** (a - i)
        for i in range(a + 1)
    )
    return top, fast ** (a + 1) * both ** (a + b + 1)


# The tables made so far, for each nucleus and set of functions.
_known_tables = {}


def _tables(protons, basis):
    """An atom and its ions use the same integrals, so they are made once."""
    key = (protons, repr(basis))
    if key not in _known_tables:
        _known_tables[key] = Tables(protons, basis)
    return _known_tables[key]


class Group:
    """The electrons of one subshell with one direction of spin. They share a radial shape."""

    def __init__(self, n, angular, spin, parts):
        """`parts` lists the m of each electron."""
        self.n, self.angular, self.spin, self.parts = n, angular, spin, tuple(parts)
        self.shape = None


def seats(filled, places=None):
    """The groups of a configuration, as {(n, l): number}.

    Electrons take different directions with equal spins first, from the highest m (Hund).
    `places` can give the directions for both spins instead, for other states.
    """
    groups = []
    for (n, a), number in sorted(filled.items()):
        # Up spins take the directions first, from the highest m; down spins
        # follow when all directions have one.
        directions = list(range(a, -a - 1, -1))
        up, down = directions[:number], directions[: max(0, number - len(directions))]
        if places and (n, a) in places:
            up, down = places[n, a]
        if not _shells.respects_exclusion({(n, a): number}) or len(set(up)) < len(up):
            raise ChemError("two electrons cannot share an orbital and a spin")
        groups += [Group(n, a, s, m) for s, m in ((1, up), (-1, down)) if m]
    return groups


def links(one, other):
    """How two groups act on each other: for each order k, the push and the exchange.

    These are sums over the electrons, and exact.
    """
    a, b = one.angular, other.angular
    push, exchange = {}, {}

    # The push of the average cloud of each group on the other. Only even orders
    # survive.
    for k in range(0, 2 * min(a, b) + 1, 2):
        total = exact(0)
        for m in one.parts:
            for q in other.parts:
                # For equal directions, the square root of the two squares is a fraction.
                x, sign = direction_share((a, m), (a, m), k)
                y, sign2 = direction_share((b, q), (b, q), k)
                total += sign * sign2 * _root(x) * _root(y)
        if total:
            push[k] = total

    # Electrons with equal spins also swap places, which takes some of the push
    # away (exchange).
    if one.spin == other.spin:
        for k in range(abs(a - b), a + b + 1, 2):
            total = sum(
                direction_share((a, m), (b, q), k)[0] for m in one.parts for q in other.parts
            )
            if total:
                exchange[k] = total
    return push, exchange


def _root(x):
    """The square root of a fraction that is the square of another one."""
    top, below = _isqrt(x.numerator), _isqrt(x.denominator)
    if top**2 != x.numerator or below**2 != x.denominator:
        raise ChemError("this should have been a square")
    return exact(top) / below


class State:
    """The best state found with one orbital for each electron, and its energy with bounds."""

    def __init__(self, protons, basis, filled, places=None, rounds=30):
        """Search for the orbitals, and then compute the energy of what was found."""
        self.tables, self.groups = _tables(protons, basis), seats(filled, places)
        groups = self.groups
        self.links = {
            (i, j): links(x, y) for i, x in enumerate(groups) for j, y in enumerate(groups)
        }
        self.levels = [0] * len(groups)
        self._search(rounds)
        self.energy = self._energy()

    def _search(self, rounds):
        """Let each orbital settle in the average field of the others, again and again."""
        tables, groups = self.tables, self.groups
        # Full subshells of the same l and spin feel the same field, so it is made once.
        feels = [self._shares(i) for i in range(len(groups))]
        kinds = {i: feels.index(feel) for i, feel in enumerate(feels)}
        fields = {i: tables.h[groups[i].angular] for i in kinds.values()}
        before = None

        # Find the orbitals in the present fields, then the fields that those
        # orbitals make.
        for turn in range(rounds):
            kept = {i: _variation.states(f, tables.s[groups[i].angular]) for i, f in fields.items()}
            for i, g in enumerate(groups):
                self.levels[i], g.shape = kept[kinds[i]][g.n - g.angular - 1]
            new = {i: self._field(groups[i].angular, feels[i]) for i in fields}

            # Mix each new field with the old one, so that the search does not
            # swing back and forth.
            if turn > 0:
                new = {i: mixed(table, fields[i]) for i, table in new.items()}
            fields = new
            total = sum(self.levels)
            # The energy of the state is far closer than its levels: its error is squared.
            if before is not None and abs(total - before) < _ONE >> 13:
                return
            before = total
        raise ChemError(
            f"the electrons of this atom did not settle in {rounds} rounds, so its energy "
            "would mean little; allow more `rounds`, or fill other orbitals"
        )

    def _shares(self, i):
        """How strongly one electron of a group feels each other group, as a list to compare."""
        g, felt = self.groups[i], [self.groups[i].angular]
        for j, other in enumerate(self.groups):
            for way, parts in enumerate(self.links[i, j]):
                felt += [
                    (way, other.angular, k, j, share / len(g.parts)) for k, share in parts.items()
                ]
        return felt

    def _field(self, a, shares):
        """The energy of one electron with this l among all others, between its functions."""
        tables, clouds = self.tables, {}

        # The cloud of each other group, in its functions, weighted by how
        # strongly it is felt.
        for way, b, k, j, share in shares[1:]:
            shape = self.groups[j].shape
            wide, share = range(len(shape)), round(share * _ONE)
            cloud = clouds.setdefault((way, b, k), [[0] * len(shape) for _ in wide])
            for p in wide:
                part = shape[p] * share >> _BITS
                for q in wide:
                    cloud[p][q] += part * shape[q] >> _BITS

        # Start from one electron alone with the nucleus, then add the push of
        # every cloud.
        field = [list(row) for row in tables.h[a]]
        size = range(len(field))
        for (way, b, k), cloud in clouds.items():
            wide = len(cloud)

            # The plain push of a cloud, or, for equal spins, the exchange that
            # takes some away.
            if way == 0:
                table, flat = tables.push(k, a, a, b, b), [x for row in cloud for x in row]
                for p in size:
                    for q in size:
                        row = table[p * len(field) + q]
                        field[p][q] += sum(map(int.__mul__, row, flat, strict=True)) >> _BITS
            else:
                table = tables.push(k, a, b, a, b)
                for p in size:
                    for q in size:
                        part = sum(
                            sum(
                                map(
                                    int.__mul__,
                                    table[p * wide + r][q * wide : (q + 1) * wide],
                                    cloud[r],
                                    strict=True,
                                )
                            )
                            for r in range(wide)
                        )
                        field[p][q] -= part >> _BITS
        return field

    def _orbitals(self):
        """The shapes as pairs with bounds, made exactly independent and of size 1.

        Orbitals with the same l and spin must not overlap. From each, what it shares with the
        ones before is taken away (Gram and Schmidt).
        """
        kinds = [(g.angular, g.spin) for g in self.groups]
        shapes = [[] for _ in kinds]
        for kind in set(kinds):
            mine = [i for i, other in enumerate(kinds) if other == kind]
            table = self.tables.s[kind[0]]
            turned = _variation.independent([self.groups[i].shape for i in mine], table)
            for i, shape in zip(mine, turned, strict=True):
                shapes[i] = shape
        return shapes

    def _energy(self):
        """The energy of the state, with a bound that counts every rounding."""
        shapes, tables = self._orbitals(), self.tables
        total = exact(0)

        # The energy of each electron alone with the nucleus.
        for g, shape in zip(self.groups, shapes, strict=True):
            alone = _squeezed(tables.h[g.angular], _variation.products(shape, shape), len(shape))
            total = total + alone * len(g.parts)

        # Then the push between each two groups, counted once, less the exchange
        # for equal spins.
        for (i, j), (push, exchange) in self.links.items():
            if j > i:
                continue
            a, b = self.groups[i].angular, self.groups[j].angular

            # Within one group each pair is met twice, so it counts half.
            times = exact("1/2") if i == j else exact(1)
            for k, share in push.items():
                one, two = (
                    _variation.products(shapes[i], shapes[i]),
                    _variation.products(shapes[j], shapes[j]),
                )
                total = (
                    total + _variation.between(tables.push(k, a, a, b, b), one, two) * share * times
                )
            for k, share in exchange.items():
                mixed = _variation.products(shapes[i], shapes[j])
                total = (
                    total
                    - _variation.between(tables.push(k, a, b, a, b), mixed, mixed) * share * times
                )
        return total


def mixed(new, old):
    """Mostly the new table, with a little of the old one, so that the search settles."""
    return [
        [(3 * x + y) // 4 for x, y in zip(p, q, strict=True)] for p, q in zip(new, old, strict=True)
    ]


def _squeezed(table, both, size):
    """The energy of one orbital with this table, from `both`, its numbers times
    each other."""
    flat = [x for row in table for x in row]
    return _variation.between([flat], [(_ONE, 0)], both)


# The states found so far, for each atom, configuration, and choice of
# directions.
_made = {}


def lowest(atom, filled=None, places=None):
    """The best state of an atom or ion. Without `filled` it is the neutral atom of `shells`."""
    filled = _shells.configuration(atom) if filled is None else filled
    key = (str(atom), tuple(sorted(filled.items())), repr(places))
    if key not in _made:
        basis = functions(atom)

        # The table lists no d functions for this atom; four, spread from
        # k = 0.3 to 3, are added.
        if any(angular == 2 for _, angular in filled) and 2 not in basis:
            basis[2] = [(3, k) for k in (3000, 6000, 12000, 30000)]
        _made[key] = State(_isotopes.atomic_number(atom), basis, filled, places)
    return _made[key]


def without(filled, n, angular):
    """A configuration with one electron taken out of a subshell."""
    _counting.no_truth_values(n=n, angular=angular)
    left = dict(filled)
    left[n, angular] -= 1
    return {subshell: number for subshell, number in left.items() if number}


def ionization_energy(atom):
    """The energy to take out the outermost electron: two whole calculations, subtracted."""
    filled = _shells.configuration(atom)

    # Take out an electron from the last subshell, by (n, l), and compare the
    # two energies.
    return (lowest(atom, without(filled, *max(filled))).energy - lowest(atom).energy) * hartree


def _helium_to_potassium(atom):
    """The atom is one from helium (2) to potassium (19), with the best functions in the table."""
    return len(atom.atoms) == 1 and 2 <= _isotopes.atomic_number(atom) <= 19


@law(
    when=_helium_to_potassium,
    fitted_on="the first ionization energies of helium to potassium in periodic_trends (PubChem)",
)
def predicts_ionization(atom):
    """Approximate: to 15%, as it leaves out how electrons dodge each other."""
    return abs(ionization_energy(atom) / _trends.ionization_energy(atom) - 1) < exact("0.15")


@theorem
def full_shells_match_the_best_published_energies():
    """Helium, beryllium, neon, and argon, to a part in a hundred million."""
    return all(abs(lowest(a).energy / best_known(a) - 1) < exact("1e-8") for a in (He, Be, Ne, Ar))


@theorem
def open_shells_gain_a_little_from_freedom():
    """Here electrons with opposite spins may have different orbitals, unlike in the table.

    The energy can then only go down, and it does, by less than 5 thousandths of a hartree.
    """
    # How far below the table's energy each of these atoms comes out.
    gains = [best_known(a) - lowest(a).energy for a in (Li, B, C, N, O, F)]
    return all(0 < gain < exact("0.005") for gain in gains)


@theorem
def one_electron_gives_hydrogen_back():
    """With e^(-r) among the functions the search finds -1/2, which `schrodinger` proves exact."""
    equation = use("schrodinger")

    # Hydrogen, from three functions: e^(-r), e^(-2r), and r e^(-1.5 r).
    found = State(1, {0: [(1, 10000), (1, 20000), (2, 15000)]}, {(1, 0): 1}).energy

    # Two points at which to check that the exact state solves the equation.
    at = [(exact(1), exact(2), exact(2)), (exact(2), exact(3), exact(6))]
    wave = equation.hydrogen_wave(1, 0, lambda x, y, z: 1)
    return abs(found + exact("1/2")) < exact("1e-20") and equation.stationary(
        wave, equation.pull_of(1), exact("-1/2"), at
    )


@theorem
def what_is_left_out_is_small_but_matters():
    """Helium lacks 1.1 eV of its 79, which the state with the distance between electrons has."""
    missing = (lowest(He).energy - _two.helium) * hartree
    return quantity("1.1 eV") < missing < quantity("1.2 eV")


@theorem
def the_second_row_follows_from_the_equation():
    """No measured energy goes in. Lithium takes 5.34 eV (measured: 5.39), and neon 19.8 (21.6)."""
    row = (Li, Be, B, C, N, O, F, Ne)
    return all(predicts_ionization(a) for a in row) and (
        quantity("5.3 eV") < ionization_energy(Li) < quantity("5.4 eV")
    )


@theorem
def calcium_is_off_by_a_sixth_so_the_prediction_stops_at_potassium():
    """Calcium comes out 16% low, so it is outside the range, and so are hydrogen and chromium."""
    return predicts_ionization.applies(K) and not any(
        predicts_ionization.applies(atom) for atom in (H, Ca, Cr, water)
    )


@theorem
def boron_and_oxygen_are_easier_than_their_neighbours():
    """The two dips in the row come out. Boron starts a p subshell, and oxygen a pair in one."""
    e = ionization_energy
    return e(B) < e(Be) and e(O) < e(N) and e(Li) < e(B) < e(C) < e(N) < e(F) < e(Ne)


@theorem
def equal_spins_lie_lowest():
    """Hund's first rule, for carbon: with opposite spins in one orbital it has 1.6 eV more.

    Measured: 1.26 eV (NIST). Equal spins keep the two electrons apart, so they push less.
    """
    # Both 2p electrons of carbon in the orbital with m = 1, one with each spin.
    paired = lowest(C, places={(2, 1): ([1], [1])})
    step = (paired.energy - lowest(C).energy) * hartree
    return quantity("1.5 eV") < step < quantity("1.7 eV")


@theorem
def potassium_starts_a_new_row():
    """Its last electron takes 4s and not 3d, which would cost 2.4 eV more (measured: 2.67).

    In hydrogen, 3d lies lower. But an s electron dives through the others to the nucleus.
    """
    # Potassium with its last electron moved from 4s to 3d.
    other = without(_shells.configuration(K), 4, 0) | {(3, 2): 1}
    step = (lowest(K, other).energy - lowest(K).energy) * hartree
    return (4, 0) in _shells.configuration(K) and quantity("2.3 eV") < step < quantity("2.6 eV")


@theorem
def chromium_breaks_the_filling_rule_for_a_reason():
    """Six equal spins in 3d and 4s beat the two pairs of the rule, by 1.2 eV (measured: 0.96)."""
    # The configuration that the filling rule predicts for chromium, with its 24
    # protons.
    rule = _shells.filling_order(24)
    step = (lowest(Cr, rule).energy - lowest(Cr).energy) * hartree
    return rule != _shells.configuration(Cr) and quantity("1.1 eV") < step < quantity("1.3 eV")


@theorem
def directions_combine_as_angular_momenta_do():
    """The shares used here are squares of the couplings in `angular_momentum`."""
    # Pairs of (l, m), and the order k of the pattern between them.
    cases = [((1, 1), (1, 0), 2), ((1, 1), (0, 0), 1), ((2, 1), (1, -1), 3), ((2, 2), (2, 0), 4)]

    def coupled(one, other, k):
        """The share for these two directions, from the couplings of
        `angular_momentum`."""
        (a, m), (b, n) = one, other
        couple = _angular.coupling
        flat = couple(exact(b), exact(0), exact(k), exact(0), exact(a), exact(0))
        turned = couple(exact(b), exact(n), exact(k), exact(m - n), exact(a), exact(m))
        return (flat * turned) ** 2 * (2 * b + 1) / (2 * a + 1)

    return all(agrees(direction_share(*x)[0], coupled(*x)) for x in cases)


@theorem
def two_electrons_never_share_an_orbital_and_a_spin():
    """A third electron in 1s is refused, so lithium must use 2s."""
    return not _shells.respects_exclusion({(1, 0): 3}) and (2, 0) in _shells.configuration(Li)
