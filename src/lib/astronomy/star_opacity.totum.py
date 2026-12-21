"""How much the hot gas inside a star stands in the way of its light.

Light made in the middle of the Sun does not shine out. It bounces off electrons, or is swallowed by
atoms that have kept a few of theirs, and takes a long time to get out. How often that happens
decides how bright a star is. This is called its opacity: the area that a kilogram of gas puts in
the way.

Bouncing off free electrons is simple, and one theorem works it out. What atoms swallow takes a list
of millions of lines, which this library cannot make. So it is read from the tables of the OPAL
project, which computed them, between points a tenth apart in the logarithm of the temperature.
"""

from functools import lru_cache as _remembered

from totum.numbers.units import middle

_constants = use("constants")
_photons = use("photon_scattering")
_qed = use("quantum_electrodynamics")

# Iglesias and Rogers, ApJ 464, 943 (1996), file GN93hz, tables 8, 47, and 73. Each is for one
# share of hydrogen. Heavier atoms are 2% of the mass, in the mix of Grevesse and Noels (1993), and
# the rest is helium. Each row starts with log10 T. Then come 1000 log10 of the opacity in cm^2/g,
# for log10 R from -5 to -0.5 in steps of a half. R is the density in g/cm^3 divided by the cube of
# the temperature in millions of kelvin.
_TABLES = {
    exact("0.00"): """
        5.8  -581  -456  -215   193   718  1221  1630  1946  2203  2435
        5.9  -595  -495  -300    39   515  1026  1469  1811  2082  2323
        6.0  -601  -511  -337   -28   408   896  1343  1702  1989  2240
        6.1  -592  -515  -357   -72   327   792  1240  1618  1920  2168
        6.2  -574  -495  -353  -101   266   713  1161  1543  1834  2057
        6.3  -595  -492  -331   -90   250   672  1094  1445  1706  1886
        6.4  -645  -557  -374   -91   255   645  1008  1294  1515  1677
        6.5  -668  -613  -471  -193   182   551   858  1098  1291  1455
        6.6  -680  -641  -541  -326    14   370   658   881  1062  1240
        6.7  -688  -660  -587  -428  -154   164   439   658   844  1046
        6.8  -694  -674  -624  -505  -293   -27   225   442   643   876
        6.9  -698  -683  -647  -561  -402  -183    52   258   486   741
        7.0  -698  -685  -657  -594  -474  -297   -94   125   375   631
        7.1  -702  -687  -657  -600  -500  -352  -171    46   280   525
        7.2  -708  -695  -664  -603  -506  -373  -214   -21   176   414
        7.3  -714  -705  -681  -626  -530  -407  -266  -111    66   299
        7.4  -720  -714  -698  -656  -578  -471  -346  -213   -41   194
        7.5  -727  -723  -712  -683  -628  -543  -432  -306  -137    89
        7.6  -736  -733  -724  -704  -668  -599  -504  -386  -222    -7
        7.7  -745  -743  -737  -723  -698  -640  -563  -455  -300  -103
        7.8  -757  -756  -751  -743  -720  -675  -610  -518  -376  -204
    """,
    exact("0.35"): """
        5.8  -456  -338  -105   300   820  1305  1691  1986  2225  2443
        5.9  -470  -374  -187   145   618  1120  1541  1859  2113  2339
        6.0  -476  -389  -221    80   510   991  1421  1758  2027  2260
        6.1  -467  -392  -239    37   430   889  1323  1680  1963  2191
        6.2  -447  -370  -233     9   370   811  1245  1607  1877  2080
        6.3  -464  -363  -209    21   353   768  1176  1507  1746  1910
        6.4  -513  -424  -245    25   355   732  1080  1349  1553  1707
        6.5  -538  -480  -339   -70   288   635   924  1147  1330  1493
        6.6  -550  -511  -410  -201   125   459   724   930  1106  1286
        6.7  -558  -530  -458  -304   -42   257   510   713   897  1097
        6.8  -565  -545  -495  -381  -180    69   302   507   705   934
        6.9  -569  -554  -518  -436  -286   -81   134   332   554   802
        7.0  -570  -557  -529  -469  -356  -193    -3   209   446   694
        7.1  -573  -558  -530  -476  -384  -250   -76   129   351   589
        7.2  -578  -566  -536  -480  -393  -273  -122    60   248   481
        7.3  -585  -576  -552  -501  -417  -304  -174   -29   141   370
        7.4  -591  -585  -569  -531  -460  -360  -248  -125    40   267
        7.5  -598  -594  -583  -557  -504  -425  -327  -213   -52   168
        7.6  -607  -604  -596  -578  -541  -478  -395  -288  -136    71
        7.7  -617  -614  -609  -596  -569  -519  -452  -355  -215   -28
        7.8  -629  -627  -623  -614  -592  -554  -499  -419  -294  -136
    """,
    exact("0.70"): """
        5.8  -367  -258   -27   378   882  1348  1715  1994  2216  2418
        5.9  -379  -290  -108   223   691  1178  1577  1877  2116  2325
        6.0  -383  -302  -137   159   585  1054  1464  1784  2039  2255
        6.1  -374  -303  -152   118   507   956  1373  1712  1980  2187
        6.2  -352  -280  -146    92   449   882  1301  1643  1898  2080
        6.3  -365  -268  -120   104   432   838  1230  1544  1765  1915
        6.4  -415  -323  -146   109   431   796  1127  1383  1573  1718
        6.5  -441  -382  -236    29   367   695   968  1179  1354  1513
        6.6  -453  -414  -312   -99   213   522   768   962  1135  1316
        6.7  -461  -433  -362  -205    48   325   558   750   931  1133
        6.8  -467  -448  -398  -283   -90   141   357   552   747   974
        6.9  -470  -457  -421  -340  -195    -4   193   387   601   845
        7.0  -471  -460  -433  -373  -266  -115    66   270   493   742
        7.1  -474  -460  -433  -382  -297  -171    -3   190   400   638
        7.2  -480  -467  -438  -386  -308  -195   -50   116   302   533
        7.3  -486  -477  -454  -406  -329  -224  -105    30   199   420
        7.4  -492  -487  -471  -434  -367  -276  -177   -61   102   319
        7.5  -499  -495  -485  -460  -409  -336  -251  -144    10   226
        7.6  -508  -505  -498  -481  -444  -387  -315  -217   -73   127
        7.7  -517  -516  -511  -498  -471  -429  -370  -283  -153    26
        7.8  -529  -529  -525  -515  -495  -463  -418  -346  -234   -88
    """,
}
metals = exact("0.02")
"""The share of the mass in atoms heavier than helium, for which the tables were made.

The Sun has those atoms in these proportions, but fewer of them: it was born with 0.0188 in the
model of Bahcall and others (2001). Fewer of them let more light through.
"""

# The tables as numbers: log10 of the opacity, for each share of hydrogen.
_rows = {
    share: [
        [exact(x) / 1000 for x in line.split()[1:]] for line in text.split("\n") if line.strip()
    ]
    for share, text in _TABLES.items()
}

# The edges of the tables, in log10 T and log10 R.
_COOLEST, _HOTTEST, _THINNEST, _DENSEST = exact("5.8"), exact("7.8"), exact(-5), exact("-0.5")

# ln 10, to turn natural logarithms into those of base 10.
_TEN = middle(log(exact(10)))


def read(log_temperature, log_ratio, hydrogen):
    """Read log10 of the opacity in cm^2/g, and how it changes with both logarithms.

    `log_temperature` is log10 T, and `log_ratio` is log10 R, as in the tables. It reads on a
    straight line between four points, and on a curve through all three shares of hydrogen. Outside
    of the table the last line goes on. `opacity` refuses that, but a search for a star may pass
    through such gas on its way.
    """
    # Where the point falls: row i and column j, and how far past each it is.
    down, along = (log_temperature - _COOLEST) * 10, (log_ratio - _THINNEST) * 2
    i = min(max(int(getattr(down, "value", down)), 0), 19)
    j = min(max(int(getattr(along, "value", along)), 0), 8)
    down, along = down - i, along - j

    # The four corners around the point, each mixed over hydrogen. An exact share of hydrogen is
    # asked about again and again, so those are kept. One that is not exact has its own corners.
    if isinstance(hydrogen, Quantity) and hydrogen.ball is not None:
        a, b, c, d = _mixed(hydrogen, i, j)
    else:
        measured_ = isinstance(hydrogen, Quantity) and hydrogen.measured
        a, b, c, d = _corners(type(hydrogen), measured_, hydrogen, i, j)

    # Along the rows first, then down. Also the slopes per unit of log10.
    cool, hot = a + along * (b - a), c + along * (d - c)
    return (
        cool + down * (hot - cool),
        (hot - cool) * 10,
        ((b - a) * (1 - down) + (d - c) * down) * 2,
    )


def _mixed(hydrogen, i, j):
    """The four corners from row i and column j on, each mixed over the share of hydrogen."""
    # A parabola through the three shares of hydrogen: 0, 0.35, and 0.7.
    weights = (
        (hydrogen - exact("0.35")) * (hydrogen - exact("0.7")) / exact("0.245"),
        -hydrogen * (hydrogen - exact("0.7")) / exact("0.1225"),
        hydrogen * (hydrogen - exact("0.35")) / exact("0.245"),
    )
    return tuple(
        sum(w * table[row][column] for w, table in zip(weights, _rows.values(), strict=True))
        for row, column in ((i, j), (i, j + 1), (i + 1, j), (i + 1, j + 1))
    )


@_remembered(maxsize=4096)
def _corners(kind, measured, hydrogen, i, j, /):
    """`_mixed`, kept for an exact share of hydrogen.

    The kind of number, and whether it was measured, are part of what is asked, so that corners
    worked out from one never stand for those of another that is equal to it.
    """
    return _mixed(hydrogen, i, j)


def covers(density, temperature, hydrogen):
    """Whether the tables cover this gas: from 0.63 to 63 million kelvin, and not too dense or thin.

    The share of hydrogen goes up to 0.75, a little more than the last table has.
    """
    if not (density > 0 * density and temperature > 0 * temperature and hydrogen >= 0):
        return False
    log_t, log_r = _where(density, temperature)
    return (
        _COOLEST <= log_t <= _HOTTEST
        and _THINNEST <= log_r <= _DENSEST
        and hydrogen <= exact("0.75")
    )


def _where(density, temperature):
    """log10 T and log10 R of this gas, as the tables use them."""
    log_t = middle(log(temperature / quantity("1 K")) / _TEN)
    return log_t, middle(log(density / quantity("1 g/cm^3")) / _TEN) - 3 * (log_t - 6)


def opacity(density, temperature, hydrogen):
    """The area that stands in the way of light, for each mass of gas.

    It is an average over all colours that counts most where light gets through best (Rosseland).
    OPAL gives no error, so none is carried here.
    """
    if not covers(density, temperature, hydrogen):
        raise ChemError(f"the tables do not have this gas: they hold when {covers.__doc__}")
    found, _, _ = read(*_where(density, temperature), hydrogen)
    return exp(found * _TEN) * quantity("1 cm^2/g")


def free_electrons(hydrogen):
    """The opacity of a gas that has lost all of its electrons, if light only bounces off them.

    Hydrogen has an electron for each nucleon, and all other atoms about one for every two.
    """
    return _qed.thomson_area * (1 + hydrogen) / 2 / _constants.dalton


@theorem
def hot_thin_gas_stops_light_with_its_electrons_alone():
    """At 8 million kelvin, the thinnest gas in the table agrees with the area of electrons to 1%.

    The area comes from quantum electrodynamics and the table from OPAL.
    """
    # The hottest row, 10^6.9 K, and the thinnest column, where log10 R = -5.
    hot = quantity("7.9433e6 K")
    thin = quantity("1.0001e-5 g/cm^3") * (hot / quantity("1e6 K")) ** 3
    return all(
        abs(opacity(thin, hot, exact(x)) / free_electrons(exact(x)) - 1) < exact("0.01")
        for x in ("0", "0.35", "0.7")
    )


@theorem
def atoms_do_most_of_it_in_the_cooler_parts_of_the_sun():
    """In the middle of the Sun, free electrons do about a fifth. At 2.2 million kelvin, they do 1%.

    Nearly all the gas is hydrogen and helium, but the few heavier atoms keep some electrons. The
    second gas is close to that where the stirred layers of the Sun begin, with 2.18 million kelvin
    and 0.19 g/cm^3 (Bahcall and others, ApJ 555, 990, 2001).
    """
    # The middle of the Sun, and gas near where its stirred layers begin.
    centre = opacity(quantity("150 g/cm^3"), quantity("15.6e6 K"), exact("0.35"))
    edge = opacity(quantity("0.2 g/cm^3"), quantity("2.2e6 K"), exact("0.7"))
    return (
        exact("0.15") < free_electrons(exact("0.35")) / centre < exact("0.25")
        and edge > 50 * free_electrons(exact("0.7"))
        and edge > 5 * centre
    )


@theorem
def light_in_the_sun_gets_less_than_a_tenth_of_a_millimetre_far():
    """Then it bounces or is swallowed, in the middle of the Sun. The surface is 700,000 km away."""
    stops = opacity(quantity("150 g/cm^3"), quantity("15.6e6 K"), exact("0.35"))

    # On average light goes 1 / (opacity times density) before it is stopped.
    return quantity("0.01 mm") < 1 / (stops * quantity("150 g/cm^3")) < quantity("0.1 mm")


@theorem
def gas_outside_the_tables_is_refused():
    """Gas too cool, hot, thin, or dense, or with too much hydrogen, is refused.

    Gas as dense as water at 10 million kelvin is in the tables.
    """
    water = quantity("1 g/cm^3")
    return covers(water, quantity("1e7 K"), exact("0.7")) and not any(
        (
            covers(water, quantity("5e5 K"), exact("0.7")),
            covers(water, quantity("1e8 K"), exact("0.7")),
            covers(water / 10**6, quantity("1e7 K"), exact("0.7")),
            covers(water * 10**4, quantity("1e7 K"), exact("0.7")),
            covers(water, quantity("1e7 K"), exact("0.8")),
        )
    )
