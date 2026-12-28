"""Every particle made of quarks that is well established: 305 of them.

Masses and widths are from the Particle Data Group's table of 2025, at
https://pdg.lbl.gov/2025/mcdata/mass_width_2025.txt. Where the two sides of an error differ, the
larger is used. Antiparticles are not listed, because `particles.antiparticle` makes them.

Each particle has a standard number, and its last four digits say what it is made of. From the
left they are the quarks, where 1 to 5 stand for down, up, strange, charm, and bottom, and then
twice the spin plus one. A meson has two quarks, so its first digit is 0.
"""

use("sources")

_particles = use("particles")
_constants = use("constants")
_counting = use("counting")

# The digit that stands for each quark. The top
# quark decays before it can join any hadron.
_QUARKS = {
    1: _particles.down,
    2: _particles.up,
    3: _particles.strange,
    4: _particles.charm,
    5: _particles.bottom,
}

# How the table writes a charge, in units of the elementary charge.
_CHARGES = {"-": -1, "0": 0, "+": 1, "++": 2}


def contents(number):
    """The quarks in a particle, from its standard number.

    In a meson the heavier quark comes first. It is the antiparticle if it is of the kind with
    charge -1/3. A neutral meson of one kind of quark may be a mixture of several such pairs,
    and then the number names one of them, which gives the right charge all the same.
    """
    _counting.no_truth_values(number=number)
    # The thousands, hundreds, and tens digits:
    # three quarks, or a zero and two for a meson.
    first, second, third = (number // 10**k % 10 for k in (3, 2, 1))
    if number in (130, 310):
        second, third = 3, 1  # The two mixtures of a neutral kaon have numbers of their own.

    # A baryon is three quarks. A meson is a quark and an antiquark.
    if first:
        return tuple(_QUARKS[k] for k in (first, second, third))
    heavy, light = _QUARKS[second], _QUARKS[third]
    if second % 2:
        return light, _particles.antiparticle(heavy)
    return heavy, _particles.antiparticle(light)


def _read(row):
    """The particle that one row of the table
    describes, with its quarks worked out.
    """
    number, name, charge_, mass_, width = row.split()
    number = int(number)
    quarks = contents(number)
    known = {
        "number": number,
        "mass": measured(f"{mass_} MeV", "pdg-2025") / _constants.speed_of_light**2,
        "charge": _CHARGES[charge_],
        # The last digit is twice the spin plus one.
        # The neutral kaons, 130 and 310, end in 0.
        "spin": exact(max(number % 10, 1) - 1) / 2,
        "quarks": quarks,
        "baryon_number": 1 if len(quarks) == 3 else 0,
    }
    if width != "-":
        known["width"] = measured(f"{width} MeV", "pdg-2025")
    return thing(f"{name} {charge_}", **known)


# The number, name, charge, mass in MeV, and width in MeV if it is known.
_ROWS = """
211 pi + 139.57039(18) 2.5284(5)e-14
111 pi 0 134.9768(5) 7.81(12)e-6
221 eta 0 547.862(17) 1.31(5)e-3
9000221 f(0)(500) 0 600(200) 450(350)
113 rho(770) 0 775.26(23) 147.4(8)
213 rho(770) + 775.11(34) 149.1(8)
223 omega(782) 0 782.66(13) 8.68(13)
331 eta'(958) 0 957.78(6) 0.188(6)
9010221 f(0)(980) 0 990(20) 60(50)
9000111 a(0)(980) 0 980(20) 75(25)
9000211 a(0)(980) + 980(20) 75(25)
333 phi(1020) 0 1019.460(16) 4.249(13)
10223 h(1)(1170) 0 1166(6) 375(35)
10113 b(1)(1235) 0 1229.5(32) 142(9)
10213 b(1)(1235) + 1229.5(32) 142(9)
20113 a(1)(1260) 0 1230(40) 420(180)
20213 a(1)(1260) + 1230(40) 420(180)
225 f(2)(1270) 0 1275.4(8) 186.6(28)
20223 f(1)(1285) 0 1281.8(5) 23.0(11)
100221 eta(1295) 0 1294(4) 55(5)
100111 pi(1300) 0 1300(100) 400(200)
100211 pi(1300) + 1300(100) 400(200)
115 a(2)(1320) 0 1318.2(6) 107(5)
215 a(2)(1320) + 1318.2(6) 107(5)
10221 f(0)(1370) 0 1350(150) 350(150)
9020221 eta(1405) 0 1408.7(20) 50.3(25)
10333 h(1)(1415) 0 1409(9) 78(11)
20333 f(1)(1420) 0 1428.4(15) 56.7(33)
100223 omega(1420) 0 1410(60) 290(190)
10111 a(0)(1450) 0 1439(34) 258(14)
10211 a(0)(1450) + 1439(34) 258(14)
100113 rho(1450) 0 1465(25) 400(60)
100213 rho(1450) + 1465(25) 400(60)
100331 eta(1475) 0 1476(4) 96(9)
9030221 f(0)(1500) 0 1522(25) 108(33)
335 f(2)'(1525) 0 1517.3(24) 72(7)
9010225 f(2)(1565) 0 1571(13) 133(23)
9010113 pi(1)(1600) 0 1645(40) 370(60)
9010213 pi(1)(1600) + 1645(40) 370(60)
9020113 a(1)(1640) 0 1655(16) 250(40)
9020213 a(1)(1640) + 1655(16) 250(40)
10225 eta(2)(1645) 0 1617(5) 181(11)
30223 omega(1650) 0 1670(30) 315(35)
227 omega(3)(1670) 0 1667(4) 168(10)
10115 pi(2)(1670) 0 1670.6(29) 258(9)
10215 pi(2)(1670) + 1670.6(29) 258(9)
100333 phi(1680) 0 1680(20) 150(50)
117 rho(3)(1690) 0 1688.8(21) 161(10)
217 rho(3)(1690) + 1688.8(21) 161(10)
30113 rho(1700) 0 1720(20) 250(100)
30213 rho(1700) + 1720(20) 250(100)
9000115 a(2)(1700) 0 1706(14) 380(60)
9000215 a(2)(1700) + 1706(14) 380(60)
10331 f(0)(1710) 0 1733(8) 150(12)
9010111 pi(1800) 0 1810(11) 215(8)
9010211 pi(1800) + 1810(11) 215(8)
337 phi(3)(1850) 0 1854(7) 87(28)
10335 eta(2)(1870) 0 1842(8) 225(14)
9050225 f(2)(1950) 0 1936(12) 464(24)
119 a(4)(1970) 0 1967(16) 324(18)
219 a(4)(1970) + 1967(16) 324(18)
9060225 f(2)(2010) 0 2010(80) 200(60)
9050221 f(0)(2020) 0 1982(50) 440(50)
229 f(4)(2050) 0 2018(11) 237(18)
9070225 f(2)(2150) 0 2157(12) 152(30)
9080225 f(2)(2300) 0 2297(28) 150(40)
9090225 f(2)(2340) 0 2346(21) 331(27)
321 K + 493.677(15) 5.317(9)e-14
311 K 0 497.611(13) -
310 K(S) 0 497.611(13) 7.3508(29)e-12
130 K(L) 0 497.611(13) 1.287(5)e-14
9000311 K(0)*(700) 0 838(11) 463(27)
9000321 K(0)*(700) + 838(11) 463(27)
313 K*(892) 0 895.55(20) 47.3(5)
323 K*(892) + 891.67(26) 51.4(8)
10313 K(1)(1270) 0 1253(7) 90(20)
10323 K(1)(1270) + 1253(7) 90(20)
20313 K(1)(1400) 0 1403(7) 174(13)
20323 K(1)(1400) + 1403(7) 174(13)
100313 K*(1410) 0 1414(15) 232(21)
100323 K*(1410) + 1414(15) 232(21)
10311 K(0)*(1430) 0 1430(50) 270(80)
10321 K(0)*(1430) + 1430(50) 270(80)
315 K(2)*(1430) 0 1432.4(13) 109(5)
325 K(2)*(1430) + 1427.3(15) 100.0(22)
9000313 K(1)(1650) 0 1650(50) 150(50)
9000323 K(1)(1650) + 1650(50) 150(50)
30313 K*(1680) 0 1718(18) 320(110)
30323 K*(1680) + 1718(18) 320(110)
10315 K(2)(1770) 0 1773(8) 186(14)
10325 K(2)(1770) + 1773(8) 186(14)
317 K(3)*(1780) 0 1779(8) 161(17)
327 K(3)*(1780) + 1779(8) 161(17)
20315 K(2)(1820) 0 1819(12) 264(34)
20325 K(2)(1820) + 1819(12) 264(34)
9020311 K(0)*(1950) 0 1957(14) 170(50)
9020321 K(0)*(1950) + 1957(14) 170(50)
9010315 K(2)*(1980) 0 1990(60) 348(50)
9010325 K(2)*(1980) + 1990(60) 348(50)
319 K(4)*(2045) 0 2048(9) 199(27)
329 K(4)*(2045) + 2048(9) 199(27)
411 D + 1869.66(5) 6.370(29)e-10
421 D 0 1864.84(5) 1.604(4)e-9
423 D*(2007) 0 2006.85(5) -
413 D*(2010) + 2010.26(5) 0.0834(18)
10421 D(0)*(2300) 0 2343(10) 229(16)
10411 D(0)*(2300) + 2343(10) 229(16)
10423 D(1)(2420) 0 2422.1(6) 31.3(19)
10413 D(1)(2420) + 2422.1(6) 31.3(19)
20423 D(1)(2430) 0 2412(9) 314(29)
425 D(2)*(2460) 0 2461.1(8) 47.3(8)
415 D(2)*(2460) + 2461.1(8) 47.3(8)
431 D(s) + 1968.35(7) 1.313(6)e-9
433 D(s)* + 2112.2(4) -
10431 D(s0)*(2317) + 2317.8(5) -
20433 D(s1)(2460) + 2459.5(6) -
10433 D(s1)(2536) + 2535.11(6) 0.92(5)
435 D(s2)*(2573) + 2569.1(8) 16.9(7)
521 B + 5279.41(7) 4.018(10)e-10
511 B 0 5279.72(8) 4.339(11)e-10
513 B* 0 5324.75(20) -
523 B* + 5324.75(20) -
515 B(2)*(5747) 0 5739.6(7) 24.2(17)
525 B(2)*(5747) + 5737.3(7) 20(5)
531 B(s) 0 5366.93(10) 4.342(17)e-10
533 B(s)* 0 5415.4(14) -
535 B(s2)*(5840) 0 5839.88(12) 1.49(27)
541 B(c) + 6274.47(32) 1.291(23)e-9
441 eta(c)(1S) 0 2984.1(4) 30.5(5)
443 J/psi(1S) 0 3096.900(6) 0.0926(17)
10441 chi(c0)(1P) 0 3414.71(30) 10.9(6)
20443 chi(c1)(1P) 0 3510.67(5) 0.84(4)
10443 h(c)(1P) 0 3525.37(14) 0.78(28)
445 chi(c2)(1P) 0 3556.17(7) 1.97(9)
100441 eta(c)(2S) 0 3637.8(6) 11.6(14)
100443 psi(2S) 0 3686.097(11) 0.293(9)
30443 psi(3770) 0 3773.7(7) 27.2(10)
100445 chi(c2)(3930) 0 3922.5(10) 35.2(22)
9000443 psi(4040) 0 4040(4) 85(12)
9010443 psi(4160) 0 4191(5) 69(10)
9020443 psi(4415) 0 4415(5) 110(13)
551 eta(b)(1S) 0 9398.7(20) 10(5)
553 Upsilon(1S) 0 9460.4(1) 0.0540(13)
10551 chi(b0)(1P) 0 9859.4(5) -
20553 chi(b1)(1P) 0 9892.8(4) -
10553 h(b)(1P) 0 9899.3(8) -
555 chi(b2)(1P) 0 9912.2(4) -
100553 Upsilon(2S) 0 10023.4(5) 0.0320(26)
20555 Upsilon(2)(1D) 0 10163.7(14) -
110551 chi(b0)(2P) 0 10232.5(6) -
120553 chi(b1)(2P) 0 10255.5(5) -
110553 h(b)(2P) 0 10259.8(12) -
100555 chi(b2)(2P) 0 10268.6(5) -
200553 Upsilon(3S) 0 10355.1(5) 0.0203(19)
220553 chi(b1)(3P) 0 10513.4(7) -
200555 chi(b2)(3P) 0 10524.0(8) -
300553 Upsilon(4S) 0 10579.4(12) 20.5(25)
9000553 Upsilon(10860) 0 10885.2(26) 37(4)
9010553 Upsilon(11020) 0 11000(4) 24(8)
2212 p + 938.27208816(29) -
2112 n 0 939.5654205(5) 7.493(4)e-25
12112 N(1440) 0 1440(30) 350(100)
12212 N(1440) + 1440(30) 350(100)
1214 N(1520) 0 1515(5) 110(10)
2124 N(1520) + 1515(5) 110(10)
22112 N(1535) 0 1530(15) 150(25)
22212 N(1535) + 1530(15) 150(25)
32112 N(1650) 0 1650(15) 125(25)
32212 N(1650) + 1650(15) 125(25)
2116 N(1675) 0 1675(10) 145(15)
2216 N(1675) + 1675(10) 145(15)
12116 N(1680) 0 1685(5) 120(10)
12216 N(1680) + 1685(5) 120(10)
21214 N(1700) 0 1720(80) 200(100)
22124 N(1700) + 1720(80) 200(100)
42112 N(1710) 0 1710(30) 140(60)
42212 N(1710) + 1710(30) 140(60)
31214 N(1720) 0 1720(40) 250(150)
32124 N(1720) + 1720(40) 250(150)
1218 N(2190) 0 2180(40) 400(100)
2128 N(2190) + 2180(40) 400(100)
1114 Delta(1232) - 1232(2) 117(3)
2114 Delta(1232) 0 1232(2) 117(3)
2214 Delta(1232) + 1232(2) 117(3)
2224 Delta(1232) ++ 1232(2) 117(3)
31114 Delta(1600) - 1570(70) 250(50)
32114 Delta(1600) 0 1570(70) 250(50)
32214 Delta(1600) + 1570(70) 250(50)
32224 Delta(1600) ++ 1570(70) 250(50)
1112 Delta(1620) - 1610(20) 130(20)
1212 Delta(1620) 0 1610(20) 130(20)
2122 Delta(1620) + 1610(20) 130(20)
2222 Delta(1620) ++ 1610(20) 130(20)
11114 Delta(1700) - 1710(20) 300(80)
12114 Delta(1700) 0 1710(20) 300(80)
12214 Delta(1700) + 1710(20) 300(80)
12224 Delta(1700) ++ 1710(20) 300(80)
11112 Delta(1900) - 1860(60) 250(70)
11212 Delta(1900) 0 1860(60) 250(70)
12122 Delta(1900) + 1860(60) 250(70)
12222 Delta(1900) ++ 1860(60) 250(70)
1116 Delta(1905) - 1880(30) 330(70)
1216 Delta(1905) 0 1880(30) 330(70)
2126 Delta(1905) + 1880(30) 330(70)
2226 Delta(1905) ++ 1880(30) 330(70)
21112 Delta(1910) - 1900(50) 300(100)
21212 Delta(1910) 0 1900(50) 300(100)
22122 Delta(1910) + 1900(50) 300(100)
22222 Delta(1910) ++ 1900(50) 300(100)
21114 Delta(1920) - 1920(50) 300(60)
22114 Delta(1920) 0 1920(50) 300(60)
22214 Delta(1920) + 1920(50) 300(60)
22224 Delta(1920) ++ 1920(50) 300(60)
11116 Delta(1930) - 1950(50) 300(100)
11216 Delta(1930) 0 1950(50) 300(100)
12126 Delta(1930) + 1950(50) 300(100)
12226 Delta(1930) ++ 1950(50) 300(100)
1118 Delta(1950) - 1930(20) 280(50)
2118 Delta(1950) 0 1930(20) 280(50)
2218 Delta(1950) + 1930(20) 280(50)
2228 Delta(1950) ++ 1930(20) 280(50)
3122 Lambda 0 1115.683(6) 2.515(10)e-12
13122 Lambda(1405) 0 1405.1(13) 50.5(20)
3124 Lambda(1520) 0 1519(1) 16(1)
23122 Lambda(1600) 0 1600(30) 200(50)
33122 Lambda(1670) 0 1674(4) 30(5)
13124 Lambda(1690) 0 1690(5) 70(10)
43122 Lambda(1800) 0 1800(50) 200(50)
53122 Lambda(1810) 0 1790(50) 110(60)
3126 Lambda(1820) 0 1820(5) 80(10)
13126 Lambda(1830) 0 1825(5) 90(30)
23124 Lambda(1890) 0 1890(20) 120(40)
3128 Lambda(2100) 0 2100(10) 200(100)
23126 Lambda(2110) 0 2090(40) 250(50)
3222 Sigma + 1189.37(7) 8.209(27)e-12
3212 Sigma 0 1192.642(24) 8.9(9)e-3
3112 Sigma - 1197.449(29) 4.450(32)e-12
3114 Sigma(1385) - 1387.2(5) 39.4(21)
3214 Sigma(1385) 0 1383.7(10) 36(5)
3224 Sigma(1385) + 1382.83(34) 36.2(7)
13112 Sigma(1660) - 1660(20) 200(100)
13212 Sigma(1660) 0 1660(20) 200(100)
13222 Sigma(1660) + 1660(20) 200(100)
13114 Sigma(1670) - 1675(10) 70(30)
13214 Sigma(1670) 0 1675(10) 70(30)
13224 Sigma(1670) + 1675(10) 70(30)
23112 Sigma(1750) - 1750(50) 150(50)
23212 Sigma(1750) 0 1750(50) 150(50)
23222 Sigma(1750) + 1750(50) 150(50)
3116 Sigma(1775) - 1775(5) 120(15)
3216 Sigma(1775) 0 1775(5) 120(15)
3226 Sigma(1775) + 1775(5) 120(15)
23114 Sigma(1910) - 1910(40) 220(80)
23214 Sigma(1910) 0 1910(40) 220(80)
23224 Sigma(1910) + 1910(40) 220(80)
13116 Sigma(1915) - 1915(20) 120(40)
13216 Sigma(1915) 0 1915(20) 120(40)
13226 Sigma(1915) + 1915(20) 120(40)
3118 Sigma(2030) - 2030(10) 180(30)
3218 Sigma(2030) 0 2030(10) 180(30)
3228 Sigma(2030) + 2030(10) 180(30)
3322 Xi 0 1314.86(20) 2.27(7)e-12
3312 Xi - 1321.71(7) 4.02(4)e-12
3314 Xi(1530) - 1535.0(6) 9.9(19)
3324 Xi(1530) 0 1531.80(32) 9.1(5)
203312 Xi(1690) - 1690(10) 20(15)
203322 Xi(1690) 0 1690(10) 20(15)
13314 Xi(1820) - 1823(5) 24(15)
13324 Xi(1820) 0 1823(5) 24(15)
103316 Xi(1950) - 1950(15) 60(20)
103326 Xi(1950) 0 1950(15) 60(20)
203316 Xi(2030) - 2025(5) 20(15)
203326 Xi(2030) 0 2025(5) 20(15)
3334 Omega - 1672.45(29) 8.02(10)e-12
203338 Omega(2250) - 2252(9) 55(18)
4122 Lambda(c) + 2286.46(14) 3.248(15)e-9
14122 Lambda(c)(2595) + 2592.25(28) 2.6(6)
104122 Lambda(c)(2625) + 2628.00(15) -
204126 Lambda(c)(2880) + 2881.63(24) 5.6(8)
4112 Sigma(c)(2455) 0 2453.75(14) 1.83(19)
4212 Sigma(c)(2455) + 2452.65(22) 2.3(4)
4222 Sigma(c)(2455) ++ 2453.97(14) 1.89(18)
4114 Sigma(c)(2520) 0 2518.48(21) 15.3(5)
4214 Sigma(c)(2520) + 2517.4(7) 17.2(40)
4224 Sigma(c)(2520) ++ 2518.41(22) 14.78(40)
4232 Xi(c) + 2467.71(23) 1.453(16)e-9
4132 Xi(c) 0 2470.44(28) 4.38(8)e-9
4322 Xi(c)' + 2578.2(5) -
4312 Xi(c)' 0 2578.7(5) -
4314 Xi(c)(2645) 0 2646.16(25) 2.35(22)
4324 Xi(c)(2645) + 2645.1(3) 2.14(19)
104314 Xi(c)(2790) 0 2793.9(5) 10.0(11)
104324 Xi(c)(2790) + 2791.9(5) 8.9(10)
104312 Xi(c)(2815) 0 2819.79(30) 2.54(25)
104322 Xi(c)(2815) + 2816.51(25) 2.43(26)
4332 Omega(c) 0 2695.3(4) 2.41(11)e-9
4334 Omega(c)(2770) 0 2766(1) -
5122 Lambda(b) 0 5619.57(16) 4.484(27)e-10
5112 Sigma(b) - 5815.64(27) 5.3(5)
5222 Sigma(b) + 5810.56(25) 5.0(5)
5114 Sigma(b)* - 5834.74(30) 10.4(8)
5224 Sigma(b)* + 5830.32(27) 9.4(5)
5132 Xi(b) - 5797.0(4) 4.17(6)e-10
5232 Xi(b) 0 5791.7(4) 4.46(10)e-10
5332 Omega(b) - 6045.8(8) 4.0(4)e-10
"""

# Each row by its number, and the particles read
# so far, so that each row is read only once.
_table = {int(row.split()[0]): row for row in _ROWS.split("\n") if row}
_found = {}


def hadron(number):
    """Look up a particle by its standard number, such as 2212 for the proton."""
    if number not in _table:
        raise ChemError(f"no particle numbered {number} is listed")
    if number not in _found:
        _found[number] = _read(_table[number])
    return _found[number]


def hadrons():
    """Every particle in the table."""
    return [hadron(number) for number in _table]


def lifetime(particle):
    """How long a particle lasts on average, from the spread of its energy."""
    return _constants.reduced_planck / particle.width


def _mass(number):
    """The mass of a listed particle, as a number of MeV."""
    return hadron(number).mass * _constants.speed_of_light**2 / quantity("1 MeV")


@theorem
def every_charge_is_the_sum_of_the_quarks():
    """All 305, from the pion to the bottom omega, without one exception."""
    every = hadrons()
    return len(every) == 305 and all(
        _particles.quarks_give_a_hadron_its_charge(x)
        and _particles.quarks_give_a_hadron_its_baryon_number(x)
        for x in every
    )


@theorem
def three_quarks_give_half_spins_and_two_give_whole_ones():
    """Every baryon has a spin of a half, three
    halves, or more; every meson a whole number.

    Each quark has spin one half, so three
    of them can never add up to a whole number.
    """
    return all((2 * x.spin) % 2 == x.baryon_number for x in hadrons())


@theorem
def the_table_agrees_with_the_particles_program():
    """It lists the same proton, neutron, and pion, and CODATA weighed the first two."""
    pairs = ((2212, _particles.proton), (2112, _particles.neutron), (211, _particles.charged_pion))
    return all(agrees(hadron(n).mass, x.mass) for n, x in pairs)


@theorem
def the_masses_of_the_light_baryons_are_linked():
    """Gell-Mann and Okubo: 2 (N + Xi) = 3 Lambda + Sigma, if only the strange quark is heavier.

    It holds to 0.6%, taking the average over each family of charges.
    """
    # The nucleon is the proton or neutron, and Xi is
    # the cascade; each is an average over charges.
    nucleon = (_mass(2212) + _mass(2112)) / 2
    cascade = (_mass(3322) + _mass(3312)) / 2
    sigma = (_mass(3222) + _mass(3212) + _mass(3112)) / 3
    return abs(2 * (nucleon + cascade) / (3 * _mass(3122) + sigma) - 1) < exact("0.007")


@theorem
def the_omega_was_foretold():
    """Each strange quark adds about the same mass, so three known steps gave the fourth.

    Gell-Mann predicted 1680 MeV in 1962. It was found at 1672 in 1964.
    """
    # Delta, Sigma, Xi, Omega: none, one, two, and
    # three strange quarks, all with spin 3/2.
    delta, sigma, cascade = _mass(2224), _mass(3224), _mass(3324)
    step = (cascade - delta) / 2
    return abs(sigma - delta - step) < 15 and abs(cascade + step - _mass(3334)) < 30


@theorem
def weak_decays_are_a_trillion_times_slower_than_strong_ones():
    """The rho falls apart in 4e-24 s, and the charged kaon lasts 1.2e-8 s."""
    rho, kaon = lifetime(hadron(113)), lifetime(hadron(321))
    return quantity("4e-24 s") < rho < quantity("5e-24 s") and kaon > exact("1e12") * rho


@theorem
def heavy_pairs_are_narrow_until_they_can_split():
    """The J/psi is too light to make two D mesons, so it lasts 800 times as long as the rho.

    Just above that limit, the psi(3770) is over 200 times as wide as the J/psi.
    """
    # Two neutral D mesons, each with one charm
    # quark, is the lightest way to split in two.
    pair = 2 * _mass(421)
    narrow, wide = hadron(443), hadron(30443)
    return _mass(443) < pair < _mass(30443) and wide.width > 200 * narrow.width


_FREEZE_OUT = (
    "Andronic, Braun-Munzinger and Stachel, Hadron production in central nucleus-nucleus "
    "collisions at chemical freeze-out, Nucl. Phys. A 772 (2006) 167, "
    "doi:10.1016/j.nuclphysa.2006.03.012, arXiv:nucl-th/0511071, section 2, equation (2)"
)


_FRACTION = type(exact(1))


def _net(particle, quark):
    """How many of this quark a hadron holds, less how many of its antiquark."""
    anti = _particles.antiparticle(quark).name
    return sum(q.name == quark.name for q in particle.quarks) - sum(
        q.name == anti for q in particle.quarks
    )


def _fugacities(*values):
    """Each fugacity e^(mu / T) is an exact number above zero."""
    _counting.no_truth_values(**{f"fugacity_{k}": v for k, v in enumerate(values)})
    return all(not isinstance(v, bool) and isinstance(v, int | _FRACTION) and v > 0 for v in values)


def thermal_fugacity(particle, baryon, isospin, strange, charm):
    """e^(mu_i / T) for a hadron at chemical freeze-out, mu_i = mu_b B + mu_I3 I3 + mu_S S + mu_C C.

    Give each chemical potential as its fugacity: baryon = e^(mu_b / T), strange = e^(mu_S / T),
    charm = e^(mu_C / T), and isospin = e^(mu_I3 / (2 T)), per half unit of I3, so that every
    power is whole. A strange quark has S = -1, an up quark I3 = 1/2 and a down quark -1/2.
    Bottom quarks are left out, as in the source.
    """
    if not _fugacities(baryon, isospin, strange, charm):
        raise ChemError("give each fugacity e^(mu / T) as an exact number above zero")
    twice_i3 = _net(particle, _particles.up) - _net(particle, _particles.down)
    return (
        _FRACTION(baryon) ** particle.baryon_number
        * _FRACTION(isospin) ** twice_i3
        * _FRACTION(strange) ** -_net(particle, _particles.strange)
        * _FRACTION(charm) ** _net(particle, _particles.charm)
    )


def _freezing_out(number, baryon, isospin, strange, charm):
    """The hadron is listed, and the four fugacities are exact numbers above zero."""
    return number in _table and _fugacities(baryon, isospin, strange, charm)


@law(when=_freezing_out, source=_FREEZE_OUT)
def antiparticles_freeze_out_by_the_square_of_the_fugacity(number, baryon, isospin, strange, charm):
    """An antihadron's thermal yield is its hadron's times e^(-2 mu_i / T).

    The hadron is listed, and the four fugacities are exact numbers above zero. In the grand
    canonical ensemble each species has the density n_i = g_i / (2 pi^2) times the integral of
    p^2 dp / (e^((E_i - mu_i) / T) ± 1). When e^((E - mu) / T) is large, the ± 1 drops and n_i
    is g_i e^(mu_i / T) times a factor fixed by the mass and T alone. An antihadron has the
    same mass and spin, so the same g and the same factor, and every charge reversed, so
    mu becomes -mu: the ratio of the two yields is e^(-2 mu_i / T). Refused: an unlisted
    number, or a fugacity that is zero or below.
    """
    particle = hadron(number)
    anti = _particles.antiparticle(particle)
    mine = thermal_fugacity(particle, baryon, isospin, strange, charm)
    theirs = thermal_fugacity(anti, baryon, isospin, strange, charm)
    weight = 2 * particle.spin + 1
    return (
        anti.mass is particle.mass
        and 2 * anti.spin + 1 == weight
        and (weight * theirs) / (weight * mine) == mine**-2
    )


@theorem
def at_a_baryon_fugacity_of_two_a_quarter_as_many_antiprotons_freeze_out():
    """With e^(mu_b / T) = 2 and no other potential, 1 antiproton is made for every 4 protons.

    The lambda (uds) also has strangeness -1, so with e^(mu_S / T) = 3 its fugacity is 2/3, and
    9 antilambdas are made for every 4 lambdas. A positive kaon (u and anti-s) carries no
    baryon number, but has I3 = 1/2 and S = 1.
    """
    proton, lam, kaon = hadron(2212), hadron(3122), hadron(321)
    return (
        antiparticles_freeze_out_by_the_square_of_the_fugacity(2212, 2, 1, 1, 1)
        and thermal_fugacity(proton, 2, 1, 1, 1) ** -2 == exact("1/4")
        and thermal_fugacity(lam, 2, 1, 3, 1) == exact("2/3")
        and antiparticles_freeze_out_by_the_square_of_the_fugacity(3122, 2, 1, 3, 1)
        and thermal_fugacity(kaon, 2, 5, 3, 7) == 15
        and not antiparticles_freeze_out_by_the_square_of_the_fugacity.applies(2212, 0, 1, 1, 1)
    )
