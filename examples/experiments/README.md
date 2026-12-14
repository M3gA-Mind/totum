# Experiments

Each program here is a famous experiment. It compares a formula from `src/lib/` with a
measurement or with a step-by-step simulation, and says plainly where they agree and where
they do not. Numbers come from the published source, never from the formula worked backwards.

```sh
uv run totum examples/experiments/pendulum.chem.py   # one experiment
uv run totum examples/experiments                    # all of them
```

Each program starts from its `@main` function, which is called last, and only if every
claim in the file held. Look for the comment `# Prints:` just above `@main`: it shows exactly
what the program prints, so you can see the result without running anything. A test runs each
program and fails if that comment is out of date.

| Experiment | What it shows |
| --- | --- |
| [`bell_test.chem.py`](bell_test.chem.py) | A Bell test: entangled spins share more than any plan agreed in advance could explain. |
| [`blackbody_radiation.chem.py`](blackbody_radiation.chem.py) | The glow of hot things, and the puzzle that started quantum physics. |
| [`brownian_motion.chem.py`](brownian_motion.chem.py) | Counting molecules by watching specks of dust (Einstein, 1905, and Perrin, 1909). |
| [`burning_mercury.chem.py`](burning_mercury.chem.py) | Air is not an element, and nothing is lost when things burn (Lavoisier, 1789). |
| [`chicago_pile.chem.py`](chicago_pile.chem.py) | The first chain reaction that people started: 45 tons of uranium in a heap of graphite. |
| [`compton_scattering.chem.py`](compton_scattering.chem.py) | Light bounces off electrons like a ball (Compton, Phys. Rev. 21, 483, 1923). |
| [`double_slit.chem.py`](double_slit.chem.py) | The double slit, one electron at a time. |
| [`eclipse_of_1919.chem.py`](eclipse_of_1919.chem.py) | Starlight bends around the Sun: the eclipse that made Einstein famous. |
| [`electron_diffraction.chem.py`](electron_diffraction.chem.py) | Electrons bounce off a crystal like waves (Davisson and Germer, 1927). |
| [`falling_light.chem.py`](falling_light.chem.py) | Light that falls down a tower gains energy (Pound and Rebka, 1960). |
| [`first_exoplanet.chem.py`](first_exoplanet.chem.py) | The first planet found around a star like the Sun: 51 Pegasi b (Mayor and Queloz, 1995). |
| [`franck_hertz.chem.py`](franck_hertz.chem.py) | Atoms take energy in lumps, even from electrons (Franck and Hertz, 1914). |
| [`galaxies_that_flee.chem.py`](galaxies_that_flee.chem.py) | Galaxies that flee: the further away, the faster (Hubble, 1929). |
| [`glow_of_the_universe.chem.py`](glow_of_the_universe.chem.py) | The oldest light has the colours of a black body, as the COBE satellite found in 1990. |
| [`hidden_magnet.chem.py`](hidden_magnet.chem.py) | Electrons notice a magnet that they never touch (Tonomura and others, 1986). |
| [`hydrogen_spectrum.chem.py`](hydrogen_spectrum.chem.py) | The colours of glowing hydrogen, from the mass and charge of its electron. |
| [`mass_and_energy.chem.py`](mass_and_energy.chem.py) | E = mc^2, from the argument of Einstein and from three experiments. |
| [`michelson_morley.chem.py`](michelson_morley.chem.py) | The search for the wind of the ether, and the most famous nothing in physics. |
| [`muon_lifetime.chem.py`](muon_lifetime.chem.py) | Muons that should not reach the ground, but do, because moving clocks run slow. |
| [`oil_drop.chem.py`](oil_drop.chem.py) | The charge of the electron, from one drop of oil (Millikan, Phys. Rev. 2, 109, 1913). |
| [`orbit_of_mercury.chem.py`](orbit_of_mercury.chem.py) | The orbit of Mercury, whose last 43 arcseconds per century Newton could not explain. |
| [`pendulum.chem.py`](pendulum.chem.py) | A pendulum, moved step by step under gravity, against the formulas for its period. |
| [`photoelectric_effect.chem.py`](photoelectric_effect.chem.py) | The photoelectric effect: light frees electrons from metal, one photon at a time. |
| [`picture_of_a_black_hole.chem.py`](picture_of_a_black_hole.chem.py) | The first pictures of black holes: a ring of light around a shadow (2019 and 2022). |
| [`quantum_eraser.chem.py`](quantum_eraser.chem.py) | Stripes that a marked path removes, and that sorting the photons by their partners brings back. |
| [`radioactive_decay.chem.py`](radioactive_decay.chem.py) | Radioactive decay: every nucleus decides alone, and together they keep time. |
| [`rutherford_scattering.chem.py`](rutherford_scattering.chem.py) | Alpha particles fired at gold: how Rutherford found the nucleus. |
| [`star_around_our_black_hole.chem.py`](star_around_our_black_hole.chem.py) | A star that circles the black hole in the middle of our galaxy (2002 to 2020). |
| [`stern_gerlach.chem.py`](stern_gerlach.chem.py) | The Stern-Gerlach experiment: silver atoms in an uneven magnet take one of two paths. |
| [`teleportation.chem.py`](teleportation.chem.py) | The first teleportation: how light shakes, moved from one photon to another (Innsbruck, 1997). |
| [`three_photons.chem.py`](three_photons.chem.py) | Three photons that no plan can explain: surely if they are perfect, and in shares if real (2000). |
| [`trinity_test.chem.py`](trinity_test.chem.py) | The first atomic bomb, from one neutron to a ball of fire 260 metres wide. |
| [`tunnelling.chem.py`](tunnelling.chem.py) | Electrons crossing a gap that they do not have the energy to cross. |
| [`turning_nuclei.chem.py`](turning_nuclei.chem.py) | Nuclei turned over by a radio wave: the first magnetic resonance (Rabi and others, 1939). |
| [`two_photons_at_a_mirror.chem.py`](two_photons_at_a_mirror.chem.py) | Two photons meet at a half-silvered mirror, and leave together (Hong, Ou, and Mandel, 1987). |
| [`weighing_the_earth.chem.py`](weighing_the_earth.chem.py) | Weighing the Earth in a shed, with lead balls on a wire (Cavendish, 1798). |

An experiment only uses programs that the world map in
[`docs/specs/world.md`](../../docs/specs/world.md) lists as `defined`.
