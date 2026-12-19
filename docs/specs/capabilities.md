---
description: What Totum's language gives a program, held to the names exported by the package.
---

# Capabilities

Totum programs can state claims about chemistry, physics, and other sciences with the names
listed in the language vocabulary. This page is a short map for projects that need to decide
whether their formalization can be expressed here. The vocabulary remains the complete reference.

The package exports every public language name through `totum.__all__`. Tests keep the names on
this page in that export list.

## What programs can express

Programs can describe molecules, reactions, sequences, and quantities with units. They can state
measured values with bounds, define laws and their ranges, compare formulas with simulations, and
build one program on another.

Programs can read typed CSV tables, carry source citations through quantity calculations, define
formal mass-action networks, and use Celsius points and pH or decibel readings.

The prover can show exact claims about unknown numbers. Its rules cover polynomial and rational
inequalities, cases, induction, integrals, exponentials and logarithms, waves, Taylor bounds, and
motions. The independent certificate checker rechecks written proofs using only the Python standard
library.

## What remains outside the language

The prover can show existence and uniqueness of a root between two ends for a function of one
variable, and can rule out closed orbits in planar motions. It has no general rule for roots in
several variables, stability, linear
algebra, probability, finite-state systems, partial differential equations, or geometry. The
library does not yet have dedicated layers for life science, Earth science, or statistics.

See [the language reference](language.md), [the values](values.md), and [the gaps audit](../research/gaps/README.md)
for the full vocabulary and detailed limits.

## Language names

These names are available to every program:

`abs_wave_integral`, `agrees`, `along_segment`, `amount`, `amplitude`, `angle`, `answers`, `anticlockwise`.

`arrival`, `arrow`, `asks`, `balance`, `balanced`, `bond`, `by_parts`, `change`.

`charge`, `clockwise`, `comes_back`, `conserved`, `cos`, `count`, `counted_geometric_sum`, `cross`.

`describe`, `det`, `digits`, `dna`, `dot`, `double`, `electron`, `encloses`.

`enclosure`, `ending`, `event`, `eventually`, `exact`, `exact_log`, `exp`, `for_each_n`.

`formula`, `geometric_sum`, `given`, `goes_by`, `goes_on`, `greatest`, `gronwall`, `happens`.

`hits`, `increases`, `integer`, `integral`, `ion`, `joined`, `kept`, `lasts`.

`law`, `least`, `lift_angle`, `log`, `main`, `mass`, `matrix`, `mean_value`.

`measured`, `mechanism`, `molecule`, `no_closed_orbit`, `norm_squared`, `phase`, `pi`, `pi_angle`, `power_series_tail`.

`protein`, `quantity`, `question`, `reaches`, `reaction`, `read_fasta`, `read_genotypes`, `read_inchi`.

`read_smiles`, `reasons`, `record`, `reduction`, `repeats`, `returns`, `ring`, `rising`, `root_between`.

`rna`, `rule`, `same_bonds`, `sample`, `says`, `settles`, `show`, `simulate`.

`sin`, `single`, `site`, `sorry`, `sqrt`, `stated`, `taylor_bound`, `tells`.

`theorem`, `thing`, `transpose`, `triple`, `turn`, `unknown`, `use`, `vector`.

`whole_turn`, `world`, `write_smiles`, `acetic_acid`, `acetone`, `acetylene`, `ammonia`, `aspirin`.

`benzene`, `bromine`, `butane`, `caffeine`, `carbon_dioxide`, `carbon_monoxide`, `carbonic_acid`, `chlorine`.

`ethane`, `ethanol`, `ethylene`, `fluorine`, `formaldehyde`, `glucose`, `hydrogen`, `hydrogen_chloride`.

`hydrogen_fluoride`, `hydrogen_peroxide`, `hydrogen_sulfide`, `iodine`, `isobutane`, `methane`, `methanol`, `nitric_acid`.

`nitric_oxide`, `nitrogen`, `nitrogen_dioxide`, `nitrous_oxide`, `oxygen`, `ozone`, `phosphoric_acid`, `propane`.

`sucrose`, `sulfur_dioxide`, `sulfur_trioxide`, `sulfuric_acid`, `urea`, `water`.

`celsius`, `decibels`, `fit`, `network`, `ph`, `read_csv_table`, `source`.

### Types and errors

`Algebraic`, `Amplitude`, `ChemError`, `Genotype`, `Genotypes`, `Law`, `Main`, `Matrix`,
`Mechanism`, `Mixture`, `Quantity`, `Question`, `Reaction`, `Record`, `Reduction`, `Rule`,
`Sequence`, `Species`, `Structure`, `Theorem`, `TheoremError`, `Thing`, `Unknown`, `Vector`,
`Verdict`, `World`.

`Column`, `LogReading`, `MeasurementContext`, `ReactionNetwork`, `Source`, `Table`, `TemperaturePoint`.

### Elements

`Ac`, `Ag`, `Al`, `Am`, `Ar`, `As`, `At`, `Au`, `B`, `Ba`, `Be`, `Bh`, `Bi`, `Bk`, `Br`, `C`,
`Ca`, `Cd`, `Ce`, `Cf`, `Cl`, `Cm`, `Cn`, `Co`, `Cr`, `Cs`, `Cu`, `Db`, `Ds`, `Dy`, `Er`, `Es`,
`Eu`, `F`, `Fe`, `Fl`, `Fm`, `Fr`, `Ga`, `Gd`, `Ge`, `H`, `He`, `Hf`, `Hg`, `Ho`, `Hs`, `I`, `In`,
`Ir`, `K`, `Kr`, `La`, `Li`, `Lr`, `Lu`, `Lv`, `Mc`, `Md`, `Mg`, `Mn`, `Mo`, `Mt`, `N`, `Na`,
`Nb`, `Nd`, `Ne`, `Nh`, `Ni`, `No`, `Np`, `O`, `Og`, `Os`, `P`, `Pa`, `Pb`, `Pd`, `Pm`, `Po`,
`Pr`, `Pt`, `Pu`, `Ra`, `Rb`, `Re`, `Rf`, `Rg`, `Rh`, `Rn`, `Ru`, `S`, `Sb`, `Sc`, `Se`, `Sg`,
`Si`, `Sm`, `Sn`, `Sr`, `Ta`, `Tb`, `Tc`, `Te`, `Th`, `Ti`, `Tl`, `Tm`, `Ts`, `U`, `V`, `W`, `Xe`,
`Y`, `Yb`, `Zn`, `Zr`.
