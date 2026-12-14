"""A simple, agent-friendly programming language to understand our world.

Specialized for chemistry, physics, and quantum mechanics.

Programs are `*.chem.py` files that start with `from chemlean import *`.

>>> from chemlean import *
>>> methane, oxygen = molecule(C + H * 4), molecule(O * 2)
>>> print(balance(methane + oxygen >> molecule(C + O * 2) + molecule(H * 2 + O)))
CH4 + 2 O2 -> CO2 + 2 H2O
"""

from chemlean import atoms, molecules
from chemlean.amplitudes import Amplitude, amplitude, phase
from chemlean.atoms import *
from chemlean.bonding import anticlockwise, bond, clockwise, double, ring, single, triple
from chemlean.chemistry import Mixture, Reaction, Species, Structure, electron
from chemlean.errors import ChemError, TheoremError
from chemlean.flows import encloses, enclosure
from chemlean.functions import cos, exp, log, pi, sin, sqrt
from chemlean.genotypes import Genotype, Genotypes, read_genotypes
from chemlean.inchi import read_inchi
from chemlean.intervals import along_segment, increases, mean_value, taylor_bound
from chemlean.joins import joined
from chemlean.language import (
    Law,
    Main,
    Theorem,
    Thing,
    amount,
    balance,
    balanced,
    charge,
    conserved,
    count,
    describe,
    exact,
    formula,
    ion,
    kept,
    law,
    main,
    mass,
    molecule,
    reaction,
    reasons,
    rising,
    same_bonds,
    sample,
    simulate,
    sorry,
    theorem,
    thing,
)
from chemlean.library import use
from chemlean.mechanisms import Mechanism, arrow, mechanism, site
from chemlean.molecules import *
from chemlean.orbits import arrival, reaches
from chemlean.prover import (
    Unknown,
    abs_wave_integral,
    angle,
    by_parts,
    change,
    event,
    exact_log,
    for_each_n,
    given,
    greatest,
    gronwall,
    happens,
    hits,
    integer,
    integral,
    lasts,
    least,
    lift_angle,
    pi_angle,
    repeats,
    settles,
    show,
    unknown,
    whole_turn,
)
from chemlean.questions import Question, Verdict, question
from chemlean.records import Record, record
from chemlean.reductions import Reduction, reduction
from chemlean.sequences import Sequence, dna, protein, read_fasta, rna
from chemlean.series import geometric_sum, power_series_tail
from chemlean.smiles import read_smiles, write_smiles
from chemlean.turns import Algebraic, turn
from chemlean.units import Quantity, agrees, digits, measured, quantity
from chemlean.vectors import (
    Matrix,
    Vector,
    cross,
    det,
    dot,
    matrix,
    norm_squared,
    transpose,
    vector,
)
from chemlean.worlds import Rule, World, rule, world

__all__ = [
    "Algebraic",
    "Amplitude",
    "ChemError",
    "Genotype",
    "Genotypes",
    "Law",
    "Main",
    "Matrix",
    "Mechanism",
    "Mixture",
    "Quantity",
    "Question",
    "Reaction",
    "Record",
    "Reduction",
    "Rule",
    "Sequence",
    "Species",
    "Structure",
    "Theorem",
    "TheoremError",
    "Thing",
    "Unknown",
    "Vector",
    "Verdict",
    "World",
    "abs_wave_integral",
    "agrees",
    "along_segment",
    "amount",
    "amplitude",
    "angle",
    "anticlockwise",
    "arrival",
    "arrow",
    "balance",
    "balanced",
    "bond",
    "by_parts",
    "change",
    "charge",
    "clockwise",
    "conserved",
    "cos",
    "count",
    "cross",
    "describe",
    "det",
    "digits",
    "dna",
    "dot",
    "double",
    "electron",
    "encloses",
    "enclosure",
    "event",
    "exact",
    "exact_log",
    "exp",
    "for_each_n",
    "formula",
    "geometric_sum",
    "given",
    "greatest",
    "gronwall",
    "happens",
    "hits",
    "increases",
    "integer",
    "integral",
    "ion",
    "joined",
    "kept",
    "lasts",
    "law",
    "least",
    "lift_angle",
    "log",
    "main",
    "mass",
    "matrix",
    "mean_value",
    "measured",
    "mechanism",
    "molecule",
    "norm_squared",
    "phase",
    "pi",
    "pi_angle",
    "power_series_tail",
    "protein",
    "quantity",
    "question",
    "reaches",
    "reaction",
    "read_fasta",
    "read_genotypes",
    "read_inchi",
    "read_smiles",
    "reasons",
    "record",
    "reduction",
    "repeats",
    "ring",
    "rising",
    "rna",
    "rule",
    "same_bonds",
    "sample",
    "settles",
    "show",
    "simulate",
    "sin",
    "single",
    "site",
    "sorry",
    "sqrt",
    "taylor_bound",
    "theorem",
    "thing",
    "transpose",
    "triple",
    "turn",
    "unknown",
    "use",
    "vector",
    "whole_turn",
    "world",
    "write_smiles",
]
__all__ += atoms.__all__
__all__ += molecules.__all__
