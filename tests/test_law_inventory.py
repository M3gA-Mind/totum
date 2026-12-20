"""List missing standings and direct calls that could be replaced by derivations."""

import ast
from collections.abc import Mapping
from pathlib import Path
from types import SimpleNamespace

from test_world import law_declarations

from totum import Law, library
from totum.checker import Result, check
from totum.library import LIBRARY


def _called_laws(
    body: ast.FunctionDef, names: Mapping[str, object], qualified: Mapping[int, str]
) -> list[str]:
    """Look only at literal calls, resolving the names against the checked program."""
    calls = set()
    for statement in body.body:
        for node in ast.walk(statement):
            if not isinstance(node, ast.Call):
                continue
            target = node.func
            if isinstance(target, ast.Name):
                value = names.get(target.id)
            elif isinstance(target, ast.Attribute) and isinstance(target.value, ast.Name):
                module = names.get(target.value.id)
                if type(module) is not SimpleNamespace:
                    continue
                value = vars(module).get(target.attr)
            else:
                continue
            if isinstance(value, Law) and id(value) in qualified:
                calls.add(qualified[id(value)])
    return sorted(calls)


def _inventory(
    programs: Mapping[Path, Result], roots: tuple[Path, ...] | None = None
) -> tuple[list[str], list[str]]:
    qualified = {
        id(law): f"{path.name.removesuffix('.totum.py')}.{law.name}"
        for path, result in programs.items()
        for law in result.laws
    }
    missing = []
    candidates = []
    for path in programs if roots is None else roots:
        result = programs[path]
        tree = ast.parse(path.read_text(encoding="utf-8"))
        functions = {node.name: node for node in tree.body if isinstance(node, ast.FunctionDef)}
        for law in result.laws:
            if law.standing is None:
                name = qualified[id(law)]
                missing.append(name)
                if law.name in functions:
                    for called in _called_laws(functions[law.name], result.names, qualified):
                        candidates.append(f"{name} calls {called}")
    return sorted(missing), sorted(candidates)


def test_inventory_distinguishes_direct_calls_from_other_unclassified_laws(tmp_path: Path) -> None:
    source = '''from totum import *

@law(source="A model")
def base(x):
    """A positive value."""
    return x > 0

@law
def direct(x):
    """The same condition, written with the first law."""
    return base(x)

@law
def separate(x):
    """A different condition."""
    return x == 1
'''
    file = tmp_path / "sample.totum.py"
    file.write_text(source)
    checked = check(source, str(file))
    assert not checked.problems
    assert _inventory({file: checked}) == (
        ["sample.direct", "sample.separate"],
        ["sample.direct calls sample.base"],
    )
    body = ast.parse("def other(x): return model.base(x)").body[0]
    assert isinstance(body, ast.FunctionDef)
    assert _called_laws(body, {"model": checked.public}, {id(checked.laws[0]): "sample.base"}) == [
        "sample.base"
    ]


def check_law_inventory(roots: tuple[Path, ...]) -> None:
    """Run with -s for the inventory. Only a proof can establish a dependency."""
    programs = {
        path: result for path, result in library._checked.items() if path.is_relative_to(LIBRARY)
    }
    missing, candidates = _inventory(programs, roots)
    print(f"\n{len(missing)} laws without standing", *missing, sep="\n  ")
    print(f"{len(candidates)} possible restatements", *candidates, sep="\n  ")
    assert len(missing) == len(set(missing))
    assert all(
        law.standing in (None, "core", "empirical", "derived")
        for program in programs.values()
        for law in program.laws
    )


UNREVIEWED_LAYERS: frozenset[str] = frozenset()
"""Library folders whose laws are still being given a standing (issue 351).

Every other folder must give each law `source=`, `fitted_on=` or `from_=`. Each change that
finishes a folder removes it here. The conventions are in `docs/specs/law-standing.md`.
"""

DEFERRED: dict[tuple[str, str], str] = {
    ("crystals", "crystallographic_restriction"): (
        "no verified source yet: Tong's solid state notes could not be fetched, and no "
        "open text found states the restriction"
    ),
    ("alloys", "miscibility_gap"): "no verified source yet",
    ("alloys", "on_the_ideal_lens"): "no verified source yet",
    ("angular_momentum", "whole_is_j_times_j_plus_one"): "no verified source yet",
    ("chaos", "full_map_exponent"): (
        "no verified source yet: the open papers found (Tsallis and Borges 2022, "
        "arXiv:2211.03261; Lyapunov exponent of the logistic map, arXiv:nlin/0003017) "
        "give ln 2 at r = 4 for almost every start, not for each cycle"
    ),
    ("cold_atoms", "degenerate_gas_condenses"): "no verified source yet",
    ("cold_atoms", "doppler_floor"): "no verified source yet",
    ("cold_atoms", "landau_criterion"): "no verified source yet",
    ("cold_atoms", "quantized_whirls"): "no verified source yet",
    ("cold_atoms", "trap_condensate_fraction"): "no verified source yet",
    ("decoherence", "coherence_dies_first"): "no verified source yet",
    ("dirac", "clifford_rule"): "no verified source yet",
    ("driven_atoms", "light_shift"): "no verified source yet",
    ("driven_atoms", "optical_bloch"): "no verified source yet",
    ("driven_atoms", "power_broadening"): "no verified source yet",
    ("driven_atoms", "steady_scattering"): "no verified source yet",
    ("guided_motion", "d_alembert"): "no verified source yet",
    ("guided_waves", "gaussian_beam"): "no verified source yet",
    ("guided_waves", "short_line_lc"): "no verified source yet",
    ("hamiltonian_motion", "patches_keep_their_area"): "no verified source yet",
    ("interfaces", "fabry_perot_transmission"): "no verified source yet",
    ("interfaces", "film_reflection"): "no verified source yet",
    ("interfaces", "quarter_wave_reflection"): "no verified source yet",
    ("invented_forces", "a_beat_grows_as_the_sideways_push_says"): (
        "no source exists: a result about an invented force, with no statement in the "
        "literature; it waits for a checked derivation"
    ),
    ("invented_forces", "a_mirror_leaves_no_rhythm"): (
        "no source exists: a result about an invented force; Dulac's rule is the only "
        "part from the literature, and no open text of it was read"
    ),
    ("ladder_states", "slopes_push"): "no verified source yet",
    ("lasers", "balance_with_heat"): "no verified source yet",
    ("least_action", "conserved"): "no verified source yet",
    ("least_time", "equal_times"): "no verified source yet",
    ("least_time", "fermat"): "no verified source yet",
    ("magnetic_circuits", "electromagnet_pull"): "no verified source yet",
    ("magnetic_circuits", "gapped_ring"): "no verified source yet",
    ("magnetic_circuits", "gapped_ring_floor"): "no verified source yet",
    ("magnetic_circuits", "inductance_from_reluctance"): "no verified source yet",
    ("many_particles", "swapped_signs"): "no verified source yet",
    ("mechanics", "oblique_collision"): "no verified source yet",
    ("near_diffraction", "circular_opening"): "no verified source yet",
    ("near_diffraction", "straight_edge"): "no verified source yet",
    ("open_systems", "times_fit"): "no verified source yet",
    ("optics", "prism_minimum_deviation"): "no verified source yet",
    ("orbital_closure", "harmonic_orbit_closes"): "no verified source yet",
    ("paired_excitations", "bogoliubov_keeps_commutators"): "no verified source yet",
    ("paired_excitations", "bogoliubov_sound"): "no verified source yet",
    ("paired_excitations", "bogoliubov_spectrum"): "no verified source yet",
    ("path_integrals", "phase_stands_still"): "no verified source yet",
    ("photocurrents", "stoletov"): "no verified source yet",
    ("polarization", "filters_only_take_away"): "no verified source yet",
    ("quantum_light", "could_be_a_wave"): "no verified source yet",
    ("radiating_charges", "synchrotron_critical_frequency"): "no verified source yet",
    ("resonance_poles", "shell_breit_wigner"): "no verified source yet",
    ("polymers", "freely_rotating_chain"): "no verified source yet",
    ("remembering_magnets", "bloch_wall_energy"): "no verified source yet",
    ("remembering_magnets", "bloch_wall_width"): "no verified source yet",
    ("rough_surfaces", "lambert_ball"): "no verified source yet",
    ("rough_surfaces", "lambert_total"): "no verified source yet",
    ("scattering", "born_shift"): "no verified source yet",
    ("scattering", "levinson_square_well"): "no verified source yet",
    ("scattering", "low_energy_area"): "no verified source yet",
    ("scattering", "mott"): "no verified source yet",
    ("self_polarizing_beams", "against_or_along"): "no verified source yet",
    ("self_polarizing_beams", "sokolov_ternov"): "no verified source yet",
    ("semiclassical", "quantum_virial"): "no verified source yet",
    ("spin", "half_angle"): "no verified source yet",
    ("spin", "quantum_limit"): "no verified source yet",
    ("time_evolution", "averages_change_by_commutators"): "no verified source yet",
    ("time_evolution", "dyson_remainder"): "no verified source yet",
    ("time_evolution", "stays_the_same"): "no verified source yet",
    ("trapped_condensates", "thomas_fermi_condensate"): "no verified source yet",
    ("turning_bodies", "clairaut"): "no verified source yet",
    ("turning_bodies", "foucault_turn"): "no verified source yet",
    ("variants", "carries"): (
        "counting an allele in a raw genotype file is bookkeeping, not a claim about "
        "nature; law-standing.md has no standing for it, so it waits here rather than "
        "take a source it does not need"
    ),
    ("waves", "deep_water"): "no verified source yet",
}
"""Laws that wait for something else, by program and name, and why no standing can be stated yet.

An entry is for a law that is neither derived nor sourced nor fitted, and whose proof waits on
the language or the prover. A law that only needs prover support to be derived keeps `source=`
and does not belong here. A law whose reason is "no verified source yet" is waiting for
a source that someone has read and checked, and goes on the list until then.
"""

STANDING_KEYWORDS = frozenset({"source", "fitted_on", "from_"})


def test_every_law_in_the_library_has_a_standing() -> None:
    """A law is core (`source=`), empirical (`fitted_on=`) or derived (`from_=`)."""
    bare: dict[str, list[str]] = {}
    waiting: set[tuple[str, str]] = set()
    for path, name, keywords in law_declarations():
        if keywords is not None and STANDING_KEYWORDS & keywords.keys():
            continue
        program = path.stem.removesuffix(".totum")
        if (program, name) in DEFERRED:
            waiting.add((program, name))
            continue
        bare.setdefault(path.parent.name, []).append(f"{path.name}:{name}")
    assert waiting == DEFERRED.keys(), "a deferred law now has a standing: take it off the list"
    refused = {folder: names for folder, names in bare.items() if folder not in UNREVIEWED_LAYERS}
    assert not refused, f"laws with no source=, fitted_on= or from_=: {refused}"
    finished = sorted(UNREVIEWED_LAYERS - bare.keys())
    assert not finished, (
        f"these folders are finished, so take them off UNREVIEWED_LAYERS: {finished}"
    )
