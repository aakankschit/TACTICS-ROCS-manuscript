"""Single source of truth for the TACTICS Paper 1 benchmark configuration.

Every runner in this directory imports library metadata, method definitions,
budget computation, and resource estimation from here. Adding a new library
or method requires editing exactly one file (this one).

Naming convention
-----------------
For each library, the score-file stem (`lib_id`), the reagent-directory name
(`folder_name`), and the file/SMARTS-lookup prefix (`name_key`) are related by:

    folder_name = SCORE_TO_REAGENT_FOLDER.get(lib_id, lib_id)
    name_key    = folder_name if lib_id.endswith("_hybrid") else lib_id

    # Reagent files at:  data/reagents/{folder_name}/{name_key}_reagent_*.smi
    # SMARTS key in reactions.csv: name_key

Hybrid docking libraries (suffix `_hybrid`) reuse the base library's reagent
files and SMARTS, so they use `folder_name`. Hyphenated names like
`amide-suzuki` use `lib_id` (the hyphen is preserved in file and CSV keys).

This convention is enforced at every resolution site via `resolve_library()`.
Do not add ad-hoc fallbacks elsewhere.
"""
from __future__ import annotations

import math
import os
from dataclasses import dataclass
from pathlib import Path

from TACTICS.thompson_sampling.strategies.config import (
    GreedyConfig,
    RouletteWheelConfig,
    TopTwoConfig,
)
from TACTICS.thompson_sampling.warmup.config import (
    BalancedWarmupConfig,
    EnhancedWarmupConfig,
)


# =============================================================================
# Library metadata
# =============================================================================

@dataclass(frozen=True)
class LibrarySpec:
    """Per-library configuration declared in one place.

    Fields:
        lib_id:        Score-file stem (e.g. "adenine_hybrid", "amide-suzuki").
        folder_name:   Reagent directory name. Defaults to lib_id; differs only
                       for libraries that reuse another library's reagents
                       (hybrids) or whose folder uses a different separator.
        is_minimize:   True for docking (lower score = better), False for ROCS.
        cpu_sec_2pct:  Historical CPU-seconds for a full 5-method × 20-rep run
                       at 2% budget. Used by `estimate_resources()`. Halves
                       approximately with `fraction` (warmup-floor caveat).
    """
    lib_id: str
    folder_name: str
    is_minimize: bool
    cpu_sec_2pct: int

    @property
    def name_key(self) -> str:
        """File prefix and reactions.csv lookup key.

        See module docstring for the rule.
        """
        return self.folder_name if self.lib_id.endswith("_hybrid") else self.lib_id


# Authoritative library list. To add a library, append one line here.
LIBRARIES: tuple[LibrarySpec, ...] = (
    # ── 2-component ROCS (1000×1000, 109 queries) ─────────────────────────────
    LibrarySpec("rxn101",   "rxn101",   False, 287_285),
    LibrarySpec("rxn102a",  "rxn102a",  False, 289_704),
    LibrarySpec("rxn108b",  "rxn108b",  False, 289_068),
    LibrarySpec("rxn111b",  "rxn111b",  False, 288_708),
    LibrarySpec("rxn114b",  "rxn114b",  False, 288_804),
    LibrarySpec("rxn203",   "rxn203",   False, 288_144),
    LibrarySpec("rxn205",   "rxn205",   False, 288_065),
    LibrarySpec("rxn206",   "rxn206",   False, 288_550),
    LibrarySpec("rxn207",   "rxn207",   False, 286_468),
    LibrarySpec("rxn208",   "rxn208",   False, 289_605),

    # ── 3-component ROCS (100³, 109 queries) ─────────────────────────────────
    LibrarySpec("amide-suzuki",               "amide_suzuki", False, 139_860),
    LibrarySpec("betti",                      "betti",        False, 143_755),
    LibrarySpec("dobener",                    "dobener",      False, 140_972),
    LibrarySpec("groebke-blackburn-bienayme", "groebke",      False, 144_034),
    LibrarySpec("mannich",                    "mannich",      False, 142_331),
    LibrarySpec("niementowski",               "niementowski", False, 143_560),
    LibrarySpec("orru",                       "orru",         False, 138_591),
    LibrarySpec("passerini",                  "passerini",    False, 140_715),
    LibrarySpec("petasis",                    "petasis",      False, 139_270),
    LibrarySpec("poparov",                    "poparov",      False, 140_584),

    # ── Docking (1 query each) ───────────────────────────────────────────────
    # FRED 4EIY adenine / 2ZFF thrombin / 2ZDT JNK3 amide+quinazoline.
    LibrarySpec("adenine",     "adenine",     True,   7_800),
    LibrarySpec("thrombin",    "thrombin",    True,   3_400),
    LibrarySpec("amide",       "amide",       True,  95_000),
    LibrarySpec("quinazoline", "quinazoline", True,  80_000),

    # HYBRID variants — same reagents and SMARTS as their FRED counterparts,
    # different docking receptors. `folder_name` points at the base library.
    LibrarySpec("adenine_hybrid",     "adenine",     True,   7_800),
    LibrarySpec("thrombin_hybrid",    "thrombin",    True,   3_400),
    LibrarySpec("amide_hybrid",       "amide",       True,  95_000),
    LibrarySpec("quinazoline_hybrid", "quinazoline", True,  80_000),
)

# Lookup by lib_id (callers should prefer LIBRARIES_BY_ID over scanning).
LIBRARIES_BY_ID: dict[str, LibrarySpec] = {lib.lib_id: lib for lib in LIBRARIES}


def get_library(lib_id: str) -> LibrarySpec:
    """Get a LibrarySpec by lib_id. Raises KeyError if unknown."""
    try:
        return LIBRARIES_BY_ID[lib_id]
    except KeyError:
        known = ", ".join(sorted(LIBRARIES_BY_ID))
        raise KeyError(f"Unknown library {lib_id!r}. Known: {known}") from None


# =============================================================================
# Library resolution (file paths, SMARTS)
# =============================================================================

@dataclass(frozen=True)
class ResolvedLibrary:
    """Concrete file paths and per-component reagent counts for one library."""
    spec: LibrarySpec
    score_path: Path
    reagent_dir: Path
    reagent_files: tuple[Path, ...]
    reagent_counts: tuple[int, ...]
    smarts: str

    @property
    def n_components(self) -> int:
        return len(self.reagent_files)

    @property
    def num_products(self) -> int:
        n = 1
        for c in self.reagent_counts:
            n *= c
        return n


def resolve_library(
    lib_id: str, scores_dir: Path, reagents_dir: Path, reaction_smarts: dict[str, str]
) -> ResolvedLibrary:
    """Resolve all per-library paths and counts.

    Centralises the name_key rule (see module docstring) so no other module
    has to re-derive it. Raises FileNotFoundError if any expected artefact is
    missing.
    """
    spec = get_library(lib_id)
    name_key = spec.name_key

    score_path = scores_dir / f"{spec.lib_id}.parquet"
    if not score_path.exists():
        raise FileNotFoundError(
            f"Score file missing for {lib_id!r}: {score_path}"
        )

    reagent_dir = reagents_dir / spec.folder_name
    if not reagent_dir.exists():
        raise FileNotFoundError(
            f"Reagent dir missing for {lib_id!r}: {reagent_dir}"
        )

    reagent_files = tuple(
        sorted(reagent_dir.glob(f"{name_key}_reagent_*.smi"))
    )
    if not reagent_files:
        raise FileNotFoundError(
            f"No reagent files found for {lib_id!r}: "
            f"expected {reagent_dir}/{name_key}_reagent_*.smi"
        )

    reagent_counts = tuple(
        sum(1 for _ in open(f)) for f in reagent_files
    )

    smarts = reaction_smarts.get(name_key, "")
    if not smarts:
        raise KeyError(
            f"No SMARTS for {lib_id!r}: expected key {name_key!r} in reactions.csv"
        )

    return ResolvedLibrary(
        spec=spec,
        score_path=score_path,
        reagent_dir=reagent_dir,
        reagent_files=reagent_files,
        reagent_counts=reagent_counts,
        smarts=smarts,
    )


def discover_libraries(scores_dir: Path, reagents_dir: Path) -> list[str]:
    """Return lib_ids that have both a score parquet and a reagent dir.

    Used by runners to filter LIBRARIES against what's actually on disk
    (useful when the reader has only downloaded a subset of scores).
    """
    out = []
    for spec in LIBRARIES:
        if not (scores_dir / f"{spec.lib_id}.parquet").exists():
            continue
        if not (reagents_dir / spec.folder_name).is_dir():
            continue
        out.append(spec.lib_id)
    return out


def load_reaction_smarts(reactions_csv: Path) -> dict[str, str]:
    """Load reaction SMARTS from reactions.csv. Keys are `name_key` values."""
    smarts = {}
    lines = reactions_csv.read_text().strip().split("\n")
    for line in lines[1:]:  # skip header
        parts = line.split(",", 1)
        rxn_id = parts[0].strip()
        rxn_smarts = parts[1].strip().strip('"') if len(parts) > 1 else ""
        smarts[rxn_id] = rxn_smarts
    return smarts


# =============================================================================
# Method definitions
# =============================================================================

METHOD_LEGACY_TS    = "Legacy Standard-Greedy"
METHOD_LEGACY_RWS   = "Legacy Enhanced-RWS"
METHOD_TACTICS_GREEDY = "TACTICS Balanced-Greedy"
METHOD_TACTICS_RWS  = "TACTICS Enhanced-RWS (GMIC)"
METHOD_TACTICS_TTTS = "TACTICS Enhanced-TT-TS (GMIC)"

ALL_METHODS = (
    METHOD_LEGACY_TS, METHOD_LEGACY_RWS, METHOD_TACTICS_GREEDY,
    METHOD_TACTICS_RWS, METHOD_TACTICS_TTTS,
)

# Per-method fraction of total library CPU cost (measured from full benchmark).
# RWS dominates on 2-comp (~95 sec/trial vs ~15 for TT-TS). Used by
# `estimate_resources()` to scale the per-library CPU cost when not all methods
# are being run.
METHOD_COST_FRACTION: dict[str, float] = {
    METHOD_LEGACY_TS:      0.08,
    METHOD_LEGACY_RWS:     0.03,
    METHOD_TACTICS_GREEDY: 0.10,
    METHOD_TACTICS_RWS:    0.48,
    METHOD_TACTICS_TTTS:   0.18,
    # Remaining ~0.13 is overhead / rounding.
}


def build_methods(mode: str = "maximize", batch_size: int = 100) -> dict[str, dict]:
    """Build the 5 benchmark methods.

    Args:
        mode: "maximize" for ROCS similarity, "minimize" for docking.
        batch_size: Batch size for TACTICS methods. Legacy methods are always 1.

    Returns:
        Dict {method_name -> config dict with keys
            type, strategy, use_boltzmann, batch_size, warmup_config}.
    """
    return {
        METHOD_LEGACY_TS: {
            "type": "legacy_ts",
            "strategy": GreedyConfig(mode=mode),
            "use_boltzmann": False,
            "batch_size": 1,
            "warmup_config": None,
        },
        METHOD_LEGACY_RWS: {
            "type": "legacy_rws",
            "strategy": GreedyConfig(mode=mode),
            "use_boltzmann": False,
            "batch_size": 1,
            "warmup_config": None,
        },
        METHOD_TACTICS_GREEDY: {
            "type": "modern",
            "strategy": GreedyConfig(mode=mode),
            "use_boltzmann": False,
            "batch_size": 1,
            "warmup_config": BalancedWarmupConfig(observations_per_reagent=5),
        },
        METHOD_TACTICS_RWS: {
            "type": "modern",
            "strategy": RouletteWheelConfig(
                mode=mode,
                alpha=0.1,
                beta=0.05,
                divergence_threshold=0.1,
                cats_ema_decay=0.1,
            ),
            "use_boltzmann": True,
            "batch_size": batch_size,
            "warmup_config": EnhancedWarmupConfig(),
        },
        METHOD_TACTICS_TTTS: {
            "type": "modern",
            "strategy": TopTwoConfig(
                mode=mode,
                beta=0.5,
                heated_scale=1.5,
                cooled_scale=0.75,
            ),
            "use_boltzmann": True,
            "batch_size": batch_size,
            "warmup_config": EnhancedWarmupConfig(),
        },
    }


def filter_methods(methods: dict[str, dict], filter_str: str | None) -> dict[str, dict]:
    """Filter methods by comma-separated substring match (e.g. 'TT-TS,RWS')."""
    if not filter_str:
        return methods
    needles = [n.strip() for n in filter_str.split(",") if n.strip()]
    return {
        name: cfg for name, cfg in methods.items()
        if any(n in name for n in needles)
    }


# =============================================================================
# Budget computation
# =============================================================================

def compute_budget(
    reagent_counts: tuple[int, ...] | list[int],
    num_products: int,
    fraction: float = 0.02,
) -> int:
    """Compute evaluation budget: `fraction` of library with warmup floor.

    The warmup floor (`max(reagent_counts) * 5` + minimum 10K search evals) is
    always enforced. For small libraries where the floor dominates, reducing
    `fraction` has no effect on the returned budget.
    """
    warmup_cost = max(reagent_counts) * 5
    min_search = 100 * 100  # minimum 10,000 search evaluations
    frac_budget = int(fraction * num_products)
    return max(frac_budget, warmup_cost + min_search)


# =============================================================================
# Resource estimation (for sizing single-node runs)
# =============================================================================

@dataclass
class ResourceEstimate:
    total_cpu_sec: int
    n_trials: int
    per_library: dict[str, dict]
    wall_hours_at_cores: dict[int, float]


def estimate_resources(
    libraries: list[str],
    methods: dict[str, dict],
    replicates: int = 20,
    queries_per_lib: int = 0,
    budget_fraction: float = 0.02,
    cores_to_estimate: tuple[int, ...] = (16, 32, 48),
) -> ResourceEstimate:
    """Estimate CPU-seconds and single-node wall time for a benchmark run."""
    method_names = set(methods.keys())
    method_frac = sum(METHOD_COST_FRACTION.get(m, 0.10) for m in method_names)
    all_frac = sum(METHOD_COST_FRACTION.values())
    scale = method_frac / all_frac if all_frac > 0 else 1.0

    rep_scale = replicates / 20.0

    total_cpu_sec = 0.0
    n_trials = 0
    per_library = {}

    for lib_id in libraries:
        spec = get_library(lib_id)
        base_cost = spec.cpu_sec_2pct
        is_docking = spec.is_minimize
        n_queries = 1 if is_docking else (queries_per_lib or 109)
        query_scale = (
            queries_per_lib / 109.0
            if (not is_docking and queries_per_lib > 0) else 1.0
        )
        # Budget scaling: 0.6 floor accounts for warmup-floor-bound libraries
        # whose runtime doesn't shrink linearly with `fraction`.
        budget_scale = max(0.6, budget_fraction / 0.02)
        lib_cost = base_cost * scale * rep_scale * query_scale * budget_scale
        lib_trials = n_queries * len(methods) * replicates
        per_library[lib_id] = {
            "cpu_sec": round(lib_cost),
            "n_trials": lib_trials,
            "n_queries": n_queries,
            "type": "docking" if is_docking else "rocs",
        }
        total_cpu_sec += lib_cost
        n_trials += lib_trials

    wall_hours_at_cores = {
        c: round(total_cpu_sec / (c * 3600), 1) for c in cores_to_estimate
    }

    return ResourceEstimate(
        total_cpu_sec=round(total_cpu_sec),
        n_trials=n_trials,
        per_library=per_library,
        wall_hours_at_cores=wall_hours_at_cores,
    )


# =============================================================================
# Data directory resolution
# =============================================================================

# Default layout assumes the runner is invoked from inside `code/`:
#   ../data/scores/{lib_id}.parquet
#   ../data/reagents/{folder_name}/{name_key}_reagent_*.smi
#   ../data/reactions.csv
DEFAULT_DATA_DIR = Path(__file__).resolve().parent.parent / "data"


def resolve_data_dirs(data_dir: Path | None = None) -> tuple[Path, Path, Path]:
    """Return (scores_dir, reagents_dir, reactions_csv).

    Reader may override the base directory via the TACTICS_DATA_DIR env var
    or by passing `data_dir` explicitly.
    """
    if data_dir is None:
        env = os.environ.get("TACTICS_DATA_DIR")
        data_dir = Path(env) if env else DEFAULT_DATA_DIR
    data_dir = Path(data_dir)
    return (
        data_dir / "scores",
        data_dir / "reagents",
        data_dir / "reactions.csv",
    )
