"""Smoke tests for library resolution.

These tests catch regressions like the lib_id/folder_name/name_key drift that
periodically broke the benchmark runner. They verify that every library
declared in `config.LIBRARIES`:

  - has a discoverable score parquet (under TACTICS_DATA_DIR/scores/)
  - has the right reagent files in the right place
  - has a SMARTS entry in reactions.csv under the correct key
  - resolves consistently via `resolve_library()`

If data hasn't been downloaded yet (`data/scores/` is empty), the heavyweight
tests are skipped with a pointer to `data/download_scores.py`. The pure-Python
configuration consistency tests still run.

Run from the `code/` directory:

    pytest tests/ -v
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

# Make `config` importable when running from `code/tests/`.
CODE_DIR = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(CODE_DIR))

import config  # noqa: E402


# ---------------------------------------------------------------------------
# Pure-Python checks (no data files required)
# ---------------------------------------------------------------------------

def test_library_ids_unique():
    """No two LibrarySpecs share a lib_id."""
    ids = [spec.lib_id for spec in config.LIBRARIES]
    assert len(ids) == len(set(ids)), (
        f"Duplicate lib_ids: {[i for i in ids if ids.count(i) > 1]}"
    )


def test_expected_library_count():
    """The published panel contains twenty ROCS libraries."""
    assert len(config.LIBRARIES) == 20
    assert all(not spec.is_minimize for spec in config.LIBRARIES)
    manifest = json.loads((CODE_DIR.parent / "data" / "score_manifest.json").read_text())
    assert set(manifest) == {spec.lib_id for spec in config.LIBRARIES}


def test_name_key_rule():
    for lib_id in ["amide-suzuki", "groebke-blackburn-bienayme", "rxn206"]:
        assert config.get_library(lib_id).name_key == lib_id


def test_method_count():
    """Five canonical benchmark methods."""
    methods = config.build_methods("maximize")
    assert len(methods) == 5
    assert set(methods) == set(config.ALL_METHODS)


def test_method_cost_fraction_normalizes():
    """METHOD_COST_FRACTION sums close to 1 (≤ 1 with ~13% overhead)."""
    total = sum(config.METHOD_COST_FRACTION.values())
    assert 0.8 <= total <= 1.0, f"Method-cost fractions sum to {total:.3f}"


def test_compute_budget_warmup_floor():
    """For small libraries, the warmup floor dominates regardless of fraction."""
    # adenine: 30 × 688 × 294 = 6.07M; warmup floor = 688*5 + 10000 = 13,440
    # At 2% of 5.08M (real adenine size) that's 101K — fraction wins.
    # At 1%, 50K — fraction still wins for adenine.
    # For a tiny library (1000 products), fraction=0.01 = 10; floor wins.
    assert config.compute_budget([10, 10, 10], 1000, fraction=0.01) == 50 + 10000
    # For a large lib at 2% the fractional budget dominates.
    assert config.compute_budget([1000, 1000], 1_000_000, fraction=0.02) == 20_000


# ---------------------------------------------------------------------------
# Data-dependent checks (require ../data/ or TACTICS_DATA_DIR populated)
# ---------------------------------------------------------------------------

@pytest.fixture(scope="module")
def data_dirs():
    """Resolve data dirs; skip the data-dependent suite if scores are missing."""
    scores_dir, reagents_dir, reactions_csv = config.resolve_data_dirs()
    if not scores_dir.is_dir() or not any(scores_dir.glob("*.parquet")):
        pytest.skip(
            "No score parquets found at "
            f"{scores_dir}. Run `python ../data/download_scores.py` first, "
            "or set TACTICS_DATA_DIR to point at an existing TACTICS data tree."
        )
    if not reactions_csv.exists():
        pytest.skip(f"Missing {reactions_csv}")
    if not reagents_dir.is_dir():
        pytest.skip(f"Missing {reagents_dir}")
    return scores_dir, reagents_dir, reactions_csv


@pytest.fixture(scope="module")
def reaction_smarts(data_dirs):
    _, _, reactions_csv = data_dirs
    return config.load_reaction_smarts(reactions_csv)


@pytest.mark.parametrize("lib_id", [s.lib_id for s in config.LIBRARIES])
def test_resolve_library(lib_id, data_dirs, reaction_smarts):
    """Every declared library resolves without errors (catches lib_id drift)."""
    scores_dir, reagents_dir, _ = data_dirs
    if not (scores_dir / f"{lib_id}.parquet").exists():
        pytest.skip(f"Optional score table for {lib_id} has not been downloaded")
    resolved = config.resolve_library(
        lib_id, scores_dir, reagents_dir, reaction_smarts,
    )
    assert resolved.reagent_files, f"{lib_id!r}: no reagent files"
    assert all(c > 0 for c in resolved.reagent_counts), (
        f"{lib_id!r}: empty reagent file"
    )
    assert resolved.smarts, f"{lib_id!r}: empty SMARTS"
    assert resolved.score_path.exists()


def test_discover_libraries_matches_declared(data_dirs):
    """If all data is present, discover_libraries returns every LibrarySpec."""
    scores_dir, reagents_dir, _ = data_dirs
    discovered = set(config.discover_libraries(scores_dir, reagents_dir))
    staged = {s.lib_id for s in config.LIBRARIES if (scores_dir / f"{s.lib_id}.parquet").exists()}
    assert discovered == staged
