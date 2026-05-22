"""Worker function for full-results benchmarking.

Unlike _recovery_worker.py which computes recovery and returns summary stats,
this worker returns the raw search/warmup DataFrames, diagnostics, and posterior
landscapes so that post-hoc analysis can be performed in a notebook.

Defined in a separate module so ProcessPoolExecutor can pickle it.
"""

import logging
import tempfile
import time
from pathlib import Path

import polars as pl

from TACTICS.library_enumeration import ReactionConfig, ReactionDef, SynthesisPipeline
from TACTICS.thompson_sampling import ThompsonSampler, ThompsonSamplingConfig
from TACTICS.thompson_sampling.core.evaluator_config import LookupEvaluatorConfig
from TACTICS.thompson_sampling.legacy.evaluators import (
    LookupEvaluator as LegacyLookupEvaluator,
)
from TACTICS.thompson_sampling.legacy.rws_sampling import RWSSampler as LegacyRWS
from TACTICS.thompson_sampling.legacy.thompson_sampling import (
    ThompsonSampler as LegacyTS,
)
from TACTICS.thompson_sampling.warmup.config import (
    BalancedWarmupConfig,
    EnhancedWarmupConfig,
)


def _legacy_list_to_df(results: list, phase: str) -> pl.DataFrame:
    """Convert legacy [score, smiles, name] list to DataFrame."""
    if not results:
        return pl.DataFrame(
            schema={"score": pl.Float64, "Name": pl.Utf8, "phase": pl.Utf8}
        )
    return pl.DataFrame(
        {
            "score": [r[0] for r in results],
            "Name": [r[2] for r in results],
            "phase": [phase] * len(results),
        }
    )


def run_full_trial(
    library_id,
    query_id,
    method_name,
    method_type,
    strategy_config,
    replicate,
    n_components,
    entropy_imbalance,
    score_path,
    reagent_files,
    reaction_smarts_str,
    total_budget,
    reagent_counts,
    use_boltzmann=False,
    batch_size=1,
    warmup_config=None,
):
    """Execute one trial and return raw DataFrames.

    Returns a dict with:
        manifest: trial-level metadata (small, always present)
        search_df: pl.DataFrame with columns [score, Name, phase]
                   phase is "warmup" or "search"
        diagnostics_df: pl.DataFrame (empty for legacy/greedy methods)
        posteriors_df: pl.DataFrame (empty for legacy methods)
    """
    try:
        logging.disable(logging.INFO)
        t0 = time.monotonic()

        search_df = pl.DataFrame(
            schema={"score": pl.Float64, "Name": pl.Utf8, "phase": pl.Utf8}
        )
        diagnostics_df = pl.DataFrame()
        posteriors_df = pl.DataFrame()

        if method_type in ("legacy_ts", "legacy_rws"):
            evaluator = LegacyLookupEvaluator(
                {
                    "ref_filename": str(score_path),
                    "ref_colname": "Scores",
                    "compound_col": "Product_Code",
                }
            )

            legacy_mode = (
                getattr(strategy_config, "mode", "maximize")
                if strategy_config
                else "maximize"
            )

            if method_type == "legacy_ts":
                sampler = LegacyTS(mode=legacy_mode)
                sampler.set_evaluator(evaluator)
                sampler.read_reagents(reagent_files)
                sampler.set_reaction(reaction_smarts_str)
                sampler.set_hide_progress(True)

                warmup_results = sampler.warm_up(num_warmup_trials=5)
                warmup_df = _legacy_list_to_df(warmup_results, "warmup")

                ts_warmup_evals = sum(reagent_counts) * 5
                search_cycles = total_budget - ts_warmup_evals
                search_results = sampler.search(num_cycles=search_cycles)
                search_only_df = _legacy_list_to_df(search_results, "search")

                search_df = pl.concat([warmup_df, search_only_df])

            else:  # legacy_rws
                rws_scaling = -1 if legacy_mode == "minimize" else 1
                sampler = LegacyRWS(processes=1, scaling=rws_scaling)
                sampler.set_evaluator(evaluator)
                sampler.read_reagents(reagent_files)
                sampler.set_reaction(reaction_smarts_str)
                sampler.set_hide_progress(True)

                tmp = tempfile.NamedTemporaryFile(suffix=".csv", delete=False)
                tmp_path = tmp.name
                tmp.close()

                import math as _math

                _num_prods = _math.prod(reagent_counts)
                _pct = total_budget / _num_prods if _num_prods > 0 else 0.02

                try:
                    sampler.warm_up(num_warmup_trials=5, results_filename=tmp_path)

                    # Read warmup results from temp CSV (RWS warm_up returns int)
                    warmup_csv = Path(tmp_path)
                    if warmup_csv.exists() and warmup_csv.stat().st_size > 0:
                        warmup_raw = pl.read_csv(tmp_path)
                        # Legacy CSV columns: score, SMILES, Name (or similar)
                        name_col = (
                            "Name"
                            if "Name" in warmup_raw.columns
                            else warmup_raw.columns[-1]
                        )
                        score_col = (
                            "score"
                            if "score" in warmup_raw.columns
                            else warmup_raw.columns[0]
                        )
                        warmup_df = pl.DataFrame(
                            {
                                "score": warmup_raw[score_col].cast(pl.Float64),
                                "Name": warmup_raw[name_col].cast(pl.Utf8),
                                "phase": ["warmup"] * len(warmup_raw),
                            }
                        )
                    else:
                        warmup_df = pl.DataFrame(
                            schema={
                                "score": pl.Float64,
                                "Name": pl.Utf8,
                                "phase": pl.Utf8,
                            }
                        )

                    search_results = sampler.search(
                        percent_of_library=_pct,
                        stop=6000,
                        min_cpds_per_core=50,
                        results_filename=tmp_path,
                    )
                    search_only_df = _legacy_list_to_df(search_results, "search")
                    search_df = pl.concat([warmup_df, search_only_df])
                finally:
                    Path(tmp_path).unlink(missing_ok=True)

        else:
            # Modern method
            rxn_defs = [
                ReactionDef(reaction_smarts=reaction_smarts_str, step_index=0)
            ]
            rxn_config = ReactionConfig(
                reactions=rxn_defs, reagent_file_list=reagent_files
            )
            pipeline = SynthesisPipeline(rxn_config)

            if warmup_config is None:
                warmup_config = BalancedWarmupConfig(observations_per_reagent=5)

            if isinstance(warmup_config, EnhancedWarmupConfig):
                actual_warmup_evals = max(reagent_counts) * 5
            else:
                actual_warmup_evals = (
                    sum(reagent_counts) * warmup_config.observations_per_reagent
                )

            search_evals = total_budget - actual_warmup_evals
            n_cycles = search_evals // batch_size

            # Enable diagnostics for strategies that support CATS/GMIC tracking
            has_diagnostics = method_type == "modern" and hasattr(
                strategy_config, "alpha"
            )  # RWS has alpha; TT-TS has heated_scale
            # Actually enable for all modern methods — greedy gets minimal schema
            track_diag = True

            config = ThompsonSamplingConfig(
                synthesis_pipeline=pipeline,
                num_ts_iterations=n_cycles,
                num_warmup_trials=5,
                batch_size=batch_size,
                strategy_config=strategy_config,
                evaluator_config=LookupEvaluatorConfig(ref_filename=str(score_path)),
                warmup_config=warmup_config,
                use_boltzmann_weighting=use_boltzmann,
                hide_progress=True,
                track_diagnostics=track_diag,
            )
            sampler = ThompsonSampler.from_config(config)
            warmup_result = sampler.warm_up(
                num_warmup_trials=config.num_warmup_trials
            )
            search_result = sampler.search(num_cycles=config.num_ts_iterations)

            # Combine warmup + search with phase labels
            warmup_phase = warmup_result.select(["score", "Name"]).with_columns(
                pl.lit("warmup").alias("phase")
            )
            search_phase = search_result.select(["score", "Name"]).with_columns(
                pl.lit("search").alias("phase")
            )
            search_df = pl.concat([warmup_phase, search_phase])

            # Capture diagnostics and posteriors
            diagnostics_df = sampler.get_diagnostics()
            posteriors_df = sampler.get_posterior_landscape()

            sampler.close()

        elapsed = time.monotonic() - t0

        # Determine best score
        is_maximize = getattr(strategy_config, "mode", "maximize") in (
            "maximize",
            "maximize_boltzmann",
        )
        if len(search_df) > 0:
            best_score = float(
                search_df["score"].max() if is_maximize else search_df["score"].min()
            )
            n_evaluated = len(search_df)
        else:
            best_score = float("nan")
            n_evaluated = 0

        return {
            "manifest": {
                "library_id": library_id,
                "query_id": query_id,
                "method": method_name,
                "replicate": replicate,
                "n_evaluated": n_evaluated,
                "best_score": best_score,
                "n_components": n_components,
                "entropy_imbalance": entropy_imbalance,
                "elapsed_seconds": round(elapsed, 2),
            },
            "search_df": search_df,
            "diagnostics_df": diagnostics_df,
            "posteriors_df": posteriors_df,
        }

    except Exception as exc:
        import sys
        import traceback

        print(
            f"[WORKER ERROR] {library_id}/{query_id}/{method_name}/rep{replicate}: {exc}",
            file=sys.stderr,
        )
        traceback.print_exc(file=sys.stderr)
        return {
            "manifest": {
                "library_id": library_id,
                "query_id": query_id,
                "method": method_name,
                "replicate": replicate,
                "n_evaluated": 0,
                "best_score": float("nan"),
                "n_components": n_components,
                "entropy_imbalance": entropy_imbalance,
                "elapsed_seconds": 0.0,
            },
            "search_df": pl.DataFrame(
                schema={"score": pl.Float64, "Name": pl.Utf8, "phase": pl.Utf8}
            ),
            "diagnostics_df": pl.DataFrame(),
            "posteriors_df": pl.DataFrame(),
        }
