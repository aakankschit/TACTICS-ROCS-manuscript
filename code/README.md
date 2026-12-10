# Reproducing the ROCS benchmark

Start with the [repository quickstart](../README.md) for environment setup, one Orru query and the full four-method comparison. Run the documented commands from the repository root.

| Script | Purpose |
| --- | --- |
| `config.py` | Declares the 20 ROCS libraries, five available methods and evaluation budget |
| `run_benchmark.py` | Runs selected trials and writes search trajectories and a trial manifest |
| `run_posthoc.py` | Compares search trajectories to the exhaustive ranking and computes recovery statistics |
| `budget_sensitivity.py` | Compares the available budget runs |
| `manuscript_plots_ROCS.py` | Marimo notebook for exploring manuscript figures |
| `tests/test_library_resolution.py` | Checks configuration and resolves downloaded score tables against the reagent files |

`--queries-per-lib 1` selects the first query. `--replicates 1` runs each selected method once. For the full benchmark the defaults are all queries and 20 replicates. Use `--workers` to match the cores available on one machine and `--estimate` to inspect the planned trial count. Store each budget or independent experiment in its own output directory.

The paper also reports a 1–5% budget sweep. At low nominal fractions the warmup floor in `config.compute_budget` can set the actual evaluation count. See the Methods for how the budget is calculated.

Scores, run outputs and environment dependencies must be available before regenerating analyses. Historical plotting scripts cover several stages of manuscript development. The current Quarto figure references are in `sections/` and `SI.qmd`.
