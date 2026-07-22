# Reproducibility code for TACTICS Paper 1

This directory contains everything needed to reproduce the benchmark, statistical
analysis, and figures in the TACTICS Paper 1 manuscript (`../manuscript.qmd`).

## Quickstart

```bash
# 1. Create the environment (one-time)
conda env create -f environment.yml
conda activate tactics-paper1
# — or, with pip in your own venv —
pip install -r requirements.txt

# 2. Verify the library configuration resolves correctly
pytest tests/ -v

# 3. Fetch the benchmark scoring data (~few GB; one-time)
python ../data/download_scores.py        # populates ../data/scores/

# 4. Run the benchmark (single-node multiprocess)
python run_benchmark.py --workers 32 --output-dir ../outputs/run1
#   - Use --workers up to your node's core count.
#   - Resumable: re-running with --skip-existing picks up where it left off.
#   - 1% budget option: --budget-fraction 0.01.

# 5. Post-hoc statistical analysis
python run_posthoc.py --output-dir ../outputs/run1

# 6. Half-budget union-recovery analysis (optional — Paper 1 Discussion §X)
python run_union_recovery.py \
    --benchmark-1pct ../outputs/run1pct \
    --benchmark-2pct ../outputs/run1

# 7. Regenerate every figure in the manuscript
python make_figures.py --output-dir ../outputs/run1 --figures-dir ../figures
```

## Hardware sizing

The full 5-method × 28-library × 20-replicate benchmark at the canonical 2% budget
is ~1,200 CPU-hours; at 1% budget ~780 CPU-hours.

| Cores  | Wall time at 2% | Wall time at 1% |
|--------|-----------------|-----------------|
| 16     | ~78 h           | ~50 h           |
| 32     | ~38 h           | ~25 h           |
| 48     | ~25 h           | ~16 h           |

The runner is multiprocess-only and resumable, so single-node runs that exceed
your scheduler's wall-time limit can be split across multiple submissions using
`--skip-existing`. No cluster-specific scheduler scripts are provided — submit
`run_benchmark.py` however your cluster requires.

## What's in this directory

| File                       | Purpose                                                                  |
|----------------------------|--------------------------------------------------------------------------|
| `config.py`                | **Single source of truth** for libraries, methods, naming conventions    |
| `run_benchmark.py`         | Single-node multiprocess benchmark runner                                |
| `run_posthoc.py`           | Recovery + ANOVA/Tukey/Welch/Friedman pipeline                           |
| `run_union_recovery.py`    | Half-budget union-recovery analysis (TT-TS ∪ TACTICS RWS at 1%)          |
| `make_figures.py`          | Regenerates every numbered figure in `../manuscript.qmd`                 |
| `manuscript_plots_ROCS.py` | marimo notebook — ROCS manuscript figures (recovery, Zhao Fig 5, Tukey)  |
| `diagnostic_plots_ROCS.py` | marimo notebook — GMIC mechanism / layer diagnostics                     |
| `manuscript_sar_plots_ROCS.py` | marimo notebook — reagent SAR posterior-separation scatters (Riley-style) |
| `tests/`                   | Smoke tests (library resolution, statistical pipeline integrity)         |
| `requirements.txt`         | Pip dependencies, pinning `chem-tactics==1.1.0`                          |
| `environment.yml`          | Conda equivalent of `requirements.txt`                                   |

## Configuration

All library metadata — names, MAXIMIZE/MINIMIZE mode, reagent-folder mapping,
file-prefix rule — lives in `config.py`. The runners import it; there are no
duplicate config sets to keep in sync. To add a new library, edit `config.py`
in one place.

## Citing

If you use this reproducibility package, please cite both the paper and the
Zenodo deposit:

> Nandkeolyar, A., van den Broek, R. L., Jespers, W., Mobley, D. (in prep.).
> *TACTICS: Thompson-Sampling-Assisted Chemical Targeting and Iterative
> Compound Selection.* RSC Digital Discovery.
>
> Reproducibility archive: Zenodo DOI 10.XXXX/zenodo.XXXXXXX

## License

Same as the parent manuscript repository.
