# TACTICS for ligand-based screening

How many of the top-scoring products in a combinatorial library can you find with a fixed evaluation budget? This repository accompanies the [TACTICS ROCS preprint](https://chemrxiv.org/doi/full/10.26434/chemrxiv.15013350/v1).

## Explore the results

Open [the interactive walkthrough](walkthrough/index.html) in a browser after downloading the checkout. Compare four search methods across 20 reaction libraries, switch between top-100 and top-250 recovery, and inspect the calculation. The walkthrough works offline.

## Run one query

From the repository root, run the commands below in a fresh environment. The manuscript benchmark pins the search engine to `chem-tactics==1.1.0`. Precomputed scores from the Zhao et al. ROCS benchmark let you replay the search without an OpenEye license.

```bash
conda env create -f code/environment.yml
conda activate tactics-paper1
python data/download_scores.py --only orru
python code/run_benchmark.py --libraries orru --queries-per-lib 1 \
  --methods 'Legacy Enhanced-RWS,TT-TS' --replicates 1 \
  --workers 1 --budget-fraction 0.02 --output-dir outputs/orru-demo
```

Expect two trial records in `outputs/orru-demo/manifest.parquet` and scored product IDs in `outputs/orru-demo/search/orru/orru.parquet`. The walkthrough includes Python to calculate recovery from those IDs. Use a fresh output directory for a new run.

## Run the paper's primary comparison

The primary comparison covers 20 libraries, 109 queries per library, 20 replicates and four methods. Each search has a 20,000-evaluation budget. The method filter below selects the four methods reported in the paper. The runner also supports a fifth greedy control.

```bash
python data/download_scores.py
python -m pytest code/tests -q
python code/run_benchmark.py --methods 'Legacy,Enhanced-RWS,TT-TS' --estimate
python code/run_benchmark.py --methods 'Legacy,Enhanced-RWS,TT-TS' \
  --workers 32 --budget-fraction 0.02 --output-dir outputs/rocs-2pct
python code/run_posthoc.py --output-dir outputs/rocs-2pct
```

The downloader verifies each file against the SHA-256 recorded for a pinned revision of [TACTICS-Benchmark](https://github.com/aakankschit/TACTICS-Benchmark). The upstream scores and reaction libraries come from [Zhao et al.](https://github.com/PatWalters/TS_2025). To inspect sizes and URLs before downloading, use `python data/download_scores.py --dry-run`.

## Manuscript and code

| Path | Contents |
| --- | --- |
| `manuscript.qmd`, `sections/`, `SI.qmd` | Quarto manuscript and supporting information |
| `figures/` | Manuscript and supporting figures |
| `code/` | Paper-specific runner, analysis and plotting scripts |
| `data/` | Reagents, reactions, score manifest and downloader |
| `walkthrough/` | Standalone interactive article |

Preview the manuscript with `quarto preview manuscript.qmd`. Render the supporting information separately with `quarto render SI.qmd`. For applying the current search engine to a new library, see the [TACTICS package documentation](https://aakankschit.github.io/TACTICS/).

## License

The license for this manuscript repository is pending.
