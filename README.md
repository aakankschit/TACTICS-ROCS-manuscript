# TACTICS Paper 1

Drafting source **and** reproducibility code for the TACTICS Paper 1 manuscript.
Target journal: RSC Digital Discovery.

This repository is structured as a single self-contained artifact: the Quarto
manuscript (`manuscript.qmd`), the reproducibility code that generates every
figure (`code/`), and the small bundled data needed to run that code
(`data/`). Large benchmark scoring data lives on Zenodo and is fetched on
demand.

## Quickstart

### Building the manuscript

```bash
quarto preview manuscript.qmd            # live HTML preview
quarto render manuscript.qmd --to pdf    # render to PDF
quarto render manuscript.qmd             # all configured formats
```

Editor: [Positron](https://positron.posit.co/) (built-in Quarto Visual Editor).

### Reproducing the benchmark and figures

```bash
# 1. Environment
conda env create -f code/environment.yml
conda activate tactics-paper1
# (or: pip install -r code/requirements.txt in your own venv)

# 2. Smoke test (verifies the 28-library configuration is consistent)
cd code && pytest tests/ -v && cd ..

# 3. Fetch ~3.2 GB of benchmark scoring data from Zenodo
python data/download_scores.py

# 4. Run the benchmark (1% budget; ~16 h on 48 cores, resumable)
python code/run_benchmark.py --workers 48 --output-dir outputs/run1 \
    --budget-fraction 0.01

# 5. Post-hoc statistical analysis
python code/run_posthoc.py --output-dir outputs/run1

# 6. Half-budget union recovery (optional; Discussion §X)
python code/run_union_recovery.py \
    --benchmark-1pct outputs/run1 \
    --benchmark-2pct outputs/run2pct

# 7. Regenerate every figure used in the manuscript
python code/make_figures.py --output-dir outputs/run1
#   PDFs land in figures/. The .qmd then references them via Quarto syntax.

# 8. Re-render the manuscript to pick up the new figures
quarto render manuscript.qmd
```

See `code/README.md` for runner details (worker counts, library subsets,
resumability with `--skip-existing`).

## Layout

| Path                | Purpose                                                     |
|---------------------|-------------------------------------------------------------|
| `manuscript.qmd`    | Single-file Quarto draft, one sentence per line             |
| `references.bib`    | BibTeX bibliography                                         |
| `_quarto.yml`       | Project config (formats, bibliography, citation style)      |
| `figures/`          | Rendered figure PDFs — produced by `code/make_figures.py`   |
| `code/`             | Reproducibility scripts (benchmark, posthoc, figures)       |
| `data/reagents/`    | Small reagent .smi files (~6 MB, bundled in-repo)           |
| `data/reactions.csv`| Reaction-SMARTS table                                       |
| `data/scores/`      | Score parquets (~3.2 GB; fetched by `data/download_scores.py`) |
| `data/download_scores.py` | Zenodo fetcher for `data/scores/`                     |
| `outputs/`          | Benchmark + posthoc artifacts (gitignored)                  |
| `reviews/`          | Collaborator feedback transcripts                           |
| `CLAUDE.md`         | Context for Claude Code working in this repo                |

## Companion code repository

[`chem-tactics`](https://github.com/aakankschit/TACTICS) — the Python package
this manuscript describes. The `code/` subdirectory here pins to
`chem-tactics==1.1.0`, which is the version that produced the benchmark
reported in the manuscript.

## Citation

On manuscript acceptance, this repository will be deposited on Zenodo and
issued a DOI. Cite both the paper and the Zenodo DOI when re-using the
benchmark or analysis code.

## License

To be determined; expected MIT for code, CC-BY for prose.
