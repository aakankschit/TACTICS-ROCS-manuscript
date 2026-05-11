# TACTICS Manuscript

Drafting source for the TACTICS Paper 1 manuscript.
Target journal: RSC Digital Discovery.

## Quick start

```bash
# Live HTML preview (auto-reloads on save)
quarto preview manuscript.qmd

# Render to PDF for collaborator review
quarto render manuscript.qmd --to pdf

# Render all configured formats
quarto render manuscript.qmd
```

Editor: [Positron](https://positron.posit.co/) (built-in Quarto Visual Editor).

## Layout

| Path             | Purpose                                                          |
|------------------|------------------------------------------------------------------|
| `manuscript.qmd` | Single-file draft, one sentence per line                         |
| `references.bib` | BibTeX bibliography                                              |
| `_quarto.yml`    | Project config (formats, bibliography, citation style)           |
| `figures/`       | Rendered figure artifacts (PDF/PNG/TIFF)                         |
| `scripts/`       | Figure-generation scripts that read TACTICS benchmark outputs    |
| `reviews/`       | Collaborator feedback transcripts (`YYYY-MM-DD_name.md`)         |
| `CLAUDE.md`      | Context for Claude Code working in this repo                     |

## Data

Benchmark outputs are **not** in this repo — they live at
`~/hpc3/TACTICS/outputs/full_benchmark_ema_cats/` (25 libraries, 218,500 trials).
Figure scripts in `scripts/` read from there.
At submission, the dataset will be archived to Zenodo with a DOI.

## Companion code repo

[`TACTICS`](https://github.com/aakankschit/TACTICS) — the Python package this manuscript describes.
