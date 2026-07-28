# CLAUDE.md — TACTICS Manuscript Repo

This file gives Claude Code context for working in the TACTICS manuscript repo.
Sibling to `~/hpc3/TACTICS/` (code repo); cross-repo file access via absolute paths.

## Purpose

Drafting source for the TACTICS Paper 1 manuscript.
Target journal: RSC Digital Discovery.
Tooling: Quarto + Markdown, rendered via the Positron editor.

## Repo layout

```
TACTICS-manuscript/
├── manuscript.qmd         # Root: front matter + {{< include >}} of each section partial
├── sections/              # Per-section partials (_introduction/_methods/_results/… .qmd) — edit here
├── references.bib         # BibTeX bibliography
├── _quarto.yml            # Quarto project config (format, bibliography, csl)
├── figures/               # Rendered figure artifacts (.pdf, .png, .tiff)
├── scripts/               # Figure-generation scripts that read TACTICS benchmark outputs
├── reviews/               # Collaborator feedback transcripts (YYYY-MM-DD_name.md)
├── _extensions/           # Quarto extensions (RSC csl, journal templates) if needed
└── CLAUDE.md              # This file
```

**Editing model:** `manuscript.qmd` holds only YAML front matter and `{{< include sections/… >}}` shortcodes; the prose lives in the six `sections/*.qmd` partials. Edit the partials; render/preview the root (`quarto render manuscript.qmd`). Cross-references, numbering, and the bibliography all resolve across the stitched whole (a pure include is a text splice). `SI.qmd` remains a separate document.

## Writing conventions

1. **One sentence per line** in the section partials under `sections/` (e.g. `sections/_results.qmd`).
   Clean diffs, stable line numbers for collaborator comments.
   Quarto/pandoc join consecutive lines within a paragraph; preserve a blank line between paragraphs.

2. **Heptabase source-card comments live in `_outline.qmd`, not in the final draft.**
   In the outline, anchor each subsection to its source card with `<!-- Source card: [TYPE] Title (CARD_ID) -->`, and fetch the linked card with `Heptabase:get_object` for current evidence and framing while building or maintaining the outline.
   The final draft (`manuscript.qmd`) carries **no** source-card anchors or card IDs — strip them when translating the outline into prose.

3. **Citation keys**: `[@firstauthorYEAR]` (e.g., `[@klarich2024]`, `[@zhao2025]`).
   Add new entries to `references.bib`.
   Mark incomplete entries with a `note = {TODO ...}` field so they're greppable.

4. **TODO markers**: leave `TODO — <one-line description>` placeholders rather than blank sections.
   Greppable, sortable, and shows reviewers what's pending.

## Data and figure paths

```
$TACTICS_REPO    = ~/hpc3/TACTICS/
$TACTICS_OUTPUTS = ~/hpc3/TACTICS/outputs/full_benchmark_ema_cats/
```

Canonical benchmark output for this paper: `outputs/full_benchmark_ema_cats/`
(25 libraries, 218,500 trials, post-merge adenine + adenine_hybrid integrated).

Figure scripts in `scripts/` should read from `$TACTICS_OUTPUTS` and write to `figures/`.
Do **not** copy benchmark data into this repo — it's 30+ GB.
Benchmark outputs will be archived to Zenodo with a DOI at submission time.

## Rendering

```bash
# Live HTML preview (auto-reloads on save)
quarto preview manuscript.qmd

# One-shot PDF for collaborator review
quarto render manuscript.qmd --to pdf

# Both at once
quarto render manuscript.qmd
```

Outputs go to `_output/` (gitignored).

## Cross-repo file access

When drafting needs information from the code repo:
- Read source code: `~/hpc3/TACTICS/src/TACTICS/...`
- Read benchmark plots/scripts: `~/hpc3/TACTICS/tutorials/manuscript_plots.py`
- Read research status: `~/hpc3/TACTICS/research/STATUS.md`
- Read Heptabase cards: via the Heptabase MCP server (read-only) or the `heptabase` CLI.

## Collaborator feedback workflow

Default: GitHub PR line comments on the section partials (`sections/*.qmd`), line-anchored.
Fallback for low-tech collaborators: share rendered PDF; transcribe annotations into
`reviews/YYYY-MM-DD_<lastname>.md` with line-number anchors back to the source.

## Out of scope for this repo

- Benchmark infrastructure (`run_benchmark.py`, `_benchmark_config.py`) lives in TACTICS.
- Benchmark output data (`outputs/`) stays in TACTICS, gitignored, archived to Zenodo at submission.
- Marimo notebooks for figure exploration (`tutorials/manuscript_plots.py`) stay in TACTICS.

## RSC submission notes

- Format options: Word, PDF, or LaTeX.
- LaTeX path: render Quarto → `.tex`, then slot into RSC's `rsc.cls` template on Overleaf.
- Figures: TIFF ≥ 600 dpi, max 8 cm × 4 cm.
- Graphical abstract: 1–2 sentences, ≤ 250 characters.
- Citation style: RSC uses numeric superscript references (download `royal-society-of-chemistry.csl` into the repo and uncomment the `csl:` line in `_quarto.yml`).
