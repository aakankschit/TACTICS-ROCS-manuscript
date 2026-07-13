# RSC (Digital Discovery) — Quarto format extension

A reusable Quarto **format extension** that renders a Quarto manuscript in a Royal
Society of Chemistry *style* (single-column draft): Times face, RSC section/caption
styling, a full-width title/author/affiliation/abstract block, and **numeric
superscript** references.

## Use it

```bash
quarto render manuscript.qmd --to rsc-pdf
```

Outputs `_output/manuscript.pdf` and keeps the LaTeX source at `./manuscript.tex`.

### Required project setting (once per project)

Quarto does **not** apply a `csl` contributed by an extension, so set it at the
project level. In `_quarto.yml`:

```yaml
bibliography: references.bib
csl: royal-society-of-chemistry.csl
```

The CSL ships in this folder (`royal-society-of-chemistry.csl`) — copy it to the
project root. Without it, citations fall back to author–date.

## Why single-column

RSC's camera-ready layout is two-column, but LaTeX `longtable` (which Quarto uses for
tables with captions) and wide multi-panel figures **cannot** be typeset in two-column
mode. This extension is therefore single-column so the *entire* manuscript — wide
tables, multi-panel figures, display math — compiles cleanly as a review/draft PDF.
The authentic two-column camera-ready is produced in RSC's official template at
submission (below).

## Final submission (camera-ready)

Digital Discovery accepts LaTeX **and** a compiled PDF. For the authoritative layout:

1. Open RSC's official article template on Overleaf
   (<https://www.overleaf.com/latex/templates/tagged/rsc>).
2. Move the body of the rendered `manuscript.tex` into it. Because citations are baked
   in by citeproc (a `CSLReferences` block), the `.tex` is self-contained — it needs
   only the `figures/` folder, no `.bib`/`.bst`.
3. Alternatively, for the "purist" LaTeX path, switch this extension to
   `cite-method: natbib` and use the bundled `rsc.bst` (RSC's numeric-superscript
   bibliography style) with `\bibliography{references}`.

Figures for submission must be **TIFF ≥ 600 dpi, ≤ 8 cm × 4 cm**; the drafts here use
PNG.

## Reuse in another project

Copy the whole `_extensions/rsc/` folder into the new project, copy
`royal-society-of-chemistry.csl` to that project's root, and add the two `_quarto.yml`
lines above. Then `--to rsc-pdf` works there too.

## Files

| File | Purpose |
|------|---------|
| `_extension.yml` | declares the `rsc-pdf` format (extarticle, 10pt, RSC options) |
| `partials/rsc-preamble.tex` | RSC-style preamble (Times, `titlesec` sections, RSC captions) — injected via `include-in-header` |
| `partials/before-body.tex` | the full-width RSC title / author / affiliation / abstract block |
| `royal-society-of-chemistry.csl` | RSC numeric-superscript citation style (set in `_quarto.yml`) |
| `rsc.bst` | RSC bibliography style for the natbib / official-template path |
