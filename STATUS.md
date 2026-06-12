# Manuscript Writing — STATUS (Paper 1: ROCS / Ligand-Based)

> Dedicated to the **manuscript writing** process for this paper — drafting progress,
> decisions, figures, PRs, next steps. **Not** the science record: the engine /
> benchmark / dead-end log lives separately at `~/hpc3/TACTICS/research/STATUS.md`.
>
> Last updated: 2026-06-12

## Project structure (both papers)

The TACTICS manuscript is split into two papers by **scoring regime** (decided 2026-06):

- **Paper 1 — ROCS / ligand-based** — *this repo* (`TACTICS-ROCS-manuscript`).
- **Paper 2 — docking / structure-based** — sibling repo `../TACTICS-docking-manuscript`.
- **Application note** (28-dataset capability demo): deferred.
- **Standalone diagnostics paper**: dropped — the failure-mode landscape is post-hoc, so it stays in Paper 2 as explanation, not its own paper.

## Paper 1 — writing state

- **Title:** *Adaptive Thompson Sampling Recovers More Top Compounds with Fewer Evaluations in Ligand-Based Combinatorial Screening*
- **Outline:** ✅ `_outline.qmd` — PR #2 (`rocs-paper-outline` → `initial-draft`), awaiting review.
- **Draft (`manuscript.qmd`):** TODO — separate PR (parallel section-writers against the approved outline).
- **Figures:** 8 embedded as PNG (PDFs retained). **TODO:** exact ROCS-only aggregate means (§3.1) from `recovery_summary` (ROCS subset); expand a few 8-char card IDs.
- **Repo:** scoped to the 20 ROCS libraries; the docking data/figures are preserved in history (snapshot `723aa4f`) to seed Paper 2.

## Writing decisions

- Split by scoring regime; **ROCS-first** (momentum; builds on the published Zhao 2025); titles locked.
- Both methods (GMIC + RWS + TT-TS) introduced here; **interchangeability on ROCS** is the closer that sets up Paper 2's divergence result.
- Stats here = **repeated-measures ANOVA + Tukey HSD** (109-query); the Welch/Bonferroni dual-annotation moves to Paper 2.
- **Frame the paper around the chained-decomposition / Zhao-failure discovery** (the literature-correction), not the modest recovery deltas — that is what insulates it from an "incremental" read.
- Position in the **Klarich → Zhao → TACTICS** lineage (intro currently leads softly on this — sharpen).
- Figures: PNG for Positron/HTML preview, PDF originals for the final render.

## Open questions

- (a) keep TT-TS in Paper 1 as a controlled "interchangeable" result, vs (b) hold it for its debut in Paper 2.

## Next

1. Address PR #2 line comments.
2. Reconcile §3.1 aggregate means; expand card IDs.
3. Prose draft into `manuscript.qmd` (separate PR).

## Log

- **2026-06-12:** Repo scoped to ROCS-only (docking data/figures removed, preserved in history at `723aa4f`); ROCS figures flattened with PNG previews and embedded in the outline; dedicated manuscript-writing STATUS established. Repo renamed `TACTICS-manuscript` → `TACTICS-ROCS-manuscript` (GitHub + git remote + local folder). Outline up for review in PR #2.
