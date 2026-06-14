# Manuscript Writing — STATUS (Paper 1: ROCS / Ligand-Based)

> Dedicated to the **manuscript writing** process for this paper — drafting progress,
> decisions, figures, PRs, next steps. **Not** the science record: the engine /
> benchmark / dead-end log lives separately at `~/hpc3/TACTICS/research/STATUS.md`.
>
> Last updated: 2026-06-13

## Project structure (both papers)

The TACTICS manuscript is split into two papers by **scoring regime** (decided 2026-06):

- **Paper 1 — ROCS / ligand-based** — *this repo* (`TACTICS-ROCS-manuscript`).
- **Paper 2 — docking / structure-based** — sibling repo `../TACTICS-docking-manuscript`.
- **Application note** (28-dataset capability demo): deferred.
- **Standalone diagnostics paper**: dropped — the failure-mode landscape is post-hoc, so it stays in Paper 2 as explanation, not its own paper.

## Paper 1 — writing state

- **Title:** *Adaptive Thompson Sampling Recovers More Top Compounds with Fewer Evaluations in Ligand-Based Combinatorial Screening*
- **Outline:** ✅ `_outline.qmd` — substantially revised 2026-06-13 (formal TS equation block in §2.1; Intro reframed §1.3 gaps → §1.4 contributions; four-method panel; evaluation-budget table; layer-diagnostic §3.5; new citations). Now on `main` (`287b187`, pushed); `rocs-paper-outline` synced; `initial-draft` fast-forwarded to the same commit and is the **active branch for drafting**.
- **Draft (`manuscript.qmd`):** ⏭ **next task** — write prose section-by-section from the approved `_outline.qmd`, on `initial-draft`.
- **Figures:** all regenerated as 200-dpi PNG from PDF originals; main-text set follows the outline (the §3.1 per-library table is moved to the SI). **TODO:** fill the exact ROCS-only aggregate means in §3.1 from cards `6a0e97d5` / `ac504c68`.
- **Repo:** scoped to the 20 ROCS libraries; `code/` + bundled `data/` (reagents + Zenodo fetcher) are on `main`; the 3.1 GB `data/scores/*.parquet` is gitignored (Zenodo). Docking data/figures preserved in history (`723aa4f`) to seed Paper 2.

## Writing decisions

- Split by scoring regime; **ROCS-first** (builds on the published Zhao 2025); titles locked.
- Both methods introduced here; **interchangeability on ROCS** (TT-TS ≈ TACTICS RWS) is the closer that sets up Paper 2's divergence result.
- **Intro framing (reframed 2026-06-13):** motivate via an *adaptive explore/exploit balance* (greedy exploits the most-similar local cluster and gets stuck; Zhao RWS over-explores via blind round-robin), **not** cumulative-regret vs best-arm identification. The regret/BAI framing is retired everywhere — it over-claims (no theorem; the methods are heuristics) and misreads Klarich, whose stated objective is the *tail of the product distribution*, not best-arm ID. "Uncertainty-driven" wording is confined to the TT-TS method description. See memory `rocs-paper-framing`; Heptabase card `0bc83dbd` retitled + corrected.
- §1.3 gaps (algorithmic / evaluation / statistical) map 1:1 to §1.4 contributions (two adaptive methods / benchmark across the similarity gradient / Ash validation). The **TACTICS acronym + Python package** is introduced at first use in §1.4.
- **Four-method panel** — Balanced-Greedy dropped (its only role was a warmup-isolation control; the James–Stein-shrinkage note went with it).
- **Stats: parametric only** — repeated-measures ANOVA + Tukey HSD with raw-mean-difference effect sizes; Friedman/Nemenyi removed (combined-design leftovers); replicate-design math added in §2.3. Welch/Bonferroni dual-annotation stays in Paper 2.
- **Notation:** α/β = RWS temperatures; ρ = TT-TS challenger probability (β was overloaded).
- **Citations:** ROCS scoring = Rush et al. 2005 (`rush2005`, Zhao's ref [18]); dataset generation cited to Zhao 2025 (`zhao2025`); TT-TS mechanism = `russo2020`.
- The **chained decomposition** and the **Zhao wide-top-N pathology** are kept as *results* (§3.3) / discussion (§4.2) — no longer a headline §1.4 contribution or a §1.3 research-gap.
- Figures: PNG for Positron/HTML preview, PDF originals for the final render.

## Open questions

- ✅ Resolved (2026-06-13): TT-TS stays in Paper 1 as the controlled "interchangeable on ROCS" result (it sets up Paper 2's divergence); not held back. No open writing questions at present.

## Next

1. **Write `manuscript.qmd` prose** section-by-section from `_outline.qmd`, on the `initial-draft` branch — the main task for the next session.
2. Fill the exact §3.1 ROCS aggregate means (cards `6a0e97d5` / `ac504c68`) and build the SI per-library recovery table.
3. Push `initial-draft` to sync `origin/initial-draft` (currently 4 commits behind; clean fast-forward).
4. Expand the remaining 8-char Heptabase card IDs cited in the outline.

## Log

- **2026-06-13:** Major outline revision + Introduction reframe. Added a code-grounded formal TS equation development (§2.1, Eqs 1–11); reframed §1.3 gaps → §1.4 contributions around *adaptive explore/exploit balance* + similarity-gradient (top-N) evaluation + Ash statistics, and introduced the TACTICS acronym/package at first use; **retired the regret / best-arm-identification framing everywhere** (Klarich = tail-finding) and removed the Zhao "undocumented-failure" research-gap bullet. Dropped Balanced-Greedy → four-method panel (and the JS-shrinkage note); parametric-only stats (removed Friedman/Nemenyi, added replicate-design math); §3.1 per-library table → SI plus both-methods + top-N-growth notes; §3.4 added TACTICS-RWS diversity panels (method equivalence); §3.5 remade on the two-layer GMIC/CATS diagnostics (per-query heatmap retired); §4.4 GMIC observation-density limitation expanded; β→ρ disambiguation; added `rush2005` + `russo2020`; regenerated all 18 figure PNGs. Git: committed `287b187`, fast-forwarded + pushed `main` (code/data/figures foundation now on `main`; 3.1 GB `data/scores` gitignored), pushed `rocs-paper-outline`, fast-forwarded `initial-draft` to current (now the drafting branch). Heptabase card `0bc83dbd` retitled + body corrected; saved memory `rocs-paper-framing`. **Next:** write `manuscript.qmd` prose on `initial-draft` from `_outline.qmd`.
- **2026-06-12:** Repo scoped to ROCS-only (docking data/figures removed, preserved in history at `723aa4f`); ROCS figures flattened with PNG previews and embedded in the outline; dedicated manuscript-writing STATUS established. Repo renamed `TACTICS-manuscript` → `TACTICS-ROCS-manuscript` (GitHub + git remote + local folder). Outline up for review in PR #2.
