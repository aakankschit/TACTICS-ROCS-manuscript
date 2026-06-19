# Manuscript Writing — STATUS (Paper 1: ROCS / Ligand-Based)

> Dedicated to the **manuscript writing** process for this paper — drafting progress,
> decisions, figures, PRs, next steps. **Not** the science record: the engine /
> benchmark / dead-end log lives separately at `~/hpc3/TACTICS/research/STATUS.md`.
>
> Last updated: 2026-06-19

## Project structure (both papers)

The TACTICS manuscript is split into two papers by **scoring regime** (decided 2026-06):

- **Paper 1 — ROCS / ligand-based** — *this repo* (`TACTICS-ROCS-manuscript`).
- **Paper 2 — docking / structure-based** — sibling repo `../TACTICS-docking-manuscript`.
- **Application note** (28-dataset capability demo): deferred.
- **Standalone diagnostics paper**: dropped — the failure-mode landscape is post-hoc, so it stays in Paper 2 as explanation, not its own paper.

## Paper 1 — writing state

- **Title:** *Adaptive Thompson Sampling Recovers More Top Compounds with Fewer Evaluations in Ligand-Based Combinatorial Screening*
- **Outline:** ✅ `_outline.qmd` — substantially revised 2026-06-13 (formal TS equation block in §2.1; Intro reframed §1.3 gaps → §1.4 contributions; four-method panel; evaluation-budget table; layer-diagnostic §3.5; new citations). §3.3 refined 2026-06-19: chained decomposition reframed as a *Zhao link + TACTICS link* split (Legacy RWS cancels, links sum to total), **headline now reported by component count** (2-comp vs 3-comp) rather than as credit-redistribution across top-N, plus a new companion figure `@fig-improve-greedy`. Outline base is on `main` (`287b187`); `initial-draft` is the **active branch for drafting**. **The §3.3 edit + new notebook cell + both figure artifacts are committed on `initial-draft` (`9dbc6ce`, 2026-06-19); not yet pushed to `origin/initial-draft`.**
- **Draft (`manuscript.qmd`):** ⏭ **next task, still not started** — write prose section-by-section from the approved `_outline.qmd`, on `initial-draft`. (2026-06-19 session was outline-refinement + figure work; `manuscript.qmd` untouched.)
- **Figures:** all regenerated as 200-dpi PNG from PDF originals; main-text set follows the outline (the §3.1 per-library table is moved to the SI). New §3.3 companion **`rocs_improvement_over_greedy`** (recovery pp-improvement over Legacy Greedy vs top-N; 2-comp | 3-comp panels; Legacy RWS / TT-TS / TACTICS RWS on a common greedy baseline; colors matched to the stack) added as a new cell in `code/manuscript_plots_ROCS.py`. ✅ Both `.pdf` and `.png` exported and committed (`9dbc6ce`); the `.png` was rasterized from the `.pdf` at 200 dpi (3180×1085) per the figure convention, and the now-satisfied `TODO(num)` was removed from the outline caption. **TODO:** fill the exact ROCS-only aggregate means in §3.1 from cards `6a0e97d5` / `ac504c68`.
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
- **§3.3 chained-decomposition presentation (decided 2026-06-19):** present the lift as a *chained split* — Δ(Legacy RWS − Legacy Greedy) = the **Zhao 2025 link**, Δ(TT-TS − Legacy RWS) = the **TACTICS link**; Legacy RWS cancels so the two sum exactly to Δ(TT-TS − Legacy Greedy). **Headline by component count, not by top-N credit-redistribution:** total holds ~+5.1–5.5 pp across top-25→250 on both panels, but on 3-comp the gain is mostly Zhao's (TACTICS adds ~+1.8→+2.7 pp on top) while on 2-comp the Zhao link goes *negative* at wide top-N (−0.26 pp@100, −2.28 pp@250) and the TACTICS link supplies *all* the net gain (+5.35→+7.40 pp). Per-library averaging = mean over 109 queries × replicates, then mean across libraries. A companion figure `@fig-improve-greedy` (recovery improvement over greedy vs top-N, all methods on a common Legacy-Greedy baseline) sits directly below the Figure 5 stack.

## Open questions

- ✅ Resolved (2026-06-13): TT-TS stays in Paper 1 as the controlled "interchangeable on ROCS" result (it sets up Paper 2's divergence); not held back. No open writing questions at present.

## Next

1. **Write `manuscript.qmd` prose** section-by-section from `_outline.qmd`, on the `initial-draft` branch — the main drafting task (still not started).
2. Fill the exact §3.1 ROCS aggregate means (cards `6a0e97d5` / `ac504c68`) and build the SI per-library recovery table.
3. Push `initial-draft` to `origin` (the §3.3 companion-figure commit `9dbc6ce` + the STATUS update are local-only).
4. Expand the remaining 8-char Heptabase card IDs cited in the outline.

## Log

- **2026-06-19:** Outline-refinement + figure session (no prose drafted; `manuscript.qmd` untouched). Reworked §3.3 chained decomposition: reframed as a Zhao-link + TACTICS-link split (Legacy RWS cancels → links sum to the total), moved the **headline to a by-component-count split** (3-comp = mostly Zhao + ~+1.8–2.7 pp TACTICS on top; 2-comp = Zhao link negative at wide top-N, TACTICS supplies all net gain +5.35→+7.40 pp; total ~+5.1–5.5 pp on both), and noted per-library averaging over 109 queries × replicates. Added a companion figure `@fig-improve-greedy` (recovery improvement over Legacy Greedy vs top-N, common greedy baseline) plus its generating cell in `code/manuscript_plots_ROCS.py`. Exported the figure `.pdf`, then rasterized the `.png` from it at 200 dpi (3180×1085, matching the figure convention) so `@fig-improve-greedy` renders in preview, and removed the now-satisfied `TODO(num)` from the caption. Committed the trio (outline §3.3 + notebook cell + both figure artifacts) as `9dbc6ce` on `initial-draft`; STATUS update committed alongside. **Not yet pushed to `origin/initial-draft`.** **Next:** start `manuscript.qmd` prose.
- **2026-06-13:** Major outline revision + Introduction reframe. Added a code-grounded formal TS equation development (§2.1, Eqs 1–11); reframed §1.3 gaps → §1.4 contributions around *adaptive explore/exploit balance* + similarity-gradient (top-N) evaluation + Ash statistics, and introduced the TACTICS acronym/package at first use; **retired the regret / best-arm-identification framing everywhere** (Klarich = tail-finding) and removed the Zhao "undocumented-failure" research-gap bullet. Dropped Balanced-Greedy → four-method panel (and the JS-shrinkage note); parametric-only stats (removed Friedman/Nemenyi, added replicate-design math); §3.1 per-library table → SI plus both-methods + top-N-growth notes; §3.4 added TACTICS-RWS diversity panels (method equivalence); §3.5 remade on the two-layer GMIC/CATS diagnostics (per-query heatmap retired); §4.4 GMIC observation-density limitation expanded; β→ρ disambiguation; added `rush2005` + `russo2020`; regenerated all 18 figure PNGs. Git: committed `287b187`, fast-forwarded + pushed `main` (code/data/figures foundation now on `main`; 3.1 GB `data/scores` gitignored), pushed `rocs-paper-outline`, fast-forwarded `initial-draft` to current (now the drafting branch). Heptabase card `0bc83dbd` retitled + body corrected; saved memory `rocs-paper-framing`. **Next:** write `manuscript.qmd` prose on `initial-draft` from `_outline.qmd`.
- **2026-06-12:** Repo scoped to ROCS-only (docking data/figures removed, preserved in history at `723aa4f`); ROCS figures flattened with PNG previews and embedded in the outline; dedicated manuscript-writing STATUS established. Repo renamed `TACTICS-manuscript` → `TACTICS-ROCS-manuscript` (GitHub + git remote + local folder). Outline up for review in PR #2.
