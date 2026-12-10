# Collaborator review — Remco L. van den Broek, annotated PDF (2026-08-03)

Source: `manuscript_rocs_RB (1).pdf` (30 pp rendered preprint, post-Introduction-overhaul).
42 annotations, all by `rvand`. Extracted with `pypdf`; anchors recovered from QuadPoints.

**Section → file:** Abstract = `manuscript.qmd` (YAML) · Intro §1.1–1.4 = `sections/_introduction.qmd` ·
Methods §2.1–2.3 = `sections/_methods.qmd` · Results §3.1–3.6 = `sections/_results.qmd` ·
Conclusion = `sections/_conclusion.qmd` · Back matter = `sections/_backmatter.qmd`.

Author instruction: **Methods figure comments (R28–R31) are out of scope — already fixed in BioRender.**

## Status summary

| Verdict | Count |
|---|---|
| Applied | 27 |
| Author decision needed | 7 |
| Out of scope (figures, already fixed) | 4 |
| For Willem | 1 |
| Addressed by another change | 3 |

---

## Abstract (p1) — R1–R7

| # | Comment | Action |
|---|---|---|
| R1 | "Separate into two sentences here. The current structure is too long to read easily." | **Applied.** The `TS does this by…but existing implementations…` sentence split in two. |
| R2 | "Missing the names" | **Applied.** TACTICS RWS and TACTICS TT-TS now named. |
| R3 | "Probably should leave out this name, and only have namedrops for TT-TS and RWS with GMIC in the abstract." | **Applied.** `(Legacy Roulette-Wheel selection)` removed; GMIC named with TACTICS RWS. |
| R4 | "state-of-the-art methods (either in this context has not been defined)" | **Applied.** "either prior method" → "the state-of-the-art methods". |
| R5 | Strikeout across the results sentences | **Addressed** by the R4/R6/R7 rewrite of the same region. |
| R6 | "probably better to leave out of abstract, as it is directly contradictory to the results presented at the end of the next sentence (multiple budgets)" | **Applied.** "at a 2% evaluation budget" → "at a fixed evaluation budget"; the budgets are given in the next sentence. |
| R7 | "I'm missing a conclusion here" | **Applied.** Condensed concluding sentence restored. **Note:** the author deliberately cut this sentence on 2026-08-02; Remco wants it back. Restored in condensed form — confirm. |

## Introduction §1.1 (p2–p3) — R8–R14

| # | Comment | Action |
|---|---|---|
| R8 | "procurable would be a more fitting word here" | **Applied.** "purchasable reagents" → "procurable reagents". |
| R9 | "insert: be reasonably evaluated (it is technically possible, but just very expensive and time consuming)" | **Applied.** "larger than can be evaluated exhaustively" → "larger than can reasonably be evaluated in full". |
| R10 | "This seems to be repetition from the previous paragraph… Also, why is it here WuXi GalaXi and in the previous WuXi AppTec?" | **Applied.** The vendor list is no longer repeated; ¶2 now refers back to "the flagship offerings of those organizations". Resolves the AppTec/GalaXi inconsistency. |
| R11 | Sticky note: "Also, in paragraph 3 this would otherwise be discredited." | **Author decision.** No anchor recovered. Read as reinforcing R9 (keep the technically-possible-but-expensive framing so ¶3's cost argument is not undercut), which is what the R9 wording now does. Confirm. |
| R12 | "This reads awkward; now it seems to imply that it is always comparatively cheap scoring functions. Might be better to split into two smaller sentences" | **Applied.** Split; "even a comparatively cheap scoring function" → "the scoring function, however cheap". |
| R13 | "Quite a strong claim without a citation." | **Applied.** The fragment-in-isolation assumption now carries the pose-reproduction reason and cites `[@klarich2024]`. |
| R14 | "fully enumerated." | **Applied.** |

## Introduction §1.2–§1.4 (p4, p6) — R15–R19

| # | Comment | Action |
|---|---|---|
| R15 | "This reads difficult, suggestion: …" | **Applied verbatim** as suggested. |
| R16 | "This sentence is hard to read, consider separating into smaller sentences." | **Applied.** The Legacy Greedy definition split into three sentences. |
| R17 | "this setting is quite far away from the place it refers to… I.e. the ligand-based scoring setting" | **Applied.** "Performance in this setting" → "Performance in the ligand-based screening setting". |
| R18 | "RWS not defined." | **Applied.** Now "Legacy Roulette-Wheel Selection (Legacy RWS)" at first use. |
| R19 | "Split sentence for clarity." | **Applied.** §1.4 closing sentence split in two. |

## Methods §2.1 (p7–p14) — R20–R27

| # | Comment | Action |
|---|---|---|
| R20 | "remove" (on "Equation Equation 1") | **Applied.** Source said `Equation @eq-additive`; Quarto already emits "Equation", so it rendered doubled. Real render bug. |
| R21 | "Shouldn't this be (2,3,4)? As these are three equations?" | **Author decision.** `@eq-priors` carries three equations under one number. Splitting renumbers all 18 equations and ~40 cross-references. |
| R22 | "separate equation numbers?" | **Author decision.** Same issue on `@eq-weights` (two equations, one number). |
| R23 | "Consider re-ordering SI, so this is SI2 (chronological placement)" | **Author decision.** SI §S8 (batch size) is cited second in the text but numbered eighth. Reordering renumbers SI sections and the hand-maintained plain-text "SI Fig. Sx" references. |
| R24 | "Zhao et al." | **Applied.** "from Zhao 2025" → "from Zhao et al." |
| R25 | "Isn't it exactly symmetric in with the enhanced warmup in this case with balanced reagent sets?" | **Applied.** Correct — on balanced libraries the observation density is identical, not merely comparable. "roughly symmetric" → "symmetric". |
| R26 | "EMA just defined, so abbreviation can be used." | **Applied.** |
| R27 | "Zhao et al." | **Applied** with R24. |

## Methods figures (p15, p17) — R28–R31

**Out of scope** per the author: already fixed in BioRender. Recorded for the record —
R28/R29 roulette arrow semantics on `@fig-rws-overview`; R30/R31 red BB2 mean-score label and the
random-select pointer on `@fig-tt-overview`.

## Methods §2.2 (p18) — R32–R35

| # | Comment | Action |
|---|---|---|
| R32 | "In the introduction you mentioned this was already available. Did you re-run, or use the available brute-force scores?" | **Applied.** Now states the scores were computed by Zhao et al. and are replayed, not recomputed. Good catch — §2.2 said so later but the opening implied otherwise. |
| R33 | "Zhao et al." | **Applied.** |
| R34 | "Or leave out, but make it clear both are from Zhao in the next sentence to avoid repeating the name 3 times in 1 paragraph" | **Applied.** One attribution dropped, one made possessive. |
| R35 | "Zhao et al." | **Applied.** |

## Results (p21–p28) — R36–R41

| # | Comment | Action |
|---|---|---|
| R36 | "…not immediately clear that table is discussed in this paragraph. Make sure it is mentioned in this paragraph briefly again." | **Applied.** SI Table S1 named again in the §3.1 per-library paragraph. |
| R37 | "et al." | **Applied.** §3.2 heading now "(Zhao et al.)". |
| R38 | "This section reflects a lot of numbers which are challenging to read without the SI figures open next to it." | **Partly applied** via R39. Reducing number density further is an author decision. |
| R39 | "give this section a first sentence with a sort of disclaimer this is an in-depth analysis… readers more interested in the application… can skim over this section and continue reading from section 3.6." | **Applied.** Signpost paragraph added at the head of §3.5. |
| R40 | "why are these 'about'" | **Applied.** The reagent counts are exact (1000 and 100 per component, per the 2026-07-14 verification), so "about 100 against about 1000" → "100 against 1000". Real error. |
| R41 | "This reads as a conclusion rather than results & discussion." | **Author decision.** §3.6 was added deliberately as the Klarich-style "Recommendations and Future Directions" slot. Either retitle/reframe it as implications, or accept the overlap with Section 5. |

## Back matter (p30) — R42

| # | Comment | Action |
|---|---|---|
| R42 | "@Willem, add acknowledgment statement" | **For Willem.** No action taken. |

---

## Open for the author

1. **R7** — the abstract's concluding sentence was cut on 2026-08-02 and is now restored in condensed form. Confirm.
2. **R21/R22** — split the multi-equation blocks into separately numbered equations? Renumbers everything.
3. **R23** — reorder the SI into citation order?
4. **R38** — reduce number density in §3.5 beyond the new signpost?
5. **R41** — reframe §3.6 so it does not read as a second conclusion?
6. **R11** — confirm the reading of the unanchored sticky note.
7. **R42** — Willem's acknowledgement statement.

## Knock-on note

The abstract no longer names Legacy Roulette-Wheel selection (R3), so the `+2.2% → +5.1%` window trend
and the `+7.0%` budget figure are now reported as a single unattributed "lead". In §3 these have
**different baselines** (Legacy RWS for the window trend; best-Legacy per library for the budget trend).
The precision is preserved in Results; flagging that the abstract now generalizes over it.
