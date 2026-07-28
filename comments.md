# Comments on `manuscript.qmd`

Use one block per comment.
Record the current line number and a short anchor quote so the note still makes sense if the manuscript shifts.

> **Note (2026-07-27):** the `Line:` fields below reference the pre-rewrite 2026-06-20 single-file `manuscript.qmd`, and predate both the Intro/Results rewrite and the split into `sections/*.qmd`. Treat them as historical (most are superseded — see `STATUS.md`); anchor new comments by section file + quote.

## Comment template

- Line: ``
- Anchor text: ``
- Type: `wording | clarity | citation | figure | stats | structure | typo | question`
- Comment:
- Proposed revision:
- Status: `open`

## Comments

### Comment 1

- Line: `7, 11`
- Anchor text: `Remco L. van den Broek` / `Gerard J. P. van Westen`
- Type: `typo`
- Comment: Fixed author names for Remco and Gerard.
- Proposed revision: Keep the corrected spellings in the author block.
- Status: `done`

### Comment 2

- Line: `470-471`
- Anchor text: `Research reported in this publication was supported by Oncode Accelerator...`
- Type: `structure`
- Comment: Grant funding for Remco and Gerard has been added in the Acknowledgements.
- Proposed revision: Keep the added funding sentence and remove the now-stale `TODO(ref) — add funding/grant acknowledgement.`
- Status: `done`

### Comment 3

- Line: `32`
- Anchor text: `Hit identification increasingly runs on contract-research combinatorial libraries...`
- Type: `wording`
- Comment: The abstract should start from the practical rationale for combinatorial libraries rather than from contract-research framing. "Contract-research" should be left out, and the very large library sizes should also be removed here because this work does not depend on CRO framing and does not directly demonstrate performance at those scales.
- Proposed revision: Recast the opening sentence around combinatorial libraries being scalable and on-demand synthesizable, followed by their central limitation that they are too large to screen exhaustively.
- Status: `open`

### Comment 4

- Line: `35`
- Anchor text: `...and as the recovery window widens.`
- Type: `clarity`
- Comment: This clause feels uneven because the rest of the sentence gives quantitative values, but the widening-recovery-window claim does not.
- Proposed revision: Either add a quantitative value for the wider recovery-window effect or rewrite the sentence so all claims are presented at the same level of specificity.
- Status: `open`

### Comment 5

- Line: `36`
- Anchor text: `A two-layer, query-adaptive mechanism...`
- Type: `structure`
- Comment: The final sentence of the abstract should read as a conclusion, but this currently feels like it is introducing new method details. In particular, GMIC seems to be introduced here again, and "selection primitives" arrives too late and sounds newly introduced rather than summative.
- Proposed revision: Rewrite the last sentence as a concluding takeaway focused on what the results mean, avoiding late introduction of method jargon.
- Status: `open`

### Comment 6

- Line: `43-49`
- Anchor text: `Hit identification has shifted...` / `Because the pharma–CRO transaction...`
- Type: `clarity`
- Comment: The CRO framing is acceptable because CROs make extensive use of combinatorial libraries, but the text should make clear that the approach is applicable to combinatorial libraries more generally. The introduction should also stay careful not to imply that this work demonstrates effectiveness at the largest industrial scales named here.
- Proposed revision: Keep CROs as a motivating example, but broaden the framing so the applicability is clearly to combinatorial libraries in general and avoid overstating demonstrated scale.
- Status: `open`

### Comment 7

- Line: `44`
- Anchor text: `...has increasingly devolved to contract research organizations...`
- Type: `wording`
- Comment: "Devolved" reads negatively here.
- Proposed revision: Replace with a more neutral term such as "outsourced."
- Status: `open`

### Comment 8

- Line: `49`
- Anchor text: `...the binding resource is the number of products...`
- Type: `wording`
- Comment: "Binding resource" reads awkwardly here.
- Proposed revision: Replace with "limiting resource" or "bottleneck resource."
- Status: `open`

### Comment 9

- Line: `52`
- Anchor text: `Brute-force similarity or structure-based scoring demonstrations...`
- Type: `clarity`
- Comment: This sentence feels under-sourced, and the compute numbers read too rigidly given that scoring cost varies greatly by scoring function. A fixed CPU-hour range risks overgeneralizing across methods with very different per-compound runtimes.
- Proposed revision: Add a source if this claim stays, or rewrite it as an illustrative example, such as a 0.1-second scoring function over 10^9 to 10^10 compounds, while making clear that the cost rises substantially for slower scoring functions.
- Status: `open`

### Comment 10

- Line: `58`
- Anchor text: `It stands against the alternatives a reviewer will raise...`
- Type: `wording`
- Comment: The phrase "alternatives a reviewer will raise" is too meta and should be removed.
- Proposed revision: Rephrase the sentence to introduce the alternative method classes directly, without framing them through anticipated reviewer objections.
- Status: `open`

### Comment 11

- Line: `62`
- Anchor text: `Thompson Sampling recovers more than 60% of the top 100 molecules...`
- Type: `clarity`
- Comment: This reads as if it refers to Thompson Sampling in general, but the intended reference appears to be Greedy Thompson Sampling, which is only made explicit later.
- Proposed revision: Make the method explicit here, for example by naming Greedy Thompson Sampling in the sentence or immediately clarifying the variant being discussed.
- Status: `open`

### Comment 12

- Line: `68`
- Anchor text: `Greedy selection cannot explore chemical space efficiently...`
- Type: `wording`
- Comment: This is too strong as written. The issue is better framed as greedy selection being prone to mode collapse or getting stuck in one region of chemical space.
- Proposed revision: Soften the sentence to describe greedy selection as weak to mode collapse or as tending to get stuck in a narrow part of chemical space.
- Status: `open`

### Comment 13

- Line: `72-74`
- Anchor text: `Ligand-based scoring (ROCS) ranks products...`
- Type: `clarity`
- Comment: The phrasing makes it sound as if ROCS is an abbreviation for ligand-based scoring, rather than a ligand-based scoring method itself.
- Proposed revision: Rephrase so ROCS is clearly presented as the ligand-based scorer or scoring method being used.
- Status: `open`

### Comment 14

- Line: `53, 80`
- Anchor text: `top-K` / `top-N`
- Type: `structure`
- Comment: The terminology is inconsistent here, with `top-K` used earlier and `top-N` used later for what appears to be the same concept.
- Proposed revision: Standardize this terminology throughout the manuscript so the same term is used consistently.
- Status: `open`

### Comment 15

- Line: `60`
- Anchor text: `...the right fit for production-scale screening...`
- Type: `wording`
- Comment: This reads a bit too strong at this stage.
- Proposed revision: Rephrase toward something like "a promising fit for budget-limited combinatorial screening."
- Status: `open`

### Comment 16

- Line: `89-90`
- Anchor text: `This work introduces the TACTICS package. We present TACTICS...`
- Type: `structure`
- Comment: The introduction becomes too implementation-heavy here. Details such as the package framing and software-component description feel more like Methods or availability material than introduction-level framing.
- Proposed revision: Trim the software-packaging detail here and keep the introduction focused on the conceptual contribution; move implementation-heavy phrasing elsewhere if needed.
- Status: `open`

### Comment 17

- Line: `113`
- Anchor text: `The four selection strategies develop in lineage order...`
- Type: `structure`
- Comment: A high-level overview of how the TACTICS algorithms work in general is missing here. Before diving into the section breakdown, it would help to state the overall scheme of warmup followed by iterative sampling/selection so readers understand where each subsection fits.
- Proposed revision: Add a short orienting paragraph that sketches the full workflow at a high level, for example warmup first, then repeated posterior sampling, reagent selection, compound scoring, and posterior updating.
- Status: `open`

### Comment 18

- Line: `115-135`
- Anchor text: `### Thompson Sampling: the shared bandit core`
- Type: `clarity`
- Comment: This section would benefit from a more readable plain-language introduction before the equations so a non-math reader can understand the core idea without parsing the notation first.
- Proposed revision: Add a short lead-in that explains, in words, that the method treats each reagent as having an unknown average quality that is updated as compounds are tested, and that the equations formalize this update.
- Status: `open`

### Comment 19

- Line: `160-173`
- Anchor text: `### GMIC: per-component criticality...`
- Type: `clarity`
- Comment: GMIC is one of the densest equation sections and especially needs an intuitive opening sentence before the formula.
- Proposed revision: Add a brief plain-language introduction such as that GMIC asks which component is still unresolved versus already learned, and that the equation quantifies that distinction.
- Status: `open`

### Comment 20

- Line: `175-194`
- Anchor text: `### TACTICS RWS`
- Type: `clarity`
- Comment: This section would be easier to scan with a short conceptual introduction before the mechanism details and equations.
- Proposed revision: Add a reader-friendly opening sentence explaining that TACTICS RWS makes two decisions adaptively: which component to explore and how strongly to explore it.
- Status: `open`

### Comment 21

- Line: `196-220`
- Anchor text: `### TACTICS TT-TS`
- Type: `clarity`
- Comment: TT-TS would benefit from a plain-language overview before the equations so readers can follow the idea without first decoding the notation.
- Proposed revision: Add a short introductory sentence explaining that TT-TS explores when two plausible posterior draws disagree, using disagreement as a proxy for uncertainty.
- Status: `open`

### Comment 22

- Line: `279-297`
- Anchor text: `## 2.3 Statistical analysis`
- Type: `clarity`
- Comment: The statistics section could also use a short readable introduction before naming the specific tests so non-specialist readers can understand the analysis plan at a high level.
- Proposed revision: Add a brief lead-in stating that the analysis compares methods within each library while controlling family-wise error across pairwise comparisons, and then introduce the repeated-measures ANOVA and Tukey HSD details.
- Status: `open`

### Comment 23

- Line: `226`
- Anchor text: `...the subject of the companion paper.`
- Type: `question`
- Comment: The reference to the companion paper needs a clear publication strategy and citation approach. This likely works best if the two papers are submitted at the same time, so the cross-reference is straightforward and does not point to an unavailable manuscript.
- Proposed revision: Decide how the companion paper will be referenced here, likely in coordination with simultaneous submission.
- Status: `open`

### Comment 24

- Line: `311`
- Anchor text: `![ROCS budget-sensitivity panels...`
- Type: `figure`
- Comment: This figure needs more information to stand on its own. It is not clear what the error bars represent, "library fraction" appears here before the text has established that terminology (the text refers to budget instead), and the y-axes are not aligned between the 2-component and 3-component panels.
- Proposed revision: Expand the caption or figure annotation to define the error bars, align the terminology with the main text (`budget` versus `library fraction`), and consider aligning the y-axes across the two panels for easier visual comparison.
- Status: `open`

### Comment 25

- Line: `304`
- Anchor text: `Across budgets of 1--5%, TACTICS beats Legacy...`
- Type: `structure`
- Comment: This statement should point the reader to the relevant figure.
- Proposed revision: Add an explicit reference to Figure 1 / `@fig-budget` in this sentence or the immediately following one.
- Status: `open`

### Comment 26

- Line: `315-316`
- Anchor text: `Best-TACTICS beats best-Legacy on 19 of 20...` / `The per-library Δ ranges...`
- Type: `clarity`
- Comment: It is not clear which figure or SI item supports these specific claims.
- Proposed revision: Add an explicit pointer to the relevant main-text figure and/or SI table where the 19-of-20 result and the per-library Δ range can be verified.
- Status: `open`

### Comment 27

- Line: `339-358`
- Anchor text: `## 3.3 TACTICS's lead over Legacy RWS...`
- Type: `structure`
- Comment: The added value of this section is not yet clear. It reads as if it repeats the same result as Section 3.2, but restated relative to the Legacy Greedy baseline. As written, Section 3.3 risks feeling like a replica rather than a distinct analysis.
- Proposed revision: Clarify the unique purpose of Section 3.3 at the start of the section, or tighten/merge it if the normalized-to-greedy view does not add a clearly different interpretive result from Section 3.2.
- Status: `open`

### Comment 28

- Line: `356-358`
- Anchor text: `![Stacked recovery-gain bars...` / `![Increase in recovery over Legacy Greedy...`
- Type: `figure`
- Comment: Figure 7 may be redundant. Its information appears to overlap strongly with Figure 6, where the arrows already communicate the same pattern.
- Proposed revision: Consider making Figure 7 a panel within Figure 6, or remove it entirely if it does not add information beyond what Figure 6 already shows.
- Status: `open`

### Comment 29

- Line: `356-360`
- Anchor text: `Figure 6 / Figure 7 context into the next figures`
- Type: `figure`
- Comment: Figures 8 and 9 would likely work better if merged with Figures 6 and 7 so TT-TS, TACTICS RWS, and Legacy RWS are shown together in one consolidated figure sequence. This would make comparison across the three methods easier and reduce the sense that the Results are repeating the same message across multiple separate figures.
- Proposed revision: Reorganize these figures into combined multi-panel figures that place TT-TS, TACTICS RWS, and Legacy RWS side by side, or otherwise consolidate the figure set to improve cross-method comparison and reduce repetition.
- Status: `open`

### Comment 30

- Line: `360-400`
- Anchor text: `## 3.5 ...`
- Type: `clarity`
- Comment: Section 3.5 needs clearer language about what exactly is being observed in the figures/results and why those observations show that the method is working as intended. Right now the interpretation feels under-explained relative to the mechanistic claim.
- Proposed revision: Strengthen the section's interpretive sentences so they explicitly state the observed pattern, then connect that pattern to the intended mechanism and explain why it supports the claim.
- Status: `open`
