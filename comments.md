# Comments on `manuscript.qmd`

Use one block per comment.
Record the current line number and a short anchor quote so the note still makes sense if the manuscript shifts.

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
