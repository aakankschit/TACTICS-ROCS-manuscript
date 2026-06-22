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
