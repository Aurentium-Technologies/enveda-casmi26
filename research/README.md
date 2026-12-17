# Ranking experiments and final scores

**Prism beat its parent Ions Plus by 0.010 on the private split.** Both earned 0.536 publicly. Their saved development rankings also put the correct answer in the same position on every molecule. The public tie and the local comparison gave us no basis for predicting the private gap.

## What Kaggle measured

The [competition metric](https://www.kaggle.com/code/metric/casmi-mean-reciprocal-rank) rewards the first matching structure in a list of up to 25 guesses. A match at rank two contributes 0.5, a match at rank five contributes 0.2, and a miss contributes zero. MRR@25 averages these contributions across molecules.

| Entry | Kaggle ID | Public | Private | Development | Correct first / 369 |
| --- | ---: | ---: | ---: | ---: | ---: |
| **Prism v1** | **59890305** | **0.536** | **0.381** | 0.77572¹ | 251 |
| Accord | 59792511 | 0.518 | 0.379 | 0.77443 | 251 |
| Cascade | 59890352 | 0.533 | 0.378 | 0.78205 | 251 |
| Accord Plus | 59798509 | 0.518 | 0.375 | 0.79771 | 262 |
| Ions | 59792522 | 0.536 | 0.374 | 0.75109 | 239 |
| Ions Plus · selected | 59835693 | 0.536 | 0.371 | 0.77572 | 251 |
| Tandem · selected | 59871661 | 0.528 | 0.371 | 0.79469² | 265 |
| San532 | 59679943 | 0.532 | 0.370 | 0.74480 | 237 |
| San531 | 59513842 | 0.531 | 0.364 | 0.74236 | 237 |

¹ Prism uses an approximate offline replay with cached predictions. ² Tandem uses predictions with each data source held out in turn. All development scores use the same repeatedly studied molecules.

Kaggle returned [42 submissions](evidence/submissions.csv) on 17 December 2026. One entry (59294386) had blank score fields. Cascade appeared twice (59890352 and 59890354) with the same source and scores. The [receipt](../receipt.json) records the two IDs returned by Kaggle’s selected-submissions filter. Figures above use Kaggle’s displayed precision. Earlier scores in submission descriptions refer to the experiments’ starting points.

## Why we focused on ranking

The [San531 audit](evidence/san531-ranks.json) found the answer in the top 25 for 341 of 369 molecules. In 67 cases it was second or third. In 66 of those 67 cases, the first choice had the correct molecular formula. The candidate generator had often found the right molecule and placed a different isomer ahead of it.

Retrieval still mattered. Of 28 misses, 21 answers were absent from every candidate pool we recorded. The Ions stage added seven top-25 hits on MassBank. Across the panels, coverage rose from 341 to 348 and stayed there for the later variants in the table.

## What changed in Prism

The [build record](evidence/preflight.json) pins Ions Plus and the W3 source by SHA-256. Removing the W3 cell from Prism leaves all 43 Ions Plus code cells intact. Run `python3 verify_archive.py --show-cell 39` from the repository root to inspect the added cell. Cell numbers count from zero and include Markdown.

| Cells | Ranking decision |
| --- | --- |
| 2–37 | Generate structures using mass, library spectra, analogue search and candidate rankers. E160 exports six sets of per-candidate scores. |
| 38–39 | W3 combines standardized reciprocal ranks with up to six standardized model scores. The model weights sum to three. A proposed winner must match the leading formula and have a different canonical identity. W3 skips library similarity of 0.825 or higher and a positive-only group whose leader survived the external library pass. |
| 40–41 | STRAT restores earlier lists for the protected group. The San531 neural rule can then change the leading isomer on qualifying lists. |
| 42 | Iter17 keeps the first candidate fixed and reranks positions 2–25. For one-based rank r it uses −log(r) + 0.31 × ensemble signal. The cell also records model votes for close challengers. |
| 43 | Ions requires 8 of 12 votes, a margin of at least −0.25 and library similarity below 0.80 to promote a same-formula runner-up. It uses spectral neighbors to refine lower ranks and searches for sodium salts. |
| 44–45 | Ions Plus protects documented structures, checks the second retrieval engine and tests salt evidence. The last cell records the output checksum. |

In the [Prism estimate](evidence/prism-estimate.json), W3 promoted 12 candidates before downstream stages. Compared with Ions Plus, the final lists changed on 15 molecules and the first guess changed on seven. None of those changes moved a correct answer. This replay reused per-structure neural scores and recalculated positional weights. A CPU control differed on one first choice out of 369, with the target absent in both lists. Exact reproduction of the hidden GPU run remains unavailable.

## Development design and limits

The [panel manifest](evidence/panels.json) records reference exclusions and fingerprints for each panel. We filtered matching identities out of the spectral reference sources used for the audit. This does not establish whether an external pretrained model had encountered a molecule.

| Development panel | Molecules | Spectra | Ions | Ions Plus | Prism estimate |
| --- | ---: | ---: | ---: | ---: | ---: |
| Enveda natural products | 250 | 1,184 | 0.87514 | 0.87714 | 0.87714 |
| Mixed external sources | 61 | 76 | 0.43040 | 0.46319 | 0.46319 |
| MassBank | 58 | 787 | 0.55366 | 0.66725 | 0.66725 |
| Pooled by molecule | 369 | 2,047 | 0.75109 | 0.77572 | 0.77572 |

Enveda contributed 250 of 369 molecules. We reused these panels to choose features, thresholds and variants. Pooling them gave Enveda most of the influence on the result. Several experiments illustrate how this affected decisions.

- **Isomer and salt checks.** Ions Plus corrected 12 first guesses and displaced none, including seven corrections on MassBank. All 12 came from [cases with missing or zero article and patent counts](evidence/ions-plus-cohorts.csv). On the separate Accord branch, the same checks gained 0.05301 in that group. [Excluding the seven sodium salts](evidence/accord-plus-sensitivity.csv) reduced the gain to 0.01935. Both Plus variants scored lower privately than their parents.
- **Learned first-choice swaps.** Tandem combined logistic regression with 20 fits using random same-formula distractors. With sources held out it corrected 15 first guesses, 13 from Enveda, and displaced one. With scaffold folds it scored 0.79604. It tied Ions Plus privately. The [paired comparisons](evidence/pair-comparisons.csv) for hard-negative mining, spectral augmentation and embedding-space SMOTE all included zero in their 95% scaffold bootstrap intervals against the plain classifier. The [eight additional scaffold assignments](evidence/pair-sensitivity.csv) show how sensitive these small changes were to the split.
- **Ranks below first.** Cascade combined two retrieval rankings with GLACIER within formula groups at ranks 2–10. At weight 0.20 it improved 23 target ranks and hurt two. [Five tested weights](evidence/cascade-sensitivity.csv) all improved local MRR on every panel. Cascade gained 0.007 privately over Ions Plus and trailed Prism by 0.003.

For a future experiment, reserve a new source before tuning and score it once after freezing the decision rules. Report first-choice changes and candidate coverage separately. These checks would help distinguish a better ordering from a newly retrieved answer.

## Recalculate the comparisons

Run `python3 verify_archive.py` at the repository root. Each row of [panel-ranks.csv](evidence/panel-ranks.csv) represents one development molecule. Columns record the first matching rank for each experiment, with zero for a miss. Tandem columns apply the saved out-of-fold swap decisions to the original Ions Plus ranks. The other columns come from scoring saved predictions with [casmi_validation.py](../casmi_validation.py) and RDKit 2026.03.3. The table contains no spectra, structures or answer keys.
