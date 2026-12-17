<h1 id="prism--molecular-identification-from-tandem-mass-spectra">
  <picture>
    <source media="(max-width: 640px)" srcset="docs/prism-banner-mobile.svg">
    <img src="docs/prism-banner.svg" width="100%" alt="Prism · Molecular identification from tandem mass spectra">
  </picture>
</h1>

[Submission notebook](submission/casmi26-prism-dec14.ipynb) · [Research report](research/README.md) · [Score history](research/evidence/submissions.csv) · [Enveda CASMI 2026 on Kaggle](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra)

We built **Prism** at Aurentium Technologies for Enveda CASMI 2026. Given one or more tandem mass spectra (MS/MS) from an unknown molecule, Prism ranks up to 25 candidate structures. Our research focused on using fragmentation patterns to distinguish isomers, molecules that share a formula but differ in structure.

Prism v1 tied our best public score at **0.536**. When Kaggle released private scores, Prism led our 41 scored submissions at **0.381**. Our two [selected entries](receipt.json) for the final leaderboard, Ions Plus and Tandem, each scored **0.371** privately.

## Why we focused on isomers

Kaggle scored predictions by [mean reciprocal rank at 25](https://www.kaggle.com/code/metric/casmi-mean-reciprocal-rank) (MRR@25). Each molecule contributes 1 divided by the rank of its first correct match, or zero for a miss. Moving one correct answer from second to first adds as much to the total as recovering five missing answers at rank ten.

Our [audit of the San531 baseline](research/evidence/san531-ranks.json) found the correct structure in the top 25 for 341 of 369 molecules. It ranked first for 237. In **66 of the 67 cases** where the answer ranked second or third, the leading candidate shared its molecular formula. We used those cases to study when to change the first choice and when to preserve a strong library match.

## How Prism ranks candidates

<picture>
  <source media="(max-width: 640px)" srcset="docs/prism-pipeline-mobile.svg">
  <img src="docs/prism-pipeline.svg" alt="Prism retrieves candidate structures from MS/MS spectra, compares isomers with W3, reranks positions 2–25 with 12 models, and checks votes and chemical evidence before writing up to 25 ranked SMILES strings per molecule.">
</picture>

**Illustrative example.** The three candidates share the formula C₇H₈O. W3 moves anisole (B) ahead of *p*-cresol (A). The ensemble then moves benzyl alcohol (C) into second place. The final checks preserve the order **B, C, A**.

<details>
<summary>Ranking rules and implementation notes</summary>

1. **Retrieve candidates.** Prism uses precursor mass, reference spectra and structural analogues to build a shortlist. It compares observed fragments with model predictions for candidate structures.
2. **Compare isomers.** We integrated cosmorin’s W3 method into our Ions Plus pipeline. W3 combines the original rank with up to six model scores. It can promote a distinct structure with the same formula as the leader while preserving strong library matches.
3. **Refine the ranking.** A twelve-model ensemble reorders positions 2–25. The Ions rule can promote the runner-up if at least eight models favor it and it meets the score and library similarity thresholds. Related spectra help order lower-ranked structures.
4. **Check close alternatives.** Ions Plus looks for agreement from a second retrieval method before swapping isomers. For sodium salts, it checks the precursor mass and looks for peaks consistent with water loss from the corresponding free acid.

The [implementation notes](research/README.md#what-changed-in-prism) map each stage to its notebook cells and document the thresholds.

</details>

## Competition results

<picture>
  <source media="(max-width: 640px)" srcset="docs/score-history-mobile.svg">
  <img src="docs/score-history.svg" alt="Public and private MRR@25 across 41 scored submissions in chronological order. From the baseline to Prism v1 at entry 39, public MRR@25 rose from 0.156 to 0.536 (+0.380) and private MRR@25 from 0.168 to 0.381 (+0.213).">
</picture>

Our 11th scored entry, **V66AG**, made the largest public gain between [consecutive submissions](research/evidence/submissions.csv). Public MRR@25 rose by **0.186** (0.306 to 0.492) and private MRR@25 by **0.031** (0.325 to 0.356).

| Submission | Main experiment | Public MRR@25 | Private MRR@25 |
| --- | --- | ---: | ---: |
| Initial baseline | Precursor mass, fragment similarity and neutral losses | 0.156 | 0.168 |
| V66AG | Forward scoring with GLACIER and an ICEBERG fallback | 0.492 | 0.356 |
| San531 | Neural reranking of the first choice | 0.531 | 0.364 |
| San532 | Twelve-model ensemble for ranks 2–25 | 0.532 | 0.370 |
| Ions | Model voting, related spectra and sodium salt retrieval | 0.536 | 0.374 |
| Ions Plus | Additional checks on isomers and salts | 0.536 | 0.371 |
| Tandem | Learned comparison of the top two candidates | 0.528 | 0.371 |
| **Prism v1** | **Ions Plus with an early W3 isomer comparison** | **0.536** | **0.381** |

The [research report](research/README.md) also compares Accord, Cascade and the other ranking experiments.

## What validation revealed

Our [development panels](research/evidence/panels.json) covered **2,047 spectra from 369 molecules** across Enveda (250), mixed external sources (61) and MassBank (58). We removed matching identities from the reference libraries used in the audit. We reused these panels to tune our rules, which limits how well the results predict performance on new data.

| Comparison | Development result | Private score change |
| --- | --- | ---: |
| [Ions → Ions Plus](research/evidence/ions-plus-cohorts.csv) | Corrected 12 first choices without displacing a correct one. Seven corrections came from MassBank. | −0.003 |
| [Ions Plus → Prism](research/evidence/prism-estimate.json) | Changed seven first choices. The correct structure retained its rank on all 369 molecules. | +0.010 |

Prism and Ions Plus both scored **0.77572 MRR@25** in development. The Prism estimate used cached model predictions and recalculated rank weights. This approximate replay missed the improvement on the private split. In a follow-up study, we would reserve an entire spectral library until the rules are fixed to test whether gains transfer across sources.

## Verify the archive

With Python 3.12, run these commands from the repository root. The first verifies the notebook and metadata hashes, compiles all 44 code cells and recalculates development scores from [saved ranks](research/evidence/panel-ranks.csv). The second displays the W3 implementation. Both use only the standard library.

```sh
python3 verify_archive.py
python3 verify_archive.py --show-cell 39
```

<details>
<summary>Run the ranking tests and local scorer</summary>

In a virtual environment, install the [test dependencies](requirements-test.txt) and run the ten synthetic checks.

```sh
python3 -m pip install -r requirements-test.txt
python3 -m unittest -v test_prism
```

The [tests](test_prism.py) exercise the submitted functions with a controlled substitute for the external GLACIER scorer. To evaluate your own predictions against a prepared label file, see the [RDKit scorer](casmi_validation.py).

```sh
python3 casmi_validation.py score predictions.csv --labels labels.parquet
```

</details>

<details>
<summary>Run the visible Kaggle preview</summary>

1. Import the [archived notebook](submission/casmi26-prism-dec14.ipynb) into a new Kaggle notebook. Use a new notebook ID if uploading through the CLI.
2. Attach the competition, 24 datasets and notebook input listed in [kernel-metadata.json](submission/kernel-metadata.json). Select a Tesla T4 GPU and disable internet access.
3. Run all cells. The notebook writes `/kaggle/working/submission.csv` with one `molecule_id` per row and semicolon-separated structures in `smiles`.

The [recorded preview](research/evidence/preview.json) covered 400 IDs and ran the computationally intensive steps for 12 examples. Kaggle scored hidden spectra separately. The preview cannot reproduce those scores. This repository excludes raw spectra, labels and external datasets. Access to the original inputs may vary.

The notebook preserves the submitted bytes. Thirteen original cells lack IDs, so Jupyter may assign them when saving a copy. The [receipt](receipt.json) records both the uploaded and Kaggle-serialized hashes.

</details>

## Acknowledgments

Our work builds on [josepedrosolano’s V66AG](https://www.kaggle.com/code/josepedrosolano/casmi26-v66ag), [jnliang’s E160 and STRAT](https://www.kaggle.com/code/jnliang/casmi-e160-0524-strat-keep1-6p-h1n1), [yunlong’s analogue search](https://www.kaggle.com/code/yunlong/casmi26-v111-v524-nb12), [sanpier’s neural reranking](https://www.kaggle.com/code/sanpier/casmi26-lb-0-531-neural-rank-1-swap) and [cosmorin’s Iter17 ensemble](https://www.kaggle.com/code/cosmorin/how-to-reach-silver-casmi26-0-532-reproduction).

Prism incorporates [cosmorin’s W3 implementation](https://www.kaggle.com/code/cosmorin/how-to-reach-0-535-in-casmi26-complete-w3-code), based on [Khang Truong’s method](https://github.com/khangtruong-ui/enveda-casmi-2026) and [ahmedberatozer’s GLACIER fusion](https://www.kaggle.com/datasets/ahmedberatozer/casmi26-glacier). The [input manifest](submission/kernel-metadata.json) lists all data and model providers.
