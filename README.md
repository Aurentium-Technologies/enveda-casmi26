# Enveda CASMI 2026 · Prism

**Prism v1 scored 0.381 private and 0.536 public MRR@25.** It earned the highest private score among Aurentium Technologies’ 41 scored submissions to the [Enveda CASMI molecule identification competition](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra). It tied Ions and Ions Plus for our best public score.

Kaggle lists Ions Plus and Tandem as the two entries selected for the final leaderboard. Both scored **0.371** privately. This archive preserves our best individual submission, identified after the private scores became available.

| Artifact | What it contains |
| --- | --- |
| [Prism v1 notebook](submission/casmi26-prism-dec14.ipynb) | The original source uploaded for [Kaggle submission 59890305](https://www.kaggle.com/code/aurentium/casmi26-prism-dec14/versions/1) |
| [Kaggle metadata](submission/kernel-metadata.json) | The competition, 24 datasets, one notebook input and GPU settings |
| [Submission receipt](receipt.json) | Scores, selected entry IDs, timestamp and source hashes checked on 17 December 2026 |
| [Research notes](research/README.md) | How the ranker evolved, validation results and what transferred to the private split |
| [Kaggle score history](research/evidence/submissions.csv) | All 42 records, including one without reported scores |

## How Prism works

The notebook ranks up to 25 candidate structures per molecule from tandem mass spectra. It combines library retrieval, candidate generation and predicted spectra. Prism adds one step to our Ions Plus pipeline. Before later ranking passes, it compares candidates with the same molecular formula using up to six scorers. A new first choice must be a distinct chemical identity. Strong library matches and a protected set of positive-mode queries keep their first choices at this step.

Later passes rerank the remaining candidates with a twelve-model ensemble, use similar spectra to refine the order, and check same-formula alternatives and sodium salts. The [research notes](research/README.md#what-changed-in-prism) map these steps to the notebook cells.

## Verify and inspect locally

Run these commands with Python 3.12. They use only the standard library. The first checks the source and metadata hashes, compiles the code cells, checks the archived scores and recalculates the development table. The second prints a decoded cell without executing it.

```sh
python3 verify_archive.py
python3 verify_archive.py --show-cell 44
```

For the ten synthetic checks of formula matching, voting thresholds, identity protection and salt placement, install the [test dependencies](requirements-test.txt) in a virtual environment.

```sh
python3 -m pip install -r requirements-test.txt
python3 -m unittest -v test_prism
```

The tests exercise functions from the archived notebook. They substitute a controlled ranking for the external GLACIER scorer. The [local scorer](casmi_validation.py) can also evaluate a prediction CSV against a separately prepared label file.

## Run the visible Kaggle preview

1. Import the notebook into a new private Kaggle notebook, or copy [the original on Kaggle](https://www.kaggle.com/code/aurentium/casmi26-prism-dec14) if you have access.
2. Attach the sources in [kernel-metadata.json](submission/kernel-metadata.json). Use a Tesla T4 GPU and disable internet access. The metadata retains the original notebook ID, so use a new ID for any new upload.
3. Run all cells. The final file is `/kaggle/working/submission.csv`, with `molecule_id` and semicolon-separated `smiles`. The [recorded preview](research/evidence/preview.json) covered 400 IDs and ran the expensive ranking steps for 12 examples.

Kaggle evaluated the hidden spectra in a separate rerun. The visible preview cannot reproduce the hidden scores. The archive excludes raw competition files, panel labels, external dataset downloads and the preview CSV. Input availability and versions can change.

The archived notebook matches the uploaded bytes. A fresh Kaggle download matched all 44 code cells and both Markdown cells after joining source lines. Kaggle serializes the JSON differently, so the [receipt](receipt.json) records both hashes. Thirteen original cells lack cell IDs. Jupyter validators may warn or add IDs when saving a copy.

## Credits

The retrieval and ranking stack builds on [josepedrosolano’s V66AG](https://www.kaggle.com/code/josepedrosolano/casmi26-v66ag), [jnliang’s E160 and STRAT](https://www.kaggle.com/code/jnliang/casmi-e160-0524-strat-keep1-6p-h1n1), [yunlong’s analogue settings](https://www.kaggle.com/code/yunlong/casmi26-v111-v524-nb12), the [San531 neural swap](https://www.kaggle.com/code/sanpier/casmi26-lb-0-531-neural-rank-1-swap) and [cosmorin’s Iter17 ensemble](https://www.kaggle.com/code/cosmorin/casmi26-0531-iter17-r225-keep1).

Prism uses [cosmorin’s W3 integration](https://www.kaggle.com/code/cosmorin/how-to-reach-0-535-in-casmi26-w3-rule-full-code), based on [Khang Truong’s method](https://github.com/khangtruong-ui/enveda-casmi-2026), with [ahmedberatozer’s GLACIER fusion](https://www.kaggle.com/datasets/ahmedberatozer/casmi26-glacier). The notebook retains upstream comments and an embedded analogue ranker. The metadata names the other input providers.
