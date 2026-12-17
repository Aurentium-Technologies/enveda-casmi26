"""Prepare and score the Enveda natural-product benchmark with identity exclusions."""

import argparse
from collections import Counter
import csv
from functools import lru_cache
from hashlib import file_digest
import json
from pathlib import Path
import re

import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem.MolStandardize import rdMolStandardize


PANEL_SOURCE = "enveda-np-examples"
RDKIT_VERSION = "2026.03.3"
QUERY_FIELDS = (
    "ms2_mzs",
    "ms2_normalized_intensities",
    "base_peak_intensity",
    "adduct",
    "ionization_mode",
    "instrument_type",
    "precursor_mz",
    "collision_energy_ev",
    "collision_energy_orig",
    "collision_energy_orig_units",
)
ELEMENT = re.compile(r"([A-Z][a-z]?)([0-9]*)")
TAUTOMERS = rdMolStandardize.TautomerEnumerator()


@lru_cache(maxsize=50_000)
def metric_key(smiles):
    if not isinstance(smiles, str):
        return None
    try:
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return None
        Chem.RemoveStereochemistry(mol)
        key = Chem.MolToInchiKey(TAUTOMERS.Canonicalize(mol))
        return key[:14] or None
    except (ValueError, RuntimeError, TypeError):
        return None


@lru_cache(maxsize=50_000)
def heavy_atoms(smiles):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    return tuple(sorted(Counter(atom.GetSymbol() for atom in mol.GetAtoms() if atom.GetAtomicNum() != 1).items()))


@lru_cache(maxsize=160_000)
def formula_atoms(formula):
    if not formula:
        return None
    body = re.sub(r"[+-][0-9]*$", "", formula)
    counts = Counter()
    consumed = 0
    for token in ELEMENT.finditer(body):
        if token.start() != consumed:
            return None
        element, count = token.groups()
        if element not in ("H", "D", "T"):
            counts[element] += int(count or 1)
        consumed = token.end()
    return tuple(sorted(counts.items())) if consumed == len(body) else None


def read_panel(train):
    rows = []
    for index in range(train.num_row_groups):
        sources = train.read_row_group(index, columns=["ingest_lib"])["ingest_lib"]
        mask = pc.equal(sources, PANEL_SOURCE)
        if pc.any(mask).as_py():
            records = train.read_row_group(
                index, columns=[*QUERY_FIELDS, "normalized_smiles", "inchikey14"]
            )
            rows.extend(records.filter(mask).to_pylist())
    if not rows:
        raise ValueError(f"The reference file has no {PANEL_SOURCE} spectra")
    return rows


def identity_exclusions(train, labels, raw_gold):
    gold = set(labels)
    compositions = {heavy_atoms(smiles) for smiles in labels.values()}
    candidates = set()
    counts = Counter()
    for batch in train.iter_batches(columns=["normalized_smiles", "inchikey14", "molecular_formula"]):
        raw_keys = batch.column("inchikey14").to_pylist()
        counts.update(raw_keys)
        for key, smiles, formula in zip(
            raw_keys,
            batch.column("normalized_smiles").to_pylist(),
            batch.column("molecular_formula").to_pylist(),
            strict=True,
        ):
            if key and smiles and key not in raw_gold:
                composition = formula_atoms(formula)
                if composition is None or composition in compositions:
                    candidates.add((key, smiles))
    print(f"Checking {len(candidates):,} reference structures for metric aliases", flush=True)
    aliases = {raw for raw, smiles in candidates if metric_key(smiles) in gold}
    excluded = raw_gold | aliases
    return excluded, {
        "gold_raw_keys": len(raw_gold),
        "additional_metric_aliases": len(aliases),
        "structures_checked_for_aliases": len(candidates),
        "excluded_reference_spectra": sum(counts[key] for key in excluded),
    }


def digest(path):
    with path.open("rb") as handle:
        return file_digest(handle, "sha256").hexdigest()


def prepare(train_path, output_dir, panel_only=False):
    train = pq.ParquetFile(train_path)
    labels = {}
    raw_gold = set()
    identifiers = {}
    queries = []
    for index, row in enumerate(read_panel(train), start=1):
        smiles = row["normalized_smiles"]
        key = metric_key(smiles)
        if not key or not row["inchikey14"]:
            raise ValueError("A gold spectrum has no valid molecule identity")
        labels.setdefault(key, smiles)
        raw_gold.add(row["inchikey14"])
        if key not in identifiers:
            identifiers[key] = f"panel_{len(identifiers) + 1:04d}"
        queries.append({
            "molecule_id": identifiers[key],
            "spectrum_id": f"panel_spectrum_{index:05d}",
            **{field: row[field] for field in QUERY_FIELDS},
        })
    print(f"Found {len(queries):,} spectra for {len(labels):,} metric identities", flush=True)
    output_dir.mkdir(parents=True, exist_ok=True)
    query_file = output_dir / "queries.parquet"
    label_file = output_dir / "labels.parquet"
    raw_keys_file = output_dir / "panel_inchikey14.txt"
    fields = [pa.field("molecule_id", pa.string()), pa.field("spectrum_id", pa.string())]
    fields.extend(train.schema_arrow.field(name) for name in QUERY_FIELDS)
    pq.write_table(pa.Table.from_pylist(queries, schema=pa.schema(fields)), query_file)
    pq.write_table(pa.Table.from_pylist([
        {"molecule_id": identifiers[key], "smiles": smiles, "metric_key": key}
        for key, smiles in labels.items()
    ]), label_file)
    raw_keys_file.write_text("\n".join(sorted(raw_gold)) + "\n", encoding="utf-8")
    manifest = {
        "source": PANEL_SOURCE,
        "train_spectra": train.metadata.num_rows,
        "query_spectra": len(queries),
        "query_molecules": len(labels),
        "metric_rdkit": RDKIT_VERSION,
        "sha256": {path.name: digest(path) for path in (query_file, label_file, raw_keys_file)},
    }
    (output_dir / "panel.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    if panel_only:
        return manifest
    exclusions, counts = identity_exclusions(train, labels, raw_gold)
    exclusion_file = output_dir / "excluded_inchikey14.txt"
    exclusion_file.write_text("\n".join(sorted(exclusions)) + "\n", encoding="utf-8")
    manifest.update(counts)
    manifest["sha256"][exclusion_file.name] = digest(exclusion_file)
    (output_dir / "split.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return manifest


def score(labels_path, predictions_path):
    labels = {
        row["molecule_id"]: (row["metric_key"], heavy_atoms(row["smiles"]))
        for row in pq.read_table(labels_path, columns=["molecule_id", "metric_key", "smiles"]).to_pylist()
    }
    ranks = {}
    with predictions_path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        if not {"molecule_id", "smiles"}.issubset(reader.fieldnames or []):
            raise ValueError("Predictions require molecule_id and smiles columns")
        for row in reader:
            identifier = row["molecule_id"]
            if identifier not in labels or identifier in ranks:
                raise ValueError(f"Unexpected or duplicate molecule {identifier}")
            guesses = [item.strip() for item in (row["smiles"] or "").split(";") if item.strip()]
            if not 1 <= len(guesses) <= 25:
                raise ValueError(f"Expected 1 to 25 guesses for {identifier}")
            gold_key, gold_composition = labels[identifier]
            ranks[identifier] = next(
                (
                    rank for rank, guess in enumerate(guesses, 1)
                    if heavy_atoms(guess) == gold_composition and metric_key(guess) == gold_key
                ),
                0,
            )
    if ranks.keys() != labels.keys() or not labels:
        raise ValueError("Predictions do not cover every benchmark molecule")
    return {
        "molecules": len(ranks),
        "mrr_at_25": sum(1 / rank for rank in ranks.values() if rank) / len(ranks),
        "top_1": sum(rank == 1 for rank in ranks.values()),
        "top_5": sum(0 < rank <= 5 for rank in ranks.values()),
        "top_25": sum(rank > 0 for rank in ranks.values()),
    }


def main():
    if rdBase.rdkitVersion != RDKIT_VERSION:
        raise RuntimeError(f"Install RDKit {RDKIT_VERSION} for scoring parity, found {rdBase.rdkitVersion}")
    RDLogger.DisableLog("rdApp.*")
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="action", required=True)
    prep = commands.add_parser("prepare", help="Build the query file and identity exclusion set")
    prep.add_argument("--train", type=Path, default=Path("data/train.parquet"))
    prep.add_argument("--output", type=Path, default=Path("outputs/identity-holdout"))
    prep.add_argument("--panel-only", action="store_true", help="Write query and gold files without scanning for aliases")
    evaluate = commands.add_parser("score", help="Score predictions using Kaggle's identity rule")
    evaluate.add_argument("predictions", type=Path)
    evaluate.add_argument("--labels", type=Path, default=Path("outputs/identity-holdout/labels.parquet"))
    args = parser.parse_args()
    result = (
        prepare(args.train, args.output, args.panel_only)
        if args.action == "prepare" else score(args.labels, args.predictions)
    )
    print(json.dumps(result, indent=2), flush=True)


if __name__ == "__main__":
    main()
