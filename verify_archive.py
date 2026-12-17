"""Check Prism's saved source and results without running the Kaggle notebook."""

import argparse
import ast
import base64
from collections import Counter
import csv
from hashlib import sha256
import json
import lzma
from pathlib import Path
from statistics import mean
import zlib


ROOT = Path(__file__).resolve().parent
KERNEL = ROOT / "submission"
EVIDENCE = ROOT / "research" / "evidence"


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def rows(name):
    with (EVIDENCE / name).open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def check(condition, message):
    if not condition:
        raise ValueError(message)


def notebook():
    receipt = read_json(ROOT / "receipt.json")
    meta_path = KERNEL / "kernel-metadata.json"
    check(sha256(meta_path.read_bytes()).hexdigest() == receipt["metadata_sha256"], "Metadata changed")
    meta = read_json(meta_path)
    check(meta["id"] == receipt["kernel"] and meta["competition_sources"] == [receipt["competition"]],
          "Unexpected notebook or competition")
    path = KERNEL / meta["code_file"]
    check(sha256(path.read_bytes()).hexdigest() == receipt["source_sha256"], "Notebook changed")
    return read_json(path)["cells"]


def cell_source(cell):
    """Return the stored Python body, including the compressed cells, without exec."""
    source = "".join(cell["source"])
    if "b85decode('" in source:
        tree = ast.parse(source)
        payload, = [node.args[0].value for node in ast.walk(tree)
                    if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute)
                    and node.func.attr == "b85decode" and isinstance(node.args[0], ast.Constant)]
        body = lzma.decompress(base64.b85decode(payload))
        check(sha256(body).hexdigest() in source, "Packed source checksum mismatch")
        return body.decode("utf-8")
    if "_E160_CELL35_Z =" in source:
        payload, = [ast.literal_eval(node.value) for node in ast.parse(source).body
                    if isinstance(node, ast.Assign) and node.targets[0].id == "_E160_CELL35_Z"]
        return zlib.decompress(base64.b64decode(payload)).decode("utf-8")
    return source


def verify_source(cells, receipt):
    preview = read_json(EVIDENCE / "preview.json")
    build = read_json(EVIDENCE / "preflight.json")
    check(receipt["source_sha256"] == build["notebook"] == preview["notebook"], "Source record mismatch")
    check(receipt["metadata_sha256"] == build["metadata"], "Metadata record mismatch")
    check(receipt["kaggle_download_sha256"] == preview["pulled"], "Download record mismatch")
    check(receipt["preview_sha256"] == preview["sha256"], "Output record mismatch")
    count = 0
    for number, cell in enumerate(cells):
        if cell["cell_type"] == "code":
            check(not cell.get("outputs"), f"Unexpected output in cell {number}")
            compile("".join(cell["source"]), f"cell {number}", "exec")
            compile(cell_source(cell), f"unpacked cell {number}", "exec")
            count += 1
    check(count == preview["matching_code_cells"] == build["code_cells"], "Code cell count mismatch")
    print(f"Verified notebook, metadata and {count} code cells")


def verify_scores(receipt):
    history = rows("submissions.csv")
    by_ref = {int(row["ref"]): row for row in history}
    scored = [row for row in history if row["private_mrr"]]
    check(len(history) == len(by_ref) == receipt["submissions"], "Submission count mismatch")
    check(len(scored) == receipt["scored"], "Score count mismatch")
    best = by_ref[receipt["ref"]]
    check(best["description"] == receipt["description"] and best["submitted_utc"] == receipt["submitted_at_utc"],
          "Submission identity mismatch")
    check(best["status"] == receipt["status"] == "COMPLETE", "Incomplete entry")
    for key in ("private_mrr", "public_mrr"):
        maximum = max(float(r[key]) for r in history if r[key])
        check(float(best[key]) == receipt[key] == maximum, f"Expected a highest score for {key}")
    print(f"Prism v{receipt['version']} led {len(scored)} scored entries at {best['private_mrr']} private MRR@25")
    for ref in receipt["selected_refs"]:
        print(f"Selected submission {ref} scored {by_ref[ref]['private_mrr']} privately")


def summarize():
    ranks = rows("panel-ranks.csv")
    panels = ("enveda", "mixed", "massbank")
    check(Counter(r["panel"] for r in ranks) == dict(zip(panels, [250, 61, 58])), "Panel sizes changed")
    estimates = read_json(EVIDENCE / "prism-estimate.json")

    def mrr(values):
        return mean(1 / v if v else 0 for v in values)

    print("\nDevelopment MRR@25                                      Correct counts")
    print("Method              Enveda     Mixed  MassBank    Pooled   @1   @5  @25")
    for method in list(ranks[0])[1:]:
        values = [int(row[method]) for row in ranks]
        check(all(0 <= v <= 25 for v in values), f"Invalid rank for {method}")
        scores = []
        for panel in panels:
            group = [int(row[method]) for row in ranks if row["panel"] == panel]
            scores.append(mrr(group))
            if method == "prism_estimate":
                expected = estimates[panel]["result"]
                check(abs(scores[-1] - expected["mrr_at_25"]) < 1e-12, f"Prism MRR differs on {panel}")
                for k in (1, 5, 25):
                    check(sum(0 < v <= k for v in group) == expected[f"top_{k}"], f"Top {k} differs on {panel}")
        counts = [sum(0 < v <= k for v in values) for k in (1, 5, 25)]
        print(f"{method:16}" + "".join(f"{s:10.5f}" for s in scores + [mrr(values)])
              + "".join(f"{n:5}" for n in counts))
    check(all(r["ions_plus"] == r["prism_estimate"] for r in ranks), "Prism and Ions Plus ranks differ")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--show-cell", type=int, help="Print a zero-based notebook cell, expanding packed Python")
    args = parser.parse_args()
    cells = notebook()
    if args.show_cell is not None:
        if not 0 <= args.show_cell < len(cells):
            parser.error("Cell number outside the archived notebook")
        print(cell_source(cells[args.show_cell]))
    else:
        receipt = read_json(ROOT / "receipt.json")
        verify_source(cells, receipt)
        verify_scores(receipt)
        summarize()
