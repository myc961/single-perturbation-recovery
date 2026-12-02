"""Verify the released fold manifests, without third-party packages or network access."""
import argparse
import csv
import gzip
import hashlib
import json
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FOLDS = {
    "GSE90063_Stat3", "GSE211862_Ascl1", "GSE211862_Hnf1a",
    "GSE211862_Myod1", "GSE211862_Pou5f1",
}
ROLES = {"train", "validation", "paired_test", "target_pool", "other_test"}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    sha = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            sha.update(chunk)
    return sha.hexdigest()


def checked_path(entry):
    path = ROOT / entry["path"]
    require(digest(path) == entry["sha256"], f"{entry['path']}: SHA-256 mismatch")
    return path


def read_table(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", newline="", encoding="utf-8") as file:
        return list(csv.DictReader(file, delimiter="\t"))


def verify_raw_files(datasets, directories):
    for ds in datasets.values():
        for record in ds["files"]:
            name = record["filename"]
            path = next((d / name for d in directories if (d / name).is_file()), None)
            require(path is not None, f"Missing source file {name}")
            require(path.stat().st_size == record["bytes"], f"{name}: size mismatch")
            require(digest(path) == record["sha256"], f"{name}: SHA-256 mismatch")
            print(f"OK  {name}")


def verify_fold(fold, entry, source):
    cells = read_table(checked_path(entry["splits"]))
    panel = read_table(checked_path(entry["panel"]))
    dataset = entry["dataset"]
    target = entry["target"]

    def check(ok, message):
        require(ok, f"{fold}: {message}")

    check(fold == f"{dataset}_{target}", "wrong dataset or target")
    barcodes = [r["cell_id"] for r in cells]
    positions = [int(r["source_row"]) for r in cells]
    check(len(barcodes) == len(set(barcodes)) and all(barcodes), "invalid cell IDs")
    check(positions == sorted(set(positions)), "duplicate or unordered source positions")
    check(all(0 <= p < source["raw_cells"] for p in positions), "source position out of bounds")
    check(all(int(r["cohort_row"]) == i for i, r in enumerate(cells)), "cohort order mismatch")
    check(all(r["fold"] == fold and r["dataset"] == dataset and r["capture"] and r["condition"]
              for r in cells), "missing or inconsistent cell annotations")

    zero = Counter(r["zero_role"] for r in cells)
    few = Counter(r["few10_role"] for r in cells)
    check(set(zero) == ROLES and set(few) == ROLES, "invalid or missing role")
    changed = [r for r in cells if r["zero_role"] != r["few10_role"]]
    check(all((r["zero_role"], r["few10_role"]) == ("target_pool", "train")
              for r in changed), "budgets differ outside the added target cells")
    hidden = [r for r in cells if r["condition"] == target]
    check(all((r["zero_role"] in {"paired_test", "target_pool"}) == (r["condition"] == target)
              for r in cells), "target-only cells assigned outside the zero-budget test and pool")
    control_captures = {r["capture"] for r in cells if r["condition"] == "control" and r["zero_role"] == "train"}
    test_captures = {r["capture"] for r in hidden if r["zero_role"] == "paired_test"}
    check(test_captures <= control_captures, "missing same-capture training control")
    if dataset == "GSE90063":
        group_sizes = Counter(r["capture"] for r in hidden)
        pool_sizes = Counter(r["capture"] for r in hidden if r["zero_role"] == "target_pool")
        added_sizes = Counter(r["capture"] for r in changed)
        for capture, n in group_sizes.items():
            pool_size = int(0.7 * n)
            check(pool_sizes[capture] == pool_size and added_sizes[capture] == max(1, int(0.1 * pool_size)),
                  f"incorrect target budget in {capture}")
    else:
        ranked = sorted(hidden, key=lambda r: hashlib.sha256(("20261201|" + r["cell_id"]).encode()).digest())
        cutoff = max(1, round(0.3 * len(ranked)))
        check(all(r["zero_role"] == "paired_test" for r in ranked[:cutoff]), "barcode-ranked test mismatch")
        pool = ranked[cutoff:]
        check(all(r["zero_role"] == "target_pool" for r in pool), "barcode-ranked pool mismatch")
        added_count = max(1, round(0.1 * len(pool)))
        check({r["cell_id"] for r in pool[:added_count]} == {r["cell_id"] for r in changed},
              "barcode-ranked calibration membership mismatch")

    gene_positions = [int(r["source_gene_index"]) for r in panel]
    check(len(panel) == 2000, "wrong panel size")
    check(all(int(r["panel_index"]) == i and r["gene_symbol"] for i, r in enumerate(panel)),
          "invalid panel gene or order")
    check(len(set(gene_positions)) == len(panel) and all(0 <= p < source["raw_genes"] for p in gene_positions),
          "duplicate or out-of-bounds source gene")
    measured = {
        "source_cells": len(cells), "hidden_all": len(hidden), "test": zero["paired_test"],
        "pool": zero["target_pool"], "added": len(changed), "train_zero": zero["train"],
        "train_few": few["train"], "val": zero["validation"], "other_test": zero["other_test"],
        "batch_count": len({r["capture"] for r in cells}), "genes": len(panel),
    }
    check(measured == entry["counts"], f"count mismatch: {measured}")
    check(measured["source_cells"] == source["retained_cells"], "cohort size mismatch")
    print(f"OK  {fold:<18} cells={len(cells)}  genes={len(panel)}"
          f"  paired_test={measured['test']}  few10_added={len(changed)}")
    return [(r["source_row"], r["cell_id"], r["capture"], r["condition"]) for r in cells]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw-dir", type=Path, action="append", default=[], metavar="DIR",
                        help="also check all five GEO input files, searching each supplied directory by filename")
    args = parser.parse_args()
    manifest = json.loads((ROOT / "protocol/manifest.json").read_text(encoding="utf-8"))
    require(manifest["schema_version"] == 1 and set(manifest["folds"]) == FOLDS, "unexpected fold manifest")
    sources = json.loads(checked_path(manifest["sources"]).read_text(encoding="utf-8"))
    cohorts = {}
    for fold, entry in manifest["folds"].items():
        ds = entry["dataset"]
        cohort = verify_fold(fold, entry, sources[ds])
        if ds in cohorts:
            require(cohort == cohorts[ds], f"{fold}: cohort differs between folds for {ds}")
        else:
            cohorts[ds] = cohort
    if args.raw_dir:
        verify_raw_files(sources, args.raw_dir)
    print(f"Verified {len(manifest['folds'])} target folds from {len(cohorts)} GEO studies.")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, KeyError, TypeError, csv.Error, EOFError) as exc:
        sys.exit(f"Verification failed: {exc}")
