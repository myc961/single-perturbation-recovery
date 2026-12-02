"""Calculate SAMS-VAE's four test ATE metrics from the released paired-test effects.

Run python results/score_sams_ate.py to print TSV, or add
--output results/sams_ate_test.tsv to write a UTF-8 file with LF line endings.
Uses the Python 3 standard library.
"""

import argparse
import csv
import gzip
import hashlib
import json
import sys
from collections import defaultdict
from pathlib import Path

from verify_reevaluation import REFERENCES, RESULTS, TARGETS, load_vectors, read_table, score


FOLLOWUP = {
    "CellCap", "CRADLE-VAE", "Janossy Pooling", "NAM", "PerturBench LatentAdditive",
    "SAMS-VAE", "scDisInFact", "scLAMBDA", "Scouter", "Set Transformer",
}
ROLES = {
    **dict.fromkeys(FOLLOWUP, "followup_fit"),
    **dict.fromkeys(REFERENCES, "reused_reference"),
    **dict.fromkeys(("TrainMean", "PartnerSubtraction", "ObservedFewMean"), "followup_baseline"),
    **dict.fromkeys(("Zero", "TripleMinusPair", "TripleCorrection"), "additional_baseline"),
}
PAIRS = [
    (budget, method)
    for budget in ("zero", "few10")
    for method in sorted(ROLES, key=str.casefold)
    if method != "ObservedFewMean" or budget == "few10"
]
FIELDS = (
    "dataset", "budget", "method", "run_role", "n_targets", "n_genes_per_target",
    "ATE_pearsonr-test", "ATE_r2-test", "ATE_pearsonr_top20-test", "ATE_r2_top20-test",
)


def evaluation_rows():
    rows = read_table(RESULTS / "reevaluation.tsv")
    rows.extend(read_table(RESULTS / "baselines.tsv"))
    groups = defaultdict(dict)
    for row in rows:
        target = (row["dataset"], row["target"])
        pair = (row["budget"], row["method"])
        if ROLES.get(row["method"]) != row["run_role"] or pair in groups[target]:
            raise ValueError(f"{target} {pair}: unexpected role or duplicate evaluation")
        groups[target][pair] = row
    if set(groups) != TARGETS or any(set(group) != set(PAIRS) for group in groups.values()):
        raise ValueError(f"Expected all {len(PAIRS)} eligible budget/method pairs for each released target")
    return groups


def load_target(entry, fold, rows, dataset_symbols):
    """Link each archived vector row to its source gene via its frozen target panel."""
    label = entry["file"]
    panel_path = RESULTS.parent / fold["panel"]["path"]
    if hashlib.sha256(panel_path.read_bytes()).hexdigest() != fold["panel"]["sha256"]:
        raise ValueError(f"{panel_path.name}: panel SHA-256 mismatch")
    panel = read_table(panel_path)
    counts = fold["counts"]
    if len(panel) != counts["genes"] or len(panel) != int(entry["genes"]):
        raise ValueError(f"{label}: inconsistent panel length")

    columns = {}
    for pair, row in rows.items():
        added = counts["added"] if row["budget"] == "few10" else 0
        if (int(row["genes"]) != len(panel) or int(row["test_cells"]) != counts["test"]
                or int(row["target_train_cells"]) != added):
            raise ValueError(f"{label} {pair}: inconsistent panel, test set or training budget")
        columns[pair] = row["vector_column"]
    if len(set(columns.values())) != len(columns):
        raise ValueError(f"{label}: duplicate prediction column")
    # The shared loader verifies the compressed SHA-256, vector row indices and finite values.
    vectors = load_vectors(entry, columns.values())
    positions = {}
    with gzip.open(RESULTS / "vectors" / label, "rt", encoding="utf-8", newline="") as stream:
        vector_rows = csv.DictReader(stream, delimiter="\t")
        for i, (p, v) in enumerate(zip(panel, vector_rows)):
            source_id = int(p["source_gene_index"])
            symbol = p["gene_symbol"]
            if (int(p["panel_index"]) != i or symbol != v["gene_symbol"]
                    or source_id < 0 or source_id in positions):
                raise ValueError(f"{label}: vector/panel mismatch at index {i}")
            if dataset_symbols.setdefault(source_id, symbol) != symbol:
                raise ValueError(f"{label}: inconsistent symbol for source gene {source_id}")
            positions[source_id] = i
    return positions, vectors["observed_effect"], {p: vectors[c] for p, c in columns.items()}


def score_dataset(dataset, targets):
    shared = sorted(set.intersection(*(set(positions) for positions, _, _ in targets)))
    if len(shared) < 20:
        raise ValueError(f"{dataset}: fewer than 20 source genes in common")

    observed, observed_top = [], []
    predicted = {pair: [] for pair in PAIRS}
    predicted_top = {pair: [] for pair in PAIRS}
    for positions, truth, estimates in targets:
        indices = [positions[g] for g in shared]
        ranked = sorted(indices, key=lambda i: abs(truth[i]), reverse=True)
        # A strict boundary gives the same selected set as the authors' np.argpartition.
        if len(ranked) > 20 and abs(truth[ranked[19]]) == abs(truth[ranked[20]]):
            raise ValueError(f"{dataset}: tied absolute effects at the top-20 boundary")
        top = ranked[:20]
        observed.extend(truth[i] for i in indices)
        observed_top.extend(truth[i] for i in top)
        for pair, values in estimates.items():
            predicted[pair].extend(values[i] for i in indices)
            predicted_top[pair].extend(values[i] for i in top)

    for budget, method in PAIRS:
        pair = (budget, method)
        all_scores = score(observed, predicted[pair])
        top_scores = score(observed_top, predicted_top[pair])
        yield (dataset, budget, method, ROLES[method], len(targets), len(shared),
               all_scores["pearson"], all_scores["r2"], top_scores["pearson"], top_scores["r2"])


def calculate():
    groups = evaluation_rows()
    entries = read_table(RESULTS / "vectors" / "manifest.tsv")
    folds = json.loads((RESULTS.parent / "protocol/manifest.json").read_text(encoding="utf-8"))["folds"]
    if (len(entries) != len(TARGETS) or {(e["dataset"], e["target"]) for e in entries} != TARGETS
            or set(folds) != {f"{d}_{t}" for d, t in TARGETS}):
        raise ValueError("Unexpected vector or panel manifest target coverage")
    targets = defaultdict(list)
    symbols = defaultdict(dict)
    for entry in sorted(entries, key=lambda e: (e["dataset"], e["target"])):
        dataset, target = entry["dataset"], entry["target"]
        fold = folds[f"{dataset}_{target}"]
        if (fold["dataset"], fold["target"]) != (dataset, target):
            raise ValueError(f"{dataset} {target}: inconsistent panel manifest")
        targets[dataset].append(load_target(entry, fold, groups[dataset, target], symbols[dataset]))
    return [row for dataset in sorted(targets) for row in score_dataset(dataset, targets[dataset])]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="write UTF-8 TSV to this path (default: stdout)")
    args = parser.parse_args()
    rows = [FIELDS, *calculate()]
    if args.output:
        with args.output.open("w", encoding="utf-8", newline="") as stream:
            csv.writer(stream, delimiter="\t", lineterminator="\n").writerows(rows)
    else:
        csv.writer(sys.stdout, delimiter="\t", lineterminator="\n").writerows(rows)


if __name__ == "__main__":
    try:
        main()
    except (OSError, EOFError, KeyError, ValueError, TypeError, csv.Error) as exc:
        sys.exit(f"Scoring failed: {exc}")
