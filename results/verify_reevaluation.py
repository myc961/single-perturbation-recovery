"""Verify reevaluation.tsv from the archived gene-level effects (Python 3 standard library).

Run python results/verify_reevaluation.py from the repository root.
Add --show-scores for a TSV of recalculated fold metrics on standard output.
The coverage and comparison summary is written to standard error.
"""

import argparse
import csv
import gzip
import hashlib
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path

RESULTS = Path(__file__).resolve().parent
METRICS = ("pearson", "rmse", "mse", "r2", "amplitude_ratio")
ABS_TOL = 1e-12
TARGETS = {
    ("GSE211862", "Ascl1"), ("GSE211862", "Hnf1a"),
    ("GSE211862", "Myod1"), ("GSE211862", "Pou5f1"), ("GSE90063", "Stat3"),
}
BUDGETS = {"zero", "few10"}
REFERENCES = {"CODEX", "GEARS"}


def read_table(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def load_vectors(entry, columns):
    path = RESULTS / "vectors" / entry["file"]
    if hashlib.sha256(path.read_bytes()).hexdigest() != entry["sha256"]:
        raise ValueError(f"{path.name}: compressed file SHA-256 differs from manifest")

    values = {col: [] for col in ("observed_effect", *columns)}
    with gzip.open(path, "rt", encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        header = reader.fieldnames or []
        required = {"gene_index", "gene_symbol", *values}
        if (len(set(header)) != len(header) or not required.issubset(header)
                or len(header) != 3 + int(entry["prediction_columns"])):
            raise ValueError(f"{path.name}: missing, duplicate or unexpected columns")
        for i, row in enumerate(reader):
            if int(row["gene_index"]) != i or not row["gene_symbol"]:
                raise ValueError(f"{path.name}: invalid panel entry at row {i + 2}")
            for col in values:
                value = float(row[col])
                if not math.isfinite(value):
                    raise ValueError(f"{path.name}: non-finite {col} at row {i + 2}")
                values[col].append(value)
    if len(values["observed_effect"]) != int(entry["genes"]):
        raise ValueError(f"{path.name}: gene count differs from manifest")
    return values


def score(observed, predicted):
    n = len(observed)
    mean_obs = math.fsum(observed) / n
    mean_pred = math.fsum(predicted) / n
    ss_obs = math.fsum((y - mean_obs) ** 2 for y in observed)
    ss_pred = math.fsum((p - mean_pred) ** 2 for p in predicted)
    cross = math.fsum((y - mean_obs) * (p - mean_pred) for y, p in zip(observed, predicted))
    squared_error = math.fsum((y - p) ** 2 for y, p in zip(observed, predicted))
    norm2_obs = math.fsum(y * y for y in observed)
    norm2_pred = math.fsum(p * p for p in predicted)
    mse = squared_error / n
    return {
        "pearson": cross / math.sqrt(ss_obs * ss_pred) if ss_obs and ss_pred else None,
        "rmse": math.sqrt(mse),
        "mse": mse,
        "r2": 1 - squared_error / ss_obs if ss_obs else None,
        "amplitude_ratio": math.sqrt(norm2_pred / norm2_obs) if norm2_obs else None,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--show-scores", action="store_true", help="print recalculated scores as TSV")
    args = parser.parse_args()

    manifest = read_table(RESULTS / "vectors" / "manifest.tsv")
    if len(manifest) != len(TARGETS) or {(r["dataset"], r["target"]) for r in manifest} != TARGETS:
        raise ValueError("Expected one vector file for each of the five release targets")

    rows = read_table(RESULTS / "reevaluation.tsv")
    by_target = defaultdict(list)
    roles = defaultdict(set)
    for row in rows:
        by_target[row["dataset"], row["target"]].append(row)
        roles[row["run_role"]].add(row["method"])
    methods = roles["followup_fit"] | roles["reused_reference"]
    if (set(roles) != {"followup_fit", "reused_reference"} or roles["reused_reference"] != REFERENCES
            or len(methods) != 12 or len(roles["followup_fit"]) != 10 or set(by_target) != TARGETS):
        raise ValueError("Expected ten follow-up methods and the CODEX and GEARS references on five targets")

    errors = dict.fromkeys(METRICS, 0.0)
    expected_pairs = {(method, budget) for method in methods for budget in BUDGETS}
    output = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    identifiers = ("dataset", "target", "method", "budget", "run_role", "vector_column")
    if args.show_scores:
        output.writerow([*identifiers, *METRICS])

    for entry in manifest:
        key = (entry["dataset"], entry["target"])
        group = by_target[key]
        pairs = {(r["method"], r["budget"]) for r in group}
        columns = {r["vector_column"] for r in group}
        if pairs != expected_pairs or len(group) != len(pairs) or len(columns) != len(group):
            raise ValueError(f"{key}: missing, duplicated or ambiguous evaluation row")
        vectors = load_vectors(entry, columns)
        for row in group:
            identity = [row[field] for field in identifiers]
            if row["genes"] != entry["genes"]:
                raise ValueError(f"{identity}: gene count differs from manifest")
            actual = score(vectors["observed_effect"], vectors[row["vector_column"]])
            for metric, value in actual.items():
                expected = float(row[metric]) if row[metric] else None
                if expected is None and value is None:
                    continue
                if (value is None or expected is None or not math.isfinite(expected)
                        or not math.isclose(value, expected, rel_tol=0, abs_tol=ABS_TOL)):
                    raise ValueError(f"{identity} {metric}: recalculated {value}, published {expected}")
                errors[metric] = max(errors[metric], abs(expected - value))
            if args.show_scores:
                output.writerow([*identity, *(actual[m] for m in METRICS)])

    counts = Counter(row["run_role"] for row in rows)
    print(f"Verified {len(manifest)} vector files, {counts['followup_fit']} follow-up folds, "
          f"{counts['reused_reference']} reference folds and {len(rows) * len(METRICS)} scores "
          f"(absolute tolerance {ABS_TOL:g}).", file=sys.stderr)
    print("Maximum absolute difference per metric", file=sys.stderr)
    for metric in METRICS:
        print(f"{metric}\t{errors[metric]:.3g}", file=sys.stderr)


if __name__ == "__main__":
    try:
        main()
    except (OSError, EOFError, KeyError, ValueError, TypeError, csv.Error) as exc:
        sys.exit(f"Verification failed: {exc}")
