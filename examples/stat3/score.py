"""Recalculate the Stat3 benchmark example from published per-gene effects."""
import csv
import json
import math
from pathlib import Path


def effect_scores(observed, predicted):
    if len(predicted) != len(observed) or len(observed) < 2:
        raise ValueError("Expected equal-length vectors with at least two genes")
    if not all(math.isfinite(x) for x in (*observed, *predicted)):
        raise ValueError("All expression effects must be finite")
    count = len(observed)
    mean_y = math.fsum(observed) / count
    mean_p = math.fsum(predicted) / count
    observed_ss = math.fsum((y - mean_y) ** 2 for y in observed)
    predicted_ss = math.fsum((p - mean_p) ** 2 for p in predicted)
    error_ss = math.fsum((p - y) ** 2 for y, p in zip(observed, predicted))
    covariance = math.fsum((p - mean_p) * (y - mean_y) for y, p in zip(observed, predicted))
    return {
        "pearson": covariance / math.sqrt(observed_ss * predicted_ss) if observed_ss > 0 and predicted_ss > 0 else None,
        "rmse": math.sqrt(error_ss / count),
        "r2": 1.0 - error_ss / observed_ss if observed_ss > 0 else None,
    }


def main():
    folder = Path(__file__).resolve().parent
    reference = json.loads((folder / "expected.json").read_text(encoding="utf-8"))
    with (folder / "effects.tsv").open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if len(rows) != reference["evaluation_genes"] or len({r["gene_id"] for r in rows}) != len(rows):
        raise ValueError("The gene panel differs from the reference")
    observed = [float(r["observed"]) for r in rows]
    print("method\tgenes\tPearson\tRMSE\tR2")
    for method, expected in reference["scores"].items():
        scores = effect_scores(observed, [float(r[method]) for r in rows])
        for metric, value in expected.items():
            if value is None:
                matches = scores[metric] is None
            else:
                matches = scores[metric] is not None and math.isclose(scores[metric], value, abs_tol=1e-10, rel_tol=1e-10)
            if not matches:
                raise ValueError(f"{method} {metric}: got {scores[metric]}, expected {value}")
        values = ["NA" if v is None else f"{v:.6f}" for v in scores.values()]
        print("\t".join([method, str(len(rows)), *values]))


if __name__ == "__main__":
    main()
