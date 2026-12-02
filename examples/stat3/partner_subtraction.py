"""Recover the Stat3 effect using TRAIN condition means from the GSE90063 zero-shot fold."""
import argparse
import csv
import gzip
import json
import math
from pathlib import Path


from score import effect_scores


HERE = Path(__file__).resolve().parent
PARTNERS = ("Nfkb1", "Stat1")


def read_tsv(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", newline="") as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def recover(data):
    captures = list(read_tsv(data / "capture_counts.tsv"))
    test_n = sum(int(row["paired_test_cells"]) for row in captures)
    if len(captures) != 7 or test_n != 355:
        raise ValueError("Expected 355 fixed-test cells across seven captures")
    prediction = []
    for index, values in enumerate(read_tsv(data / "train_means.tsv.gz")):
        if int(values["panel_index"]) != index:
            raise ValueError("Unexpected order in TRAIN means")
        weighted = []
        for capture in captures:
            prefix = capture["capture"] + "|"
            contrasts = [float(values[prefix + partner + "+Stat3"]) - float(values[prefix + partner])
                         for partner in PARTNERS]
            weighted.append(math.fsum(contrasts) / len(contrasts) * int(capture["paired_test_cells"]) / test_n)
        prediction.append(math.fsum(weighted))
    if len(prediction) != 2000 or not all(map(math.isfinite, prediction)):
        raise ValueError("Expected 2,000 finite predictions")
    return prediction


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=HERE / "data")
    parser.add_argument("--effects", type=Path, default=HERE / "effects.tsv", help="Published panel and measured effects for scoring")
    parser.add_argument("--output", type=Path, help="Optional gene-indexed TSV for this prediction")
    args = parser.parse_args()
    prediction = recover(args.data)
    measured = list(read_tsv(args.effects))
    if [row["gene_id"] for row in measured] != [row["gene_id"] for row in read_tsv(args.data / "train_means.tsv.gz")]:
        raise ValueError("Unexpected order in test effects")
    truth = [float(row["observed"]) for row in measured]
    if not all(map(math.isfinite, truth)):
        raise ValueError("Non-finite test effect")
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        with args.output.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(("panel_index", "gene_symbol", "prediction", "truth"))
            for i, (row, value) in enumerate(zip(measured, prediction)):
                writer.writerow((i, row["gene_symbol"], value, row["observed"]))
    print(json.dumps(effect_scores(truth, prediction), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
