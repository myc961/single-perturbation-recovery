"""Rebuild zero-shot Stat3 TRAIN/VAL inputs from the public GSM2396857 count matrix."""
import argparse
import csv
import gzip
import hashlib
import shutil
import tempfile
import urllib.request
from pathlib import Path

import numpy as np
from scipy.io import mmread

from partner_subtraction import PARTNERS, read_tsv


HERE = Path(__file__).resolve().parent
PROTOCOL = HERE.parents[1] / "protocol"
FILENAME = "GSM2396857_dc_0hr.mtx.txt.gz"
MATRIX_URL = "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM2396nnn/GSM2396857/suppl/" + FILENAME
MATRIX_DIGEST = "47f1d669401ce1d8bf8d29257a36c810074f1f6069fecde6df28606609faa8ab"


def verify(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(4 * 1024 * 1024), b""):
            digest.update(block)
    if digest.hexdigest() != MATRIX_DIGEST:
        raise ValueError(f"Unexpected SHA-256 for {path.name}")


def download(directory):
    path = directory / FILENAME
    if path.exists():
        verify(path)
        return path
    with tempfile.TemporaryDirectory(dir=directory) as tmp:
        temporary = Path(tmp) / FILENAME
        with urllib.request.urlopen(MATRIX_URL, timeout=180) as response, temporary.open("wb") as output:
            shutil.copyfileobj(response, output)
        verify(temporary)
        temporary.replace(path)
    return path


def build_aggregates(out, panel, splits, x_train, train_condition, train_capture):
    out.mkdir(parents=True, exist_ok=True)
    counts, columns, values = [], [], []
    for capture in sorted(set(train_capture)):
        capture_mask = train_capture == capture
        test_n = sum(row["zero_role"] == "paired_test" and row["capture"] == capture for row in splits)
        support = {"capture": capture, "paired_test_cells": test_n,
                   "all_train_cells": int(capture_mask.sum())}
        for partner in PARTNERS:
            for condition in (partner, partner + "+Stat3"):
                selected = capture_mask & (train_condition == condition)
                if not selected.any():
                    raise ValueError(f"Missing TRAIN observations in {capture}, {condition}")
                columns.append(capture + "|" + condition)
                values.append(x_train[selected].mean(axis=0, dtype=np.float64))
                support[condition] = int(selected.sum())
        counts.append(support)
    with (out / "capture_counts.tsv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(counts[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(counts)
    with gzip.open(out / "train_means.tsv.gz", "wt", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["panel_index", "gene_id", *columns])
        for index, gene in enumerate(panel):
            writer.writerow([index, gene["gene_id"], *(float(x[index]) for x in values)])


def prepare(matrix_path, work_dir, aggregates):
    panel = sorted(read_tsv(PROTOCOL / "panels" / "GSE90063_Stat3.tsv"), key=lambda r: int(r["panel_index"]))
    split = sorted(read_tsv(PROTOCOL / "splits" / "GSE90063_Stat3.tsv.gz"), key=lambda r: int(r["cohort_row"]))
    if [int(r["panel_index"]) for r in panel] != list(range(2000)):
        raise ValueError("Unexpected panel")
    if len(split) != 7543 or len({r["source_row"] for r in split}) != len(split):
        raise ValueError("Unexpected cohort")
    # Restrict to TRAIN/VAL cells first. Library sizes use the original 17,515 genes.
    selected = [r for r in split if r["zero_role"] in {"train", "validation"}]
    if any(r["condition"] == "Stat3" for r in selected):
        raise ValueError("Target singles found in TRAIN/VAL")
    gene_rows = np.array([int(r["source_gene_index"]) for r in panel])
    cell_columns = np.array([int(r["source_row"]) for r in selected])
    with gzip.open(matrix_path, "rb") as handle:
        matrix = mmread(handle).tocsc()
    if matrix.shape != (17515, 33063):
        raise ValueError("Unexpected source matrix shape")
    selected_counts = matrix[:, cell_columns].T.tocsr()
    del matrix
    library = np.asarray(selected_counts.sum(axis=1)).ravel().astype(np.float64)
    if np.any(library <= 0):
        raise ValueError("Invalid library size")
    expression = selected_counts[:, gene_rows].toarray().astype(np.float64)
    expression = np.log1p(expression * 10000 / library[:, None]).astype(np.float32)
    bundle = {}
    for role, prefix, expected in [("train", "train", 4435), ("validation", "val", 929)]:
        mask = np.array([r["zero_role"] == role for r in selected])
        if mask.sum() != expected:
            raise ValueError(f"Unexpected {role} size")
        rows = [r for r in selected if r["zero_role"] == role]
        bundle[prefix + "_x"] = expression[mask]
        bundle[prefix + "_condition"] = np.array([r["condition"] for r in rows])
        bundle[prefix + "_capture"] = np.array([r["capture"] for r in rows])
        bundle[prefix + "_rows"] = np.array([int(r["cohort_row"]) for r in rows], dtype=np.int64)
    bundle["gene_ids"] = np.array([r["gene_id"] for r in panel])
    with tempfile.TemporaryDirectory(dir=work_dir) as tmp:
        temporary = Path(tmp) / "fit.npz"
        np.savez_compressed(temporary, **bundle)
        temporary.replace(work_dir / "fit.npz")
    if aggregates:
        build_aggregates(aggregates, panel, split, bundle["train_x"], bundle["train_condition"], bundle["train_capture"])
    print(f"Prepared {work_dir / 'fit.npz'} (4,435 TRAIN cells, 929 validation cells, 2,000 genes)")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work-dir", type=Path, required=True, help="Directory for downloaded and prepared data")
    parser.add_argument("--matrix", type=Path, help="Existing GEO .mtx.txt.gz; omit to download to --work-dir")
    parser.add_argument("--aggregates", type=Path, help="Also write AB−B training means and capture counts here")
    args = parser.parse_args()
    args.work_dir.mkdir(parents=True, exist_ok=True)
    if args.matrix:
        verify(args.matrix)
        matrix = args.matrix
    else:
        matrix = download(args.work_dir)
    prepare(matrix, args.work_dir, args.aggregates)


if __name__ == "__main__":
    main()
