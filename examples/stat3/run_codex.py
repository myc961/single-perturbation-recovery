"""Train or evaluate the authors' CODEXReconstruction on GSE90063/Stat3 zero-shot."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
import torch

from partner_subtraction import HERE, read_tsv
from score import effect_scores


REVISION = "0e5f8ff3b10d21b582cf91ea6cf5398fe8eeab99"
CLASSES = {
    "CODEX_reconstruction.py": "612627834451a7c80708df0d974f97170c9817ecba3ec8a73fbfc519a7b9ae26",
    "Network_base.py": "c0862055cbfccf65e2ab0a77f4063abf6673ce357db702a3f3f0c6c87c658145",
}
ATOMS = ("Nfkb1", "Stat1", "Stat3")
SEED = 1
BATCH = 256


def upstream_model(upstream):
    for name, expected in CLASSES.items():
        path = upstream / "codex" / name
        if hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest() != expected:
            raise ValueError(f"Expected {name} from CODEX revision {REVISION}")
    sys.path.insert(0, str(upstream.resolve()))
    from codex import CODEX_reconstruction, Network_base
    for module in (CODEX_reconstruction, Network_base):
        if Path(module.__file__).resolve().parent != (upstream / "codex").resolve():
            raise RuntimeError("A different installed codex package shadows --upstream")
    return CODEX_reconstruction.CODEXReconstruction(
        in_features=2000, num_nodes=[512, 128, 64], num_treatments=3,
        batch_norm=False, dropout=0.1, random_seed=SEED)


def encode(conditions):
    ids = np.zeros((len(conditions), len(ATOMS)), dtype=np.int64)
    for i, name in enumerate(conditions):
        if name != "control":
            tokens = [ATOMS.index(atom) + 1 for atom in name.split("+")]
            ids[i, :len(tokens)] = tokens
    return ids


def load_fold(path):
    with np.load(path, allow_pickle=False) as source:
        data = dict(source)
    checks = [
        ("train", 4435, "59b766b0342500573d6e47bf26a60f8ca57ad9bc7797bd0a6a1665db9f75e296"),
        ("val", 929, "73fc16500f0793abede2ac1e4b41b7d439c20e555fff55e21b9393078cd595da"),
    ]
    for role, count, expected_rows in checks:
        values = data[role + "_x"]
        if hashlib.sha256(data[role + "_rows"].astype("<i8").tobytes()).hexdigest() != expected_rows:
            raise ValueError(f"Unexpected {role} rows or order")
        if values.dtype != np.float32 or values.shape != (count, 2000) or not np.isfinite(values).all():
            raise ValueError(f"Unexpected {role} values")
        if "Stat3" in data[role + "_condition"]:
            raise ValueError(f"Target singles present in {role}")
    return data


def validation_plan(data, device):
    x, y = data["train_x"], data["val_x"]
    condition, val_condition = data["train_condition"], data["val_condition"]
    ctrl = x[condition == "control"].mean(0, dtype=np.float64)
    val_ctrl = torch.as_tensor(y[val_condition == "control"], device=device)
    plan = []
    for name in sorted(set(val_condition) - {"control"}):
        observed = y[val_condition == name]
        if len(observed) <= 30:
            continue
        effect = x[condition == name].mean(0, dtype=np.float64) - ctrl
        top = np.argsort(-np.abs(effect), kind="stable")[:20]
        target = observed.mean(0, dtype=np.float64).astype(np.float32)
        plan.append((torch.as_tensor(top, device=device), torch.as_tensor(encode([name]), device=device),
                     torch.as_tensor(target, device=device)))
    if not plan:
        raise ValueError("No eligible validation conditions")
    return val_ctrl, plan


@torch.no_grad()
def validation_losses(model, val_ctrl, plan):
    model.eval()
    scores = []
    for top, ids, observed in plan:
        mean = model(val_ctrl, ids.expand(len(val_ctrl), -1))[:, :2000].mean(0)
        square = (mean - observed).square()
        scores.append(torch.stack((square.mean(), square[top].mean())))
    return torch.stack(scores).mean(0).cpu().tolist()


def train(model, data, out, device):
    if (out / "history.csv").exists() or (out / "best.pt").exists():
        raise FileExistsError("Choose a fresh --out directory for a new fit")
    condition = data["train_condition"]
    treated = condition != "control"
    controls = torch.as_tensor(data["train_x"][~treated], device=device)
    outcomes = torch.as_tensor(data["train_x"][treated], device=device)
    labels = torch.as_tensor(encode(condition[treated]), device=device)
    val_ctrl, plan = validation_plan(data, device)
    optimizer = torch.optim.Adam(model.parameters(), lr=0.001, weight_decay=1e-6)
    nll = torch.nn.GaussianNLLLoss()
    sampler = torch.Generator(device=device).manual_seed(SEED)
    best = float("inf")
    best_epoch = 0
    with (out / "history.csv").open("w", encoding="utf-8", newline="", buffering=1) as handle:
        writer = csv.writer(handle)
        writer.writerow(("epoch", "train_gaussian_nll", "validation_mean_mse", "validation_top20_mse", "best_epoch"))
        for epoch in range(1, 1001):
            model.train()
            order = torch.randperm(len(outcomes), generator=sampler, device=device)
            losses = []
            for start in range(0, len(order) - BATCH + 1, BATCH):
                batch = order[start:start + BATCH]
                draw = torch.randperm(len(controls), generator=sampler, device=device)[:BATCH]
                optimizer.zero_grad(set_to_none=True)
                mean, var = model(controls[draw], labels[batch]).chunk(2, dim=1)
                loss = nll(mean, outcomes[batch], var)
                loss.backward()
                optimizer.step()
                losses.append(loss.detach())
            train_loss = torch.stack(losses).mean().item()
            val_all, val_de = validation_losses(model, val_ctrl, plan)
            if not np.isfinite([train_loss, val_all, val_de]).all():
                raise ValueError("Non-finite loss")
            if val_de < best:
                best, best_epoch = val_de, epoch
                temp = out / "best.pt.tmp"
                torch.save({"state_dict": model.state_dict(), "epoch": epoch, "validation_top20_mse": best}, temp)
                temp.replace(out / "best.pt")
            writer.writerow((epoch, train_loss, val_all, val_de, best_epoch))
            if epoch - best_epoch >= 50:
                break
    print(f"Completed {epoch} epochs; selected epoch {best_epoch}, validation Top-20 MSE {best:.8g}")


@torch.no_grad()
def predict(model, data, checkpoint, out, device):
    state = torch.load(checkpoint, map_location=device, weights_only=True)
    model.load_state_dict(state["state_dict"])
    model.eval()
    target_id = torch.as_tensor(encode(["Stat3"]), device=device)
    capture_counts = list(read_tsv(HERE / "data" / "capture_counts.tsv"))
    total_test = sum(int(r["paired_test_cells"]) for r in capture_counts)
    prediction = np.zeros(2000)
    for row in capture_counts:
        mask = (data["train_capture"] == row["capture"]) & (data["train_condition"] == "control")
        x = data["train_x"][mask]
        if len(x) < 2:
            raise ValueError(f"Expected at least two TRAIN controls in {row['capture']}")
        controls = torch.as_tensor(x, device=device)
        mu = model(controls, target_id.expand(len(x), -1))[:, :2000].cpu().numpy()
        effect = mu.mean(0, dtype=np.float64) - x.mean(0, dtype=np.float64)
        prediction += (int(row["paired_test_cells"]) / total_test) * effect
    reference = list(read_tsv(HERE / "effects.tsv"))
    if [r["gene_id"] for r in reference] != data["gene_ids"].tolist():
        raise ValueError("Evaluation panel differs from the fit panel")
    truth = [float(r["observed"]) for r in reference]
    metrics = effect_scores(truth, prediction.tolist())
    with (out / "predictions.tsv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(("gene_id", "gene_symbol", "prediction", "truth"))
        for row, pred, obs in zip(reference, prediction, truth):
            writer.writerow((row["gene_id"], row["gene_symbol"], float(pred), obs))
    result = json.dumps(metrics, indent=2, allow_nan=False)
    (out / "metrics.json").write_text(result + "\n", encoding="utf-8")
    print(result)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--upstream", type=Path, required=True, help="Author source tree at the pinned commit")
    parser.add_argument("--fit-data", type=Path, required=True, help="fit.npz from prepare_geo.py")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--stage", choices=("train", "predict", "all"), default="all")
    parser.add_argument("--checkpoint", type=Path, help="For --stage predict; defaults to --out/best.pt")
    parser.add_argument("--device", default="cuda:0" if torch.cuda.is_available() else "cpu")
    args = parser.parse_args()
    if args.checkpoint and args.stage != "predict":
        parser.error("--checkpoint is for --stage predict")
    torch.set_num_threads(2)
    device = torch.device(args.device)
    data = load_fold(args.fit_data)
    model = upstream_model(args.upstream).to(device)
    args.out.mkdir(parents=True, exist_ok=True)
    if args.stage in {"train", "all"}:
        train(model, data, args.out, device)
    if args.stage in {"predict", "all"}:
        predict(model, data, args.checkpoint or args.out / "best.pt", args.out, device)


if __name__ == "__main__":
    main()
