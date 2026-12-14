#!/usr/bin/env python3
"""Phase 2 step 3 — 2D graph neural network, same tasks, same folds, same seeds.

A small graph isomorphism network (PyTorch Geometric) on the molecular graph. Sized under
100k parameters on purpose: session-context §3 forbids scaling ligand-only models on the same
molecular information and predicts a tie with ECFP4. This is the probe of that prediction.

Run with:
    OMP_NUM_THREADS=1 python3 -I phase2_gnn.py <cache_dir> <out_dir> <tasks> [n_jobs] [epochs]
    tasks: comma-separated from F,W-target,W-pair (training budget per task is set in EPOCHS)
"""
import sys, os, json, time, itertools
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
from multiprocessing import Pool

CACHE, OUT = sys.argv[1], sys.argv[2]
TASKS = sys.argv[3].split(",") if len(sys.argv) > 3 else ["F", "W-target", "W-pair"]
NJOBS = int(sys.argv[4]) if len(sys.argv) > 4 else 4
EPOCHS = {"F": 20, "W-target": 25, "W-pair": 40}   # per-task training budget, see results.md
os.makedirs(OUT, exist_ok=True)
SEEDS = list(range(10))
NSPLIT = 5
HID = 64

d = np.load(os.path.join(CACHE, "phase2_features.npz"), allow_pickle=True)
H = d["H"]; TGT = list(d["targets"]); SCAF = d["scaffold"].astype(str)
SMILES = d["smiles"].astype(str)
NB = H.sum(1); BINDER = NB > 0


def build_graphs():
    import torch
    from torch_geometric.data import Data
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
    ATOMS = [6, 7, 8, 9, 15, 16, 17, 35, 53]        # C N O F P S Cl Br I, else "other"
    HYB = [Chem.rdchem.HybridizationType.SP, Chem.rdchem.HybridizationType.SP2,
           Chem.rdchem.HybridizationType.SP3]
    BONDS = [Chem.rdchem.BondType.SINGLE, Chem.rdchem.BondType.DOUBLE,
             Chem.rdchem.BondType.TRIPLE, Chem.rdchem.BondType.AROMATIC]
    out = []
    for smi in SMILES:
        m = Chem.MolFromSmiles(smi)
        if m is None or m.GetNumAtoms() == 0:
            out.append(None); continue
        xs = []
        for a in m.GetAtoms():
            z = [0.0] * (len(ATOMS) + 1)
            z[ATOMS.index(a.GetAtomicNum()) if a.GetAtomicNum() in ATOMS else len(ATOMS)] = 1.0
            h = [0.0] * (len(HYB) + 1)
            h[HYB.index(a.GetHybridization()) if a.GetHybridization() in HYB else len(HYB)] = 1.0
            xs.append(z + h + [a.GetDegree() / 4.0, a.GetFormalCharge(),
                               float(a.GetIsAromatic()), float(a.IsInRing()),
                               a.GetTotalNumHs() / 4.0])
        src, dst, ea = [], [], []
        for b in m.GetBonds():
            i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
            e = [0.0] * len(BONDS)
            if b.GetBondType() in BONDS:
                e[BONDS.index(b.GetBondType())] = 1.0
            src += [i, j]; dst += [j, i]; ea += [e, e]
        if not src:
            src, dst, ea = [0], [0], [[0.0] * len(BONDS)]
        out.append(Data(x=torch.tensor(xs, dtype=torch.float),
                        edge_index=torch.tensor([src, dst], dtype=torch.long),
                        edge_attr=torch.tensor(ea, dtype=torch.float)))
    return out


GRAPHS = None


def make_model(nfeat, nedge, seed):
    import torch
    from torch import nn
    from torch_geometric.nn import GINEConv, global_mean_pool

    class GIN(nn.Module):
        def __init__(self):
            super().__init__()
            self.lin0 = nn.Linear(nfeat, HID)
            self.convs = nn.ModuleList()
            self.bns = nn.ModuleList()
            for _ in range(3):
                mlp = nn.Sequential(nn.Linear(HID, HID), nn.ReLU(), nn.Linear(HID, HID))
                self.convs.append(GINEConv(mlp, edge_dim=nedge))
                self.bns.append(nn.BatchNorm1d(HID))
            self.head = nn.Sequential(nn.Linear(HID, HID), nn.ReLU(), nn.Linear(HID, 1))

        def forward(self, data):
            x = self.lin0(data.x)
            for conv, bn in zip(self.convs, self.bns):
                x = torch.relu(bn(conv(x, data.edge_index, data.edge_attr)))
            return self.head(global_mean_pool(x, data.batch)).view(-1)

    torch.manual_seed(seed)
    return GIN()


def fit_predict(idx_tr, idx_te, y_tr, seed, epochs):
    import torch
    from torch_geometric.loader import DataLoader
    torch.set_num_threads(1)
    tr = [GRAPHS[i].clone() for i in idx_tr]
    te = [GRAPHS[i] for i in idx_te]
    for g, lab in zip(tr, y_tr):
        g.y = torch.tensor([float(lab)])
    model = make_model(tr[0].x.shape[1], tr[0].edge_attr.shape[1], seed)
    opt = torch.optim.Adam(model.parameters(), lr=1e-3)
    pos = float(np.sum(y_tr)); neg = len(idx_tr) - pos
    w = torch.tensor([neg / max(pos, 1.0)])
    lossf = torch.nn.BCEWithLogitsLoss(pos_weight=w)
    g = torch.Generator(); g.manual_seed(seed)
    bs = 256 if len(tr) > 5000 else 64
    loader = DataLoader(tr, batch_size=bs, shuffle=True, generator=g, drop_last=len(tr) > 512)
    model.train()
    for _ in range(epochs):
        for batch in loader:
            opt.zero_grad()
            loss = lossf(model(batch), batch.y)
            loss.backward(); opt.step()
    model.eval()
    outs = []
    with torch.no_grad():
        for batch in DataLoader(te, batch_size=256, shuffle=False):
            outs.append(torch.sigmoid(model(batch)).numpy())
    return np.concatenate(outs)


def job(spec):
    """One (task, unit, seed) cell: pooled out-of-fold metrics for that seed alone.

    One job per seed, not per cell, so that a single large task (F) still uses every worker.
    Seeds are aggregated in the main process.
    """
    from sklearn.model_selection import GroupKFold
    from sklearn.metrics import roc_auc_score, average_precision_score
    kind, key, mask, y_full, epochs, seed = spec
    idx = np.where(mask)[0]
    idx = np.array([i for i in idx if GRAPHS[i] is not None])
    y = y_full[idx].astype(int)
    if y.sum() < 15 or (len(y) - y.sum()) < 15 or len(set(SCAF[idx])) < NSPLIT:
        return (kind, key, seed, None)
    folds = list(GroupKFold(n_splits=NSPLIT).split(idx, y, SCAF[idx]))
    s = np.empty(len(y), dtype=float)
    for tr, te in folds:
        s[te] = fit_predict(idx[tr], idx[te], y[tr], seed, epochs)
    base = y.mean()
    order = np.argsort(-s, kind="stable")
    k = max(1, int(round(0.10 * len(y))))
    cum = np.cumsum(y[order]); want = min(10, int(y.sum()))
    return (kind, key, seed, {
        "n": len(y), "n_pos": int(y.sum()), "base_rate": float(base),
        "auroc": float(roc_auc_score(y, s)),
        "auprc": float(average_precision_score(y, s)),
        "auprc_lift": float(average_precision_score(y, s) / base),
        "ef10": float(y[order[:k]].mean() / base),
        "screen_for_10": float(np.searchsorted(cum, want) + 1) if want == 10 else None})


if __name__ == "__main__":
    import csv
    t0 = time.time()
    GRAPHS = build_graphs()
    print(f"graphs built: {sum(g is not None for g in GRAPHS)} ({time.time()-t0:.0f}s)", flush=True)

    cells = []
    if "F" in TASKS:
        cells.append(("F", "any_G4", np.ones(len(H), bool), BINDER.astype(int)))
    if "W-target" in TASKS:
        for j, t in enumerate(TGT):
            cells.append(("W-target", t, BINDER, H[:, j].astype(int)))
    if "W-pair" in TASKS:
        for i, j in itertools.combinations(range(len(TGT)), 2):
            xor = (H[:, i] + H[:, j]) == 1
            cells.append(("W-pair", f"{TGT[i]}|{TGT[j]}", xor, H[:, i].astype(int)))

    # per-seed rows are checkpointed as they finish, so an interrupted run resumes
    FIELDS = ["task", "unit", "seed", "n", "n_pos", "base_rate", "auroc", "auprc",
              "auprc_lift", "ef10", "screen_for_10"]
    seedfile = os.path.join(OUT, "phase2_gnn_seedrows.csv")
    done = set()
    if os.path.exists(seedfile):
        with open(seedfile) as f:
            for r in csv.DictReader(f):
                done.add((r["task"], r["unit"], int(r["seed"])))
        print(f"resuming: {len(done)} (cell, seed) rows already on disk", flush=True)
    else:
        with open(seedfile, "w", newline="") as f:
            csv.DictWriter(f, FIELDS).writeheader()

    jobs = [c + (EPOCHS[c[0]], s) for c in cells for s in SEEDS
            if (c[0], c[1], s) not in done]
    print(f"{len(cells)} GNN cells x {len(SEEDS)} seeds, {len(jobs)} still to run "
          f"on {NJOBS} workers, epochs {EPOCHS}", flush=True)

    with Pool(NJOBS) as pool, open(seedfile, "a", newline="") as fh:
        w = csv.DictWriter(fh, FIELDS)
        for n, (kind, key, seed, r) in enumerate(pool.imap_unordered(job, jobs, chunksize=1), 1):
            if r is not None:
                w.writerow({"task": kind, "unit": key, "seed": seed, **r})
                fh.flush()
            if n % 10 == 0:
                print(f"  {n}/{len(jobs)}  {time.time()-t0:.0f}s", flush=True)

    import pandas as pd
    sr = pd.read_csv(seedfile)
    rows = []
    for (kind, key), g in sr.groupby(["task", "unit"]):
        row = {"task": kind, "representation": "gnn2d", "unit": key, "labels": "real",
               "split": "scaffold", "status": "ok", "n": int(g.n.iloc[0]),
               "n_pos": int(g.n_pos.iloc[0]), "base_rate": round(float(g.base_rate.iloc[0]), 6),
               "n_seeds": int(len(g))}
        for k2 in ("auroc", "auprc", "auprc_lift", "ef10", "screen_for_10"):
            v = g[k2].dropna()
            if len(v):
                row[k2] = round(float(v.mean()), 4)
                row[k2 + "_min"] = round(float(v.min()), 4)
                row[k2 + "_max"] = round(float(v.max()), 4)
        rows.append(row)
    suf = "_" + "_".join(TASKS)
    pd.DataFrame(rows).to_csv(os.path.join(OUT, f"phase2_gnn_cells{suf}.csv"), index=False)
    print(f"done in {time.time()-t0:.0f}s, {len(rows)} cells")
