"""Cut per-context tables out of the X-Atlas/Orion pseudobulk deltas (Xaira 2025, Figshare+ 29190726).

    python prepare_xatlas.py SRC_DIR OUT_DIR [GENES.csv]

SRC_DIR holds the PIE-format export of X-Atlas/Orion: meta.json (genes, pert_to_id, context_to_id), ctx_ids.npy,
pert_ids.npy, ctrl_means.npy and delta_p.npy (perturbation x gene deltas in log1p space, read memory-mapped).
Writes OUT_DIR/<context>.npz (genes, perts, delta float16, ctrl_mean) for each context, e.g. hct116 and hek293t.
GENES.csv (optional, first column) restricts the genes kept, e.g. the VCC gene_names.csv.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd


def main(src, out, genes_csv=None):
    src, out = Path(src), Path(out)
    out.mkdir(parents=True, exist_ok=True)
    meta = json.loads((src / "meta.json").read_text(encoding="utf-8"))
    genes = np.array(meta["genes"])
    keep = np.ones(len(genes), bool)
    if genes_csv:
        keep = np.isin(genes, pd.read_csv(genes_csv).iloc[:, 0].astype(str).values)
    cols = np.where(keep)[0]
    id2pert = {v: k for k, v in meta["pert_to_id"].items()}
    ctx = np.load(src / "ctx_ids.npy")
    pid = np.load(src / "pert_ids.npy")
    ctrl = np.load(src / "ctrl_means.npy")
    delta = np.load(src / "delta_p.npy", mmap_mode="r")
    for name, c in meta["context_to_id"].items():
        rows = np.where(ctx == c)[0]
        block = np.empty((len(rows), len(cols)), dtype=np.float16)
        for i in range(0, len(rows), 1000):
            r = rows[i:i + 1000]
            block[i:i + len(r)] = np.asarray(delta[r][:, cols], dtype=np.float32).astype(np.float16)
        np.savez_compressed(out / f"{name.lower()}.npz", genes=genes[cols], delta=block,
                            perts=np.array([id2pert[p] for p in pid[rows]]), ctrl_mean=ctrl[c, cols].astype(np.float32))
        print("saved", name, block.shape, flush=True)


if __name__ == "__main__":
    if len(sys.argv) not in (3, 4):
        raise SystemExit(__doc__)
    main(*sys.argv[1:])
