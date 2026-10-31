"""Extract the needed targets from the K562 genome-wide Perturb-seq pseudobulk (Replogle et al. 2022, Figshare+ 20029387).

    python extract_k562_gwps.py FOLDER TARGETS.txt

Reads every *gwps*bulk*.h5ad in FOLDER (e.g. K562_gwps_raw_bulk_01.h5ad), keeps the rows of the targets listed in
TARGETS.txt (one gene symbol per line) plus all non-targeting rows, all genes. Writes k562_sub_<name>.npz next to each
file (X, gene, obs_<column>, var_<column>); a few tens of MB. Pararam v3 needs the raw_bulk file only.
Requires h5py and numpy; the h5ad is read with h5py directly, so the multi-GB file is never loaded whole.
"""
import glob
import os
import sys

import h5py
import numpy as np


def as_str(x):
    return x.astype(str) if x.dtype.kind in "SO" else x


def read_col(g, uns=None, name=None):
    """An obs/var column in AnnData 0.7+ format (Dataset, categorical Group or nullable)."""
    if isinstance(g, h5py.Dataset):
        x = as_str(g[()])
        cats = g.attrs.get("categories")
        if cats is not None:  # old format: codes + reference to categories
            c = as_str(g.file[cats][()])
            return np.asarray(c, dtype=object)[x]
        return x
    if "codes" in g:
        c = as_str(g["categories"][()])
        return np.asarray(c, dtype=object)[g["codes"][()]]
    return as_str(g["values"][()])


def read_frame(f, key):
    g = f[key]
    out = {}
    if isinstance(g, h5py.Dataset):  # very old format: record array
        a = g[()]
        for n in a.dtype.names:
            col = as_str(a[n])
            cat = f.get(f"uns/{n}_categories")
            if cat is not None and col.dtype.kind in "iu":
                col = np.asarray(as_str(cat[()]), dtype=object)[col]
            out[n] = col
        idx = out.get("index", out.get("_index"))
        return idx, out
    idx_key = g.attrs.get("_index", "_index")
    idx = read_col(g[idx_key])
    for k in g.keys():
        if k in (idx_key, "__categories"):
            continue
        try:
            out[k] = read_col(g[k])
        except Exception as e:  # noqa: BLE001
            print("   skipped column", key, k, e)
    return idx, out


def read_rows(X, rows, n_var):
    if isinstance(X, h5py.Dataset):
        return np.asarray(X[np.sort(rows)], dtype=np.float32), np.sort(rows)
    enc = X.attrs.get("encoding-type", "csr_matrix")
    if isinstance(enc, bytes):
        enc = enc.decode()
    if "csc" in enc:
        raise SystemExit("X is stored as CSC; row-wise reading is not supported.")
    ptr = X["indptr"][()]
    rows = np.sort(rows)
    out = np.zeros((len(rows), n_var), np.float32)
    for i, r in enumerate(rows):
        a, b = ptr[r], ptr[r + 1]
        out[i, X["indices"][a:b]] = X["data"][a:b]
    return out, rows


def main(folder, targets):
    keep = set(open(targets, encoding="utf-8").read().split())
    files = sorted(glob.glob(os.path.join(folder, "*gwps*bulk*.h5ad")))
    if not files:
        raise SystemExit(f"no *gwps*bulk*.h5ad files in {folder}")
    for fp in files:
        print("==", os.path.basename(fp), flush=True)
        with h5py.File(fp, "r") as f:
            oidx, obs = read_frame(f, "obs")
            vidx, var = read_frame(f, "var")
            gene = obs.get("gene")
            if gene is None:  # index like "number_GENE_transcript_ENSG..."
                gene = np.array([s.split("_")[1] if s.count("_") >= 2 else s for s in oidx.astype(str)])
            gene = np.asarray(gene).astype(str)
            sel = np.where(np.isin(gene, list(keep)) | np.char.startswith(np.char.lower(gene), "non-targeting"))[0]
            print("   rows", len(gene), "| genes", len(vidx), "| kept rows", len(sel),
                  "| targets found", len(set(gene[sel]) & keep), flush=True)
            X, rows = read_rows(f["X"], sel, len(vidx))
            res = dict(X=X, gene=gene[rows], obs_index=np.asarray(oidx).astype(str)[rows],
                       var_index=np.asarray(vidx).astype(str))
            for k, v in obs.items():
                v = np.asarray(v)
                if v.ndim == 1 and len(v) == len(gene):
                    res["obs_" + k] = v[rows].astype(str) if v.dtype.kind == "O" else v[rows]
            for k, v in var.items():
                v = np.asarray(v)
                if v.ndim == 1 and len(v) == len(vidx):
                    res["var_" + k] = v.astype(str) if v.dtype.kind == "O" else v
        out = os.path.join(folder, "k562_sub_" + os.path.splitext(os.path.basename(fp))[0] + ".npz")
        np.savez_compressed(out, **res)
        print("   saved:", out, f"{os.path.getsize(out) / 2**20:.0f} MB", flush=True)


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    main(sys.argv[1], sys.argv[2])
