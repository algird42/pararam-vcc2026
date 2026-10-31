"""Extract the log2 fold-change layer of the CD4+ T Perturb-seq DE table (Zhu, Dann et al., Cell 2026).

    python extract_cd4t.py OUT.npz [--src URL_OR_PATH] [--targets TARGETS.txt]

The source is GWCD4i.DE_stats.h5ad (33,983 target x condition rows, 10,282 genes, 16.8 GB) from the open bucket
s3://genome-scale-tcell-perturb-seq/marson2025_data/. By default it is read over HTTPS with range requests, so only
the rows of the log_fc layer that are needed are downloaded (all rows: about 2.8 GB), never the whole file.
A local copy works too. --targets keeps only the listed targets (one gene symbol per line).

Output keys: target, cond, genes, lfc (rows x genes, float16), n_de (significant genes at 10% FDR).
Requires h5py and numpy; fsspec, aiohttp and requests for remote reading.
"""
import argparse
import time

import h5py
import numpy as np

URL = "https://genome-scale-tcell-perturb-seq.s3.amazonaws.com/marson2025_data/GWCD4i.DE_stats.h5ad"
BLOCK = 256  # rows per read: 256 x 10,282 float64 = 21 MB


def col(g):
    """An AnnData obs/var column: plain dataset or categorical group."""
    if isinstance(g, h5py.Group):
        cats = g["categories"][()].astype(str)
        return cats[g["codes"][()]]
    x = g[()]
    return x.astype(str) if x.dtype.kind in "SO" else x


def open_h5(src):
    if src.startswith(("http://", "https://", "s3://")):
        import fsspec
        return h5py.File(fsspec.open(src, "rb", block_size=8 << 20).open(), "r")
    return h5py.File(src, "r")


def runs(rows):
    """Split sorted row indices into contiguous runs of at most BLOCK rows."""
    start = 0
    for i in range(1, len(rows) + 1):
        if i == len(rows) or rows[i] != rows[i - 1] + 1 or i - start == BLOCK:
            yield start, i
            start = i


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("out")
    ap.add_argument("--src", default=URL)
    ap.add_argument("--targets")
    args = ap.parse_args()
    h = open_h5(args.src)
    target = col(h["obs/target_contrast_gene_name"]).astype(str)
    cond = col(h["obs/culture_condition"]).astype(str)
    n_de = col(h["obs/n_total_de_genes"])
    genes = col(h["var/gene_name"]).astype(str)
    rows = np.arange(len(target))
    if args.targets:
        keep = set(open(args.targets, encoding="utf-8").read().split())
        rows = rows[np.isin(target, list(keep))]
    print(f"rows {len(rows)} of {len(target)}, targets {len(set(target[rows]))}, genes {len(genes)}", flush=True)
    L = h["layers/log_fc"]
    lfc = np.empty((len(rows), len(genes)), np.float16)
    t0, done = time.time(), 0
    for a, b in runs(rows):
        lfc[a:b] = L[int(rows[a]):int(rows[b - 1]) + 1]
        if b // 5000 > done // 5000:
            print(f"  {b} / {len(rows)} rows, {time.time() - t0:.0f} s", flush=True)
        done = b
    np.savez_compressed(args.out, target=target[rows], cond=cond[rows], genes=genes, lfc=lfc, n_de=n_de[rows])
    print("saved", args.out, lfc.shape, f"{time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
