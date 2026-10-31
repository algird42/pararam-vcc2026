"""Convert the Feng 2026 genome-wide iPSC CRISPRi screen to a compact table.

    python prepare_feng.py GenomeWideScreen_LFC_byGene.tsv.gz OUT.npz [GENES.csv]

The TSV comes from the Hugging Face dataset Boom5426/KOLF (feng2026_ipsc_crispri_map/lfc/). It is a long table
(target, measured gene, log2FC); the column names are detected automatically. Writes OUT.npz with
genes, keys (targets) and lfc (targets x genes, float16). GENES.csv (optional, first column) restricts the genes.
"""
import sys

import numpy as np
import pandas as pd


def detect(cols, sample):
    low = {c: c.lower() for c in cols}
    num = [c for c in cols if pd.api.types.is_numeric_dtype(sample[c])]
    txt = [c for c in cols if c not in num]
    pick = lambda keys, pool: next((c for c in pool if any(k in low[c] for k in keys)), None)  # noqa: E731
    target = pick(("target", "perturb", "knock", "guide"), txt)
    gene = pick(("gene", "feature", "express"), [c for c in txt if c != target])
    lfc = pick(("lfc", "logfc", "log2", "fold"), num) or (num[0] if num else None)
    return target, gene, lfc


def main(src, out, genes_csv=None):
    head = pd.read_csv(src, sep="\t", nrows=2000)
    target, gene, lfc = detect(list(head.columns), head)
    print("columns:", list(head.columns), "-> target", target, "| gene", gene, "| log2FC", lfc, flush=True)
    if None in (target, gene, lfc):
        raise SystemExit("could not detect the target / gene / log2FC columns")
    keep = set(pd.read_csv(genes_csv).iloc[:, 0].astype(str)) if genes_csv else None
    parts = []
    for ch in pd.read_csv(src, sep="\t", usecols=[target, gene, lfc], chunksize=2_000_000):
        if keep is not None:
            ch = ch[ch[gene].isin(keep)]
        ch[lfc] = ch[lfc].astype(np.float16)
        parts.append(ch)
        print("rows read:", sum(len(x) for x in parts), flush=True)
    df = pd.concat(parts)
    df = df.drop_duplicates([target, gene])
    keys = np.array(sorted(df[target].astype(str).unique()))
    genes = np.array(sorted(df[gene].astype(str).unique()))
    ki = pd.Index(keys).get_indexer(df[target].astype(str))
    gi = pd.Index(genes).get_indexer(df[gene].astype(str))
    M = np.full((len(keys), len(genes)), np.nan, np.float16)
    M[ki, gi] = df[lfc].values
    np.savez_compressed(out, genes=genes, keys=keys, lfc=M)
    print("saved", out, M.shape, flush=True)

if __name__ == "__main__":
    if len(sys.argv) not in (3, 4):
        raise SystemExit(__doc__)
    main(*sys.argv[1:])
