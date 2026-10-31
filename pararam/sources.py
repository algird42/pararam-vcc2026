"""The four public Perturb-seq sources used by Pararam v3.

Each function returns an array (n_perts, n_genes) of deltas in the target context, NaN where the source
has no measurement for that target or gene.
"""
import warnings

import numpy as np
import pandas as pd

from .transfer import EPS, fold_change_transfer, log2fc_to_delta


def _from_log2fc(table_genes, table_keys, lfc_rows, genes, perts, ctrl_mean):
    gi = pd.Index(table_genes).get_indexer(genes)
    out = np.full((len(perts), len(genes)), np.nan, np.float32)
    have = gi >= 0
    for i, p in enumerate(perts):
        rows = lfc_rows(p)
        if rows is None:
            continue
        out[i, have] = log2fc_to_delta(rows[gi[have]].astype(np.float64), ctrl_mean[have])
    return out


def cd4t(path, genes, perts, ctrl_mean):
    """CD4+ T Perturb-seq (Zhu, Dann et al., Cell 2026; 10x Flex). Mean log2FC over Rest / Stim8hr / Stim48hr."""
    z = np.load(path, allow_pickle=True)
    target, lfc = z["target"].astype(str), z["lfc"]

    def rows(p):
        r = np.where(target == p)[0]
        return np.nanmean(lfc[r].astype(np.float32), 0) if len(r) else None

    return _from_log2fc(z["genes"].astype(str), target, rows, genes, perts, ctrl_mean)


def feng(path, genes, perts, ctrl_mean):
    """Feng 2026 genome-wide CRISPRi screen in iPSC (log2FC per target)."""
    z = np.load(path, allow_pickle=True)
    keys = pd.Index(z["keys"].astype(str))
    lfc = z["lfc"]

    def rows(p):
        j = keys.get_indexer([p])[0]
        return lfc[j] if j >= 0 else None

    return _from_log2fc(z["genes"].astype(str), keys, rows, genes, perts, ctrl_mean)


def xatlas(folder, genes, perts, ctrl_mean, contexts=("hct116", "hek293t")):
    """X-Atlas/Orion (Xaira 2025; HCT116 and HEK293T). Fold-change transfer, averaged over the two contexts."""
    xs = []
    for name in contexts:
        d = np.load(f"{folder}/{name}.npz", allow_pickle=True)
        gi = pd.Index(d["genes"].astype(str)).get_indexer(genes)
        pi = pd.Index(d["perts"].astype(str)).get_indexer(perts)
        X = np.full((len(perts), len(genes)), np.nan, np.float32)
        X[np.ix_(pi >= 0, gi >= 0)] = d["delta"][np.ix_(pi[pi >= 0], gi[gi >= 0])].astype(np.float32)
        cm = np.full(len(genes), np.nan, np.float32)
        cm[gi >= 0] = d["ctrl_mean"][gi[gi >= 0]]
        with np.errstate(all="ignore"):
            f = fold_change_transfer(np.nan_to_num(X), np.nan_to_num(cm), ctrl_mean)
        f[np.isnan(X) | np.isnan(cm)[None]] = np.nan
        xs.append(f)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return np.nanmean(np.stack(xs), 0)


def k562_gwps(path, genes, perts, ctrl_mean):
    """K562 genome-wide Perturb-seq (Replogle et al. 2022), raw pseudobulk -> log2FC to non-targeting control."""
    z = np.load(path, allow_pickle=True)
    X = z["X"].astype(np.float64)
    gene = z["gene"].astype(str)
    sym = z["var_gene_name"].astype(str)
    X = X / X.sum(1, keepdims=True) * 1e4
    nt = np.char.startswith(np.char.lower(gene), "non-targeting")
    ctrl = X[nt].mean(0)
    tg = np.array(sorted(set(gene[~nt])))
    M = np.stack([X[gene == t].mean(0) for t in tg])
    l2 = np.log2((M + EPS) / (ctrl + EPS))
    _, first = np.unique(sym, return_index=True)   # duplicated gene symbols: keep the first
    keep = np.sort(first)
    sym, l2 = sym[keep], l2[:, keep]

    gi = pd.Index(sym).get_indexer(genes)
    pi = pd.Index(tg).get_indexer(perts)
    out = np.full((len(perts), len(genes)), np.nan)
    rows, cols = np.where(pi >= 0)[0], np.where(gi >= 0)[0]
    x = l2[pi[rows]][:, gi[cols]]
    out[np.ix_(rows, cols)] = log2fc_to_delta(x, np.asarray(ctrl_mean, np.float64)[cols][None])
    return out
