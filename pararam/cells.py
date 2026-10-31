"""Turning predicted mean responses into single cells in the VCC 2026 submission format.

For each target, 400 cells are drawn from the real control cells of the context. Counts of each gene are thinned
(binomial) where the gene goes down and topped up (Poisson) where it goes up, so the cell mean matches the
predicted fold change. 25% of cells "escape" the perturbation; the mix keeps the mean unchanged.
"""
import numpy as np
import pandas as pd
import scipy.sparse as sp

N_CELLS = 400
ESCAPE = 0.25


def generate(ctrl_h5ad, pred, ctx, n_cells=N_CELLS, escape=ESCAPE, seed=0, with_controls=True):
    import anndata as ad
    rng = np.random.default_rng(seed)
    a = ad.read_h5ad(ctrl_h5ad)
    genes = np.asarray(pred["genes"]).astype(str)
    assert (np.array(a.var_names.astype(str)) == genes).all(), "gene order differs between controls and prediction"
    Cm = sp.csr_matrix(a.X).astype(np.float32)
    lib = np.asarray(Cm.sum(1)).ravel()
    frac = np.asarray(Cm.sum(0)).ravel() / Cm.sum()
    mean0 = np.asarray(pred["ctrl_mean"], np.float64)
    lin0 = np.expm1(mean0)
    blocks, labels = ([Cm], ["non-targeting"] * Cm.shape[0]) if with_controls else ([], [])
    D = np.asarray(pred["delta"], np.float64)
    for i, p in enumerate(np.asarray(pred["perts"]).astype(str)):
        f = np.expm1(np.clip(mean0 + D[i], 0, None)) / np.maximum(lin0, 1e-9)
        f = np.where(lin0 < 1e-6, 1.0, np.clip(f, 0, 50))
        rows = rng.choice(Cm.shape[0], n_cells, replace=True)
        X = Cm[rows].toarray()
        F = np.repeat(f[None], n_cells, 0)
        # responders / escapers with the mean preserved: if f >= escape, escapers stay unchanged;
        # if f < escape, responders go to zero and escapers get f / escape
        esc = rng.random(n_cells) < escape
        F_esc = np.where(f >= escape, 1.0, f / escape)
        F = np.clip(1 + (F - 1) / (1 - escape), 0, None)
        F[esc] = F_esc
        X = rng.binomial(X.astype(np.int64), np.minimum(F, 1.0)).astype(np.float32)
        X += rng.poisson(lib[rows][:, None] * frac[None] * np.maximum(F - 1.0, 0)).astype(np.float32)
        blocks.append(sp.csr_matrix(X))
        labels += [p] * n_cells
    X = sp.vstack(blocks).tocsr()
    obs = pd.DataFrame({"target_gene": pd.Categorical(labels), "context": ctx},
                       index=[f"{ctx}_pred_{i:07d}" for i in range(len(labels))])
    return ad.AnnData(X, obs=obs, var=pd.DataFrame(index=genes))


def merge(adatas, n_cells=N_CELLS):
    """One file for all contexts, without control cells (the submission is rejected if it contains them)."""
    import anndata as ad
    parts = [a[a.obs["target_gene"].astype(str).values != "non-targeting"].copy() for a in adatas]
    m = ad.concat(parts, join="outer")
    m.obs["context"] = m.obs["context"].astype(str).astype("category")
    m.obs["target_gene"] = m.obs["target_gene"].astype(str).astype("category")
    assert m.obs.groupby(["context", "target_gene"], observed=True).size().eq(n_cells).all()
    return m
