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


def generate(controls, pred, context=None, n_cells=N_CELLS, escape=ESCAPE, seed=0, n_controls=None,
             target_col="target_gene", control_label="non-targeting"):
    """Simulate cells for every target in `pred` from `controls` (AnnData or .h5ad path, raw counts, control cells
    only). n_controls: how many control cells to include in the output (None = all of them, 0 = none)."""
    import anndata as ad
    rng = np.random.default_rng(seed)
    a = ad.read_h5ad(controls) if not isinstance(controls, ad.AnnData) else controls
    genes = np.asarray(pred["genes"]).astype(str)
    assert (np.array(a.var_names.astype(str)) == genes).all(), "gene order differs between controls and prediction"
    Cm = sp.csr_matrix(a.X).astype(np.float32)
    lib = np.asarray(Cm.sum(1)).ravel()
    frac = np.asarray(Cm.sum(0)).ravel() / Cm.sum()
    mean0 = np.asarray(pred["ctrl_mean"], np.float64)
    lin0 = np.expm1(mean0)
    blocks, labels = [], []
    if n_controls is None or n_controls > 0:
        keep = np.arange(Cm.shape[0]) if n_controls is None else rng.choice(Cm.shape[0], n_controls,
                                                                              replace=Cm.shape[0] < n_controls)
        blocks.append(Cm[keep])
        labels += [control_label] * len(keep)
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
    obs = pd.DataFrame({target_col: pd.Categorical(labels)}, index=[f"pred_{i:07d}" for i in range(len(labels))])
    if context is not None:
        obs["context"] = context
        obs.index = f"{context}_" + obs.index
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
