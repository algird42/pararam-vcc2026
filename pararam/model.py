"""Pararam v3: equal-weight mean of four transferred sources, scaled x1.3, target knocked down to 15%.

Targets that no source covers get the mean response of the other targets. The control cells of the new context
are used only as input (their mean expression); nothing is fitted to the context.
"""
import warnings

import numpy as np
import pandas as pd
import scipy.sparse as sp

from . import sources
from .transfer import knockdown_target

SCALE = 1.3
KNOCKDOWN_FRAC = 0.15
SOURCES = ("cd4t", "xatlas", "feng", "k562_gwps")
RECIPE = f"CD4+ T + X-Atlas + Feng + K562 GWPS, equal weights, x{SCALE}, target at {KNOCKDOWN_FRAC:.0%}"

# VCC 2026 contexts and the folder of the extracted data that holds their control cells
CONTEXTS = {"A": "vcc_2026_controls", "B": "vcc_2026_controls", "C": "vcc_2026_controls",
            "D": "vcc_2026_controls_final", "E": "vcc_2026_controls_final", "F": "vcc_2026_controls_final"}


def control_mean(X):
    """Mean log1p(CP10k) expression of control cells given as a raw count matrix (cells x genes)."""
    X = sp.csr_matrix(X).astype(np.float64)
    Xn = sp.diags(1e4 / np.maximum(np.asarray(X.sum(1)).ravel(), 1)) @ X
    Xn.data = np.log1p(Xn.data)
    return np.asarray(Xn.mean(0)).ravel()


def transfer_sources(paths, genes, perts, ctrl_mean, which=SOURCES):
    """Each source's response, transferred to the context: {name: (n_perts, n_genes) with NaN where missing}."""
    load = {"cd4t": lambda: sources.cd4t(paths.cd4t_lfc, genes, perts, ctrl_mean),
            "xatlas": lambda: sources.xatlas(paths.xatlas_dir, genes, perts, ctrl_mean),
            "feng": lambda: sources.feng(paths.feng_genomewide, genes, perts, ctrl_mean),
            "k562_gwps": lambda: sources.k562_gwps(paths.k562_gwps, genes, perts, ctrl_mean)}
    return {k: load[k]() for k in which}


def coverage(srcs):
    return {k: int((~np.isnan(v).all(1)).sum()) for k, v in srcs.items()}


def combine(srcs, perts, genes, ctrl_mean, scale=SCALE, frac=KNOCKDOWN_FRAC, reduce=np.nanmean):
    """Average the sources, fill uncovered targets with the mean response, scale, knock down the target."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        M = reduce(np.stack(list(srcs.values())), 0)
    none = np.isnan(M).all(1)
    M = np.nan_to_num(M)
    M[none] = M[~none].mean(0)
    D = knockdown_target(scale * M, perts, genes, ctrl_mean, frac).astype(np.float32)
    return D, none


def predict(paths, genes, perts, ctrl_mean, scale=SCALE):
    """Predict every target for one cell context. Returns a dict ready for np.savez_compressed."""
    genes, perts = np.asarray(genes).astype(str), np.asarray(perts).astype(str)
    srcs = transfer_sources(paths, genes, perts, ctrl_mean)
    D, none = combine(srcs, perts, genes, ctrl_mean, scale)
    return dict(delta=D.astype(np.float16), perts=perts, genes=genes, fallback_mean=none, scale=scale,
                ctrl_mean=np.asarray(ctrl_mean, np.float32), coverage=str(coverage(srcs)), recipe=RECIPE)


def predict_h5ad(paths, controls_h5ad, perts, control_label=None, pert_col=None):
    """Predict from an AnnData of raw counts. If pert_col is given, only cells labelled control_label are used."""
    import anndata as ad
    a = ad.read_h5ad(controls_h5ad)
    X = a.X if pert_col is None else a[a.obs[pert_col].astype(str).values == control_label].X
    return predict(paths, a.var_names.astype(str).values, perts, control_mean(X))


def predict_vcc_context(ctx, paths):
    """Predict all targets of one VCC 2026 context from the extracted challenge data."""
    V = paths.vcc_dir
    genes = pd.read_csv(V / "vcc_2026_controls" / "gene_names.csv").iloc[:, 0].astype(str).values
    folder = V / CONTEXTS[ctx]
    perts = pd.read_csv(folder / "pert_counts.csv")["target_gene"].astype(str).values
    res = predict_h5ad(paths, folder / f"context_{ctx}.h5ad", perts)
    assert (res["genes"] == genes).all(), "gene order differs from gene_names.csv"
    return res
