"""Pararam v3 = equal-weight mean of four transferred sources, scaled x1.3, target knocked down to 15%.

Targets that no source covers get the mean response of the other targets. Control cells of the context are
used only as input (their mean expression); no training on challenge data.
"""
import warnings

import numpy as np
import pandas as pd
import scipy.sparse as sp

from . import sources
from .transfer import knockdown_target

SCALE = 1.3
KNOCKDOWN_FRAC = 0.15
RECIPE = f"CD4+ T + X-Atlas + Feng + K562 GWPS, equal weights, x{SCALE}, target at {KNOCKDOWN_FRAC:.0%}"

# VCC 2026 contexts and the folder of the extracted data that holds their control cells
CONTEXTS = {"A": "vcc_2026_controls", "B": "vcc_2026_controls", "C": "vcc_2026_controls",
            "D": "vcc_2026_controls_final", "E": "vcc_2026_controls_final", "F": "vcc_2026_controls_final"}


def control_mean(h5ad_path, genes):
    """Mean log1p(CP10k) expression of the control cells."""
    import anndata as ad
    a = ad.read_h5ad(h5ad_path)
    assert (np.array(a.var_names.astype(str)) == genes).all(), "gene order differs from gene_names.csv"
    X = sp.csr_matrix(a.X).astype(np.float64)
    Xn = sp.diags(1e4 / np.maximum(np.asarray(X.sum(1)).ravel(), 1)) @ X
    Xn.data = np.log1p(Xn.data)
    return np.asarray(Xn.mean(0)).ravel()


def combine(srcs, perts, genes, ctrl_mean, scale=SCALE, frac=KNOCKDOWN_FRAC):
    """Average the sources, fill uncovered targets with the mean response, scale, knock down the target."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        M = np.nanmean(np.stack(list(srcs.values())), 0)
    none = np.isnan(M).all(1)
    M = np.nan_to_num(M)
    M[none] = M[~none].mean(0)
    D = knockdown_target(scale * M, perts, genes, ctrl_mean, frac).astype(np.float32)
    return D, none


def predict_context(ctx, paths):
    """Predict all targets of one VCC 2026 context. Returns a dict ready for np.savez_compressed."""
    V = paths.vcc_dir
    genes = pd.read_csv(V / "vcc_2026_controls" / "gene_names.csv").iloc[:, 0].astype(str).values
    folder = V / CONTEXTS[ctx]
    perts = pd.read_csv(folder / "pert_counts.csv")["target_gene"].astype(str).values
    cm = control_mean(folder / f"context_{ctx}.h5ad", genes)
    srcs = {"cd4t": sources.cd4t(paths.cd4t_lfc, genes, perts, cm),
            "xatlas": sources.xatlas(paths.xatlas_dir, genes, perts, cm),
            "feng": sources.feng(paths.feng_genomewide, genes, perts, cm),
            "k562_gwps": sources.k562_gwps(paths.k562_gwps, genes, perts, cm)}
    coverage = {k: int((~np.isnan(v).all(1)).sum()) for k, v in srcs.items()}
    D, none = combine(srcs, perts, genes, cm)
    return dict(delta=D.astype(np.float16), perts=perts, genes=genes, fallback_mean=none, scale=SCALE,
                ctrl_mean=cm.astype(np.float32), coverage=str(coverage), recipe=RECIPE)
