"""Moving a response measured in one cell context onto another one.

All responses are expressed as deltas in log1p(CP10k) space relative to the mean control of the target context.
A source response is carried over as a fold change in linear space, anchored to the target control mean.
"""
import numpy as np
import pandas as pd

EPS = 0.05


def log2fc_to_delta(l2, ctrl_mean, eps=EPS):
    """Apply a log2 fold change to the target control mean; return the delta in log1p space."""
    lin = np.expm1(ctrl_mean)
    return np.log1p(np.clip(2.0 ** l2 * (lin + eps) - eps, 0, None)) - ctrl_mean


def fold_change_transfer(d_src, m_src, m_tgt, eps=EPS):
    """Carry a log1p-space delta measured on control mean m_src over to control mean m_tgt as a fold change."""
    lin_s = np.expm1(m_src)
    lin_sp = np.expm1(np.clip(m_src + d_src, 0, None))
    fc = (lin_sp + eps) / (lin_s + eps)
    lin_t = np.expm1(m_tgt)
    return np.log1p(np.clip(fc * (lin_t + eps) - eps, 0, None)) - m_tgt


def knockdown_target(pred, perts, genes, ctrl_mean, frac=0.15):
    """Set the targeted gene itself to `frac` of its control expression (CRISPRi knockdown)."""
    pred = pred.copy()
    j = pd.Index(genes).get_indexer(perts)
    for i in np.where(j >= 0)[0]:
        m = ctrl_mean[j[i]]
        pred[i, j[i]] = np.log1p(frac * np.expm1(m)) - m
    return pred
