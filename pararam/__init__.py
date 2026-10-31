"""Pararam v3: zero-shot prediction of CRISPRi transcriptional responses in an unseen cell context."""
from .model import KNOCKDOWN_FRAC, RECIPE, SCALE, predict, predict_h5ad

__all__ = ["predict", "predict_h5ad", "RECIPE", "SCALE", "KNOCKDOWN_FRAC"]
__version__ = "3.0.0"
