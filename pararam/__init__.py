"""Pararam v3: transfer-based perturbation response model for the Virtual Cell Challenge 2026."""
from .model import predict_context, RECIPE, SCALE, KNOCKDOWN_FRAC

__all__ = ["predict_context", "RECIPE", "SCALE", "KNOCKDOWN_FRAC"]
__version__ = "3.0.0"
