"""Niche model (Williams & Martinez 2000) — generator and food-web metrics."""

from niche_model.model import generate_web
from niche_model.metrics import compute_metrics, METRIC_NAMES

__all__ = ["generate_web", "compute_metrics", "METRIC_NAMES"]
