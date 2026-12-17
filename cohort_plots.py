"""Compatibility imports for callers of the original cohort plotting module."""

from vase_ui.plots.cohort import additional_figures, inheritance_stack
from vase_ui.plots.common import (
    CATEGORIES, CHAR, COHORT, COLORS, FREQ, INK, PRED, QC, TEAL, VARIANT,
    categories, histogram, labels, panel,
)
from vase_ui.plots.pathogenicity import SCORES, correlation, numbers, score_table
from vase_ui.plots.quality_control import Carrier, carrier_calls
from vase_ui.plots.variant_characteristics import variant_types

__all__ = [
    "CATEGORIES", "CHAR", "COHORT", "COLORS", "FREQ", "INK", "PRED", "QC",
    "SCORES", "TEAL", "VARIANT", "Carrier", "additional_figures", "carrier_calls",
    "categories", "correlation", "histogram", "inheritance_stack", "labels",
    "numbers", "panel", "score_table", "variant_types",
]
