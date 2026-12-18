"""Inputs shared within a single run and data owned by one VASE workbook."""

from collections.abc import Collection
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd

from .gene_hit_rules import GeneHitRules
from .phenotypes import PhenotypeProfiles


@dataclass(frozen=True, slots=True, eq=False)
class ReportOptions:
    """Read-only inputs loaded once per invocation.

    None denotes an omitted list. A supplied file with no entries must
    remain distinct for both panel filtering and the undiagnosed view.
    """

    gene_panel: Collection[str] | None = None
    undiagnosed_ids: frozenset[str] | None = None
    go_scores: pd.DataFrame | None = None
    panel_filter: bool = False
    phenotypes: PhenotypeProfiles | None = None
    offline: bool = False
    gene_hit_rules: GeneHitRules | None = None


@dataclass(slots=True, eq=False)
class VaseReport:
    """One workbook and its matching pedigree, with no current-report globals."""

    input_path: Path
    output_prefix: Path
    pedigree: pd.DataFrame
    families: dict[str, pd.DataFrame]
    options: ReportOptions = field(default_factory=ReportOptions)
    n_input_genes: int | None = None
    predictor_means: pd.DataFrame | None = None
    probands: frozenset[str] = field(init=False)
    male_probands: frozenset[str] = field(init=False)

    def __post_init__(self) -> None:
        # Keep the worksheet and plot selection rules. The cohort TSV applies
        # its own numeric coercion to the complete PED, including parent rows.
        affected = self.pedigree["affected"].eq(2)
        male = self.pedigree["sex"].eq(1)
        self.probands = frozenset(self.pedigree.loc[affected, "individual_id"])
        self.male_probands = frozenset(self.pedigree.loc[affected & male, "individual_id"])
