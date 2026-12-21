"""Inputs shared within a single run and data owned by one VASE workbook."""

from collections.abc import Collection
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd

from .gene_hit_rules import GeneHitRules
from .params import DEFAULTS, load_params
from .phenotypes import PhenotypeAnalysis, PhenotypeProfiles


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
    phenotype_permutations: int = DEFAULTS["phenotypes"]["permutations"]
    phenotype_seed: int = DEFAULTS["phenotypes"]["random_seed"]
    gencc: pd.DataFrame | None = None
    humap_scores: pd.DataFrame | None = None
    params: dict = field(default_factory=load_params)
    diagnoses: dict[str, set[str]] | None = None


@dataclass(slots=True, eq=False)
class VaseReport:
    """One workbook and its matching pedigree, with no current-report globals."""

    input_path: Path
    output_prefix: Path
    pedigree: pd.DataFrame
    families: dict[str, pd.DataFrame]
    options: ReportOptions = field(default_factory=ReportOptions)
    n_input_genes: int | None = None
    n_input_rows: int = 0
    n_panel_rows: int = 0
    predictor_means: pd.DataFrame | None = None
    undiagnosed_predictor_means: pd.DataFrame | None = None
    phenotype_analysis: PhenotypeAnalysis | None = None
    probands: frozenset[str] = field(init=False)
    male_probands: frozenset[str] = field(init=False)

    def __post_init__(self) -> None:
        affected = pd.to_numeric(self.pedigree["affected"], errors="coerce").eq(2)
        male = pd.to_numeric(self.pedigree["sex"], errors="coerce").eq(1)
        individuals = self.pedigree["individual_id"].astype(str)
        self.probands = frozenset(individuals[affected])
        self.male_probands = frozenset(individuals[affected & male])
