"""VCF sample fields and the genotype conventions used by VASE UI.

FORMAT-aware consumers use the called ALT indices, even for partial calls.
The historical workbook and cohort summaries instead receive GT-first raw
strings. Keep their eligibility rules explicit until counts are revalidated.
"""

import ast
from dataclasses import dataclass
from functools import lru_cache
import re


# This is the existing report column discovery rule, not a test for a valid GT.
PROBAND_FIELD_PATTERN = re.compile(r"^(?:\d+/\d+|\./\.|None/None):.*")
_SEPARATOR = re.compile(r"[/|]")
_QUALITY = re.compile(r"\d+(?:\.\d+)?")


@dataclass(frozen=True, slots=True)
class Genotype:
    """Keep the original field text as well as the alleles in GT order."""

    gt: str
    alleles: tuple[str, ...]
    ad: str = "."
    dp: str = "."
    gq: str = "."

    @property
    def phased(self) -> bool:
        return "|" in self.gt

    @property
    def is_missing(self) -> bool:
        return not any(a.isdecimal() for a in self.alleles)

    @property
    def is_partial(self) -> bool:
        return not self.is_missing and not all(a.isdecimal() for a in self.alleles)

    @property
    def is_reference(self) -> bool:
        return all(a == "0" for a in self.alleles)

    @property
    def is_carrier(self) -> bool:
        """A known ALT is sufficient for plots, including partially called genotypes."""
        return any(a.isdecimal() and int(a) > 0 for a in self.alleles)

    @property
    def alternate_indices(self) -> tuple[int, ...]:
        """Distinct one-based ALT indices in the order used by the ALT field."""
        return tuple(sorted({int(a) for a in self.alleles if a.isdecimal() and int(a) > 0}))

    @property
    def zygosity(self) -> str | None:
        """Classify complete haploid and diploid calls without inferring sex or linkage."""
        if not all(a.isdecimal() for a in self.alleles):
            return None
        if self.is_reference:
            return "Reference"
        return self._alternate_zygosity()

    def _alternate_zygosity(self) -> str | None:
        if len(self.alleles) == 1:
            return "Haploid alternate"
        if len(self.alleles) == 2:
            return "Homozygous alternate" if self.alleles[0] == self.alleles[1] else "Heterozygous"
        return None

    @property
    def depth(self) -> int | None:
        return int(self.dp) if self.dp.isdecimal() else None

    @property
    def quality(self) -> float | None:
        return float(self.gq) if _QUALITY.fullmatch(self.gq) else None

    @property
    def depth_fields(self) -> list[str]:
        """Return REF followed by the ALT depths, preserving the worksheet text."""
        return self.ad.split(",")

    @property
    def allele_depths(self) -> tuple[int | None, ...]:
        """Keep missing AD positions so that ALT indices still address the right depth."""
        return tuple(int(d) if d.isdecimal() else None for d in self.depth_fields)

    @property
    def allele_balance(self) -> float | None:
        """Called ALT reads divided by REF plus called ALT reads for REF/ALT only."""
        if len(self.alleles) != 2 or "0" not in self.alleles:
            return None
        called = self.alternate_indices
        if not called:
            return None
        alt = called[0]
        depths = self.allele_depths
        if alt >= len(depths):
            return None
        ref_reads, alt_reads = depths[0], depths[alt]
        if ref_reads is None or alt_reads is None or not (ref_reads + alt_reads):
            return None
        return alt_reads / (ref_reads + alt_reads)

    @property
    def workbook_zygosity(self) -> str | None:
        """The Excel columns count only literal unphased 0/1 and 1/1."""
        if self.gt == "0/1":
            return "Heterozygous"
        if self.gt == "1/1":
            return "Homozygous alternate"
        return None

    @property
    def is_cohort_carrier(self) -> bool:
        """The TSV excludes empty, dot and all-reference calls, including partial GTs."""
        return not self.is_reference and all(a not in {"", "."} for a in self.alleles)

    @property
    def cohort_zygosity(self) -> str | None:
        """Preserve literal token comparison even for non-numeric legacy TSV inputs."""
        return self._alternate_zygosity() if self.is_cohort_carrier else None


def hemizygous_if_x_linked(zygosity: str | None, *, male: bool) -> bool:
    """Identify candidates before the gene lookup, including male homozygotes."""
    return male and zygosity in {"Haploid alternate", "Homozygous alternate"}


def sample_calls(merged: str | dict) -> dict:
    """Read either form of the raw sample dictionary in the merged2 column."""
    return merged if isinstance(merged, dict) else ast.literal_eval(merged)


@lru_cache(maxsize=128)
def _format_fields(format_string: str) -> tuple[str, ...]:
    """Reuse common FORMAT layouts without retaining any sample data."""
    return tuple(format_string.split(":"))


def parse_genotype(
    sample: object, format_string: object = "GT", *, last_field: bool = False
) -> Genotype:
    """Read GT, AD, DP and GQ according to FORMAT, defaulting to GT-first raw calls.

    A missing FORMAT or absent GT supplies no genotype. For repeated field
    names, annotations use the first occurrence and plots use the last
    supplied occurrence, even if the sample has fewer fields than FORMAT.
    """
    value = str(sample)
    layout = str(format_string)
    if layout == "GT":
        gt = value.partition(":")[0]
        return Genotype(gt, tuple(_SEPARATOR.split(gt)))

    pairs = zip(_format_fields(layout), value.split(":"))
    fields = {}
    for name, field in pairs:
        if last_field or name not in fields:
            fields[name] = field
    gt = fields.get("GT", ".")
    return Genotype(
        gt, tuple(_SEPARATOR.split(gt)),
        fields.get("AD", "."), fields.get("DP", "."), fields.get("GQ", "."),
    )
