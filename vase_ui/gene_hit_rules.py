"""Read plain-text gene filters and apply only the supported operations to columns."""

import ast
from collections.abc import Iterable
from dataclasses import dataclass, field
import math
import operator
from pathlib import Path
import re

import pandas as pd

from .gencc import GENCC_FLAGS, GENCC_LABELS
from .reference_data import DATA_DIR
from .scoring import score_fingerprint


DEFAULT_RULES = DATA_DIR / "default_candidate_genes.rules"
CANDIDATE_COLUMNS = {
    "Gene": "Gene",
    "full_name": "full_name",
    "gene_length": "gene_length",
    "n_families": "n_families",
    "n_unique_alleles": "n_alts",
    "n_de_novo_variants": "n_de_novos",
    "n_comp_het_probands": "n_comp_hets",
    "n_hom_probands": "n_homs",
    "n_recurrent": "n_recurrent",
    "n_chrX_hemizygotes": "n_hemizygotes",
    "mean_go_enrichment": "mean_go_enrichment",
    "mean_phenotype_similarity": "mean_HPO_overlap",
}
_PREDICTORS = {"mean_AlphaMissense": "AlphaMissense", "mean_ESM1b": "ESM1b"}
_TEXT = {"Gene", "uniprot", "full_name", *GENCC_LABELS}
_BOOLEANS = {"in_panel", "mango_is_seed", "humap_is_seed", *GENCC_FLAGS}
_SUBSET_FIELDS = {
    "total_n_variants", "n_unique_variants", "n_de_novo_calls", "n_clinvar_pathogenic",
    "n_het_probands", "n_phenotype_pairs", "mean_phenotype_similarity",
    "expected_HPO_overlap", "HPO_overlap_difference", "HPO_empirical_p", "HPO_FDR",
    "n_phenotyped_families",
    *(name for name in CANDIDATE_COLUMNS if name.startswith("n_")),
}


def is_boolean_field(name: str) -> bool:
    """Identify boolean gene annotations shared by candidate rules and Excel output."""
    return name in _BOOLEANS or name.startswith("shared_gene_")


def _column_names(workbooks: Iterable[str]) -> dict[str, str]:
    """Accept summary headers and the shorter aliases on the candidate sheet."""
    names = {
        *_TEXT, *_BOOLEANS, *_PREDICTORS, "gene_length", "f_enrichment",
        "p_enrichment", "c_enrichment", "mean_go_enrichment", "mean_go_enrichment_norm",
        "humap_score", "humap_score_norm", *_SUBSET_FIELDS,
    }
    aliases = {name: name for name in names}
    aliases.update({short: source for source, short in CANDIDATE_COLUMNS.items()})
    for name, source in list(aliases.items()):
        if source in _SUBSET_FIELDS:
            aliases[name + "_undiagnosed"] = source + "_undiagnosed"
    for filename in workbooks:
        for prefix in ("shared_gene_", "n_isec_"):
            aliases[prefix + filename] = prefix + filename
    return aliases


class _Columns:
    """Load referenced series on demand, preserving missing values through negation."""

    def __init__(self, summary: pd.DataFrame, predictors: pd.DataFrame):
        self.index = summary.index
        self.summary = summary
        self.genes = summary.get("Gene", pd.Series(index=self.index, dtype="string"))
        self.predictors = predictors
        self.cache: dict[str, pd.Series] = {}

    def __getitem__(self, name: str) -> pd.Series:
        if name not in self.cache:
            self.cache[name] = self._read(name)
        return self.cache[name]

    def _read(self, name: str) -> pd.Series:
        if name in _PREDICTORS:
            scores = self.predictors.get(_PREDICTORS[name])
            raw = self.genes.map(scores) if scores is not None else None
        else:
            raw = self.summary.get(name)
        if name in _TEXT:
            text = pd.Series(raw, index=self.index, dtype="string")
            text = text.mask(text.str.strip().eq(""))
            return text.str.strip().str.upper() if name == "Gene" else text
        if is_boolean_field(name):
            return pd.Series(raw, index=self.index, dtype="boolean")
        values = pd.to_numeric(pd.Series(raw, index=self.index), errors="coerce").astype("Float64")
        # Preserve strict cutoffs when averaging introduces floating-point noise.
        if name in ("mean_go_enrichment", "mean_AlphaMissense", "mean_ESM1b"):
            return values.round(14 if name == "mean_ESM1b" else 15)
        return values


_ARITHMETIC = {ast.Add: operator.add, ast.Sub: operator.sub, ast.Mult: operator.mul, ast.Div: operator.truediv}
_COMPARISONS = {
    ast.Eq: operator.eq, ast.NotEq: operator.ne, ast.Lt: operator.lt,
    ast.LtE: operator.le, ast.Gt: operator.gt, ast.GtE: operator.ge,
}
_DTYPES = {str: "string", float: "Float64", bool: "boolean"}


def _literal(node: ast.expr) -> str | float | bool:
    if isinstance(node, ast.Constant) and isinstance(node.value, (str, bool)):
        return node.value
    sign = 1
    if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.USub, ast.UAdd)):
        sign = -1 if isinstance(node.op, ast.USub) else 1
        node = node.operand
    if isinstance(node, ast.Constant) and type(node.value) in (int, float) and math.isfinite(node.value):
        return sign * float(node.value)
    raise ValueError("expected a number, quoted string or boolean")


def _predicate(node: ast.expr, columns: _Columns) -> pd.Series:
    result = _evaluate(node, columns)
    if result.dtype != "boolean":
        raise ValueError("expected a comparison or boolean condition")
    return result


def _evaluate(node: ast.expr, columns: _Columns) -> pd.Series:
    """Interpret a restricted expression tree. Never compile or execute file contents."""
    if isinstance(node, ast.Name):
        return columns[node.id]
    if isinstance(node, ast.Constant):
        value = _literal(node)
        return pd.Series(value, index=columns.index, dtype=_DTYPES[type(value)])
    if isinstance(node, ast.BoolOp):
        combine = operator.and_ if isinstance(node.op, ast.And) else operator.or_
        result = _predicate(node.values[0], columns)
        for part in node.values[1:]:
            result = combine(result, _predicate(part, columns))
        return result
    if isinstance(node, ast.UnaryOp):
        if isinstance(node.op, ast.Not):
            return ~_predicate(node.operand, columns)
        value = _evaluate(node.operand, columns)
        if value.dtype == "Float64" and isinstance(node.op, (ast.USub, ast.UAdd)):
            return -value if isinstance(node.op, ast.USub) else value
    if isinstance(node, ast.BinOp) and type(node.op) in _ARITHMETIC:
        left, right = _evaluate(node.left, columns), _evaluate(node.right, columns)
        if left.dtype != "Float64" or right.dtype != "Float64":
            raise ValueError("arithmetic requires numeric operands")
        if isinstance(node.op, ast.Div):
            right = right.mask(right == 0)
        return _ARITHMETIC[type(node.op)](left, right)
    if isinstance(node, ast.Compare) and len(node.ops) == 1:
        left = _evaluate(node.left, columns)
        op, other = node.ops[0], node.comparators[0]
        if isinstance(op, (ast.Is, ast.IsNot)):
            if not isinstance(other, ast.Constant) or other.value is not None:
                raise ValueError("use IS NULL or IS NOT NULL")
            return (left.isna() if isinstance(op, ast.Is) else left.notna()).astype("boolean")
        if isinstance(op, (ast.In, ast.NotIn)):
            items = other.elts if isinstance(other, ast.Tuple) else [other]
            values = [_literal(item) for item in items]
            if not values or any(_DTYPES[type(v)] != left.dtype for v in values):
                raise ValueError("IN requires a list of literal values matching the column type")
            if isinstance(node.left, ast.Name) and node.left.id == "Gene":
                values = [v.strip().upper() for v in values]
            matches = left.isin(values).astype("boolean").mask(left.isna())
            return ~matches if isinstance(op, ast.NotIn) else matches
        if type(op) in _COMPARISONS:
            right = _evaluate(other, columns)
            if left.dtype != right.dtype:
                raise ValueError("comparison requires operands of the same type")
            if isinstance(node.left, ast.Name) and node.left.id == "Gene":
                right = right.str.strip().str.upper()
            elif isinstance(other, ast.Name) and other.id == "Gene":
                left = left.str.strip().str.upper()
            return _COMPARISONS[type(op)](left, right)
    raise ValueError("unsupported expression or operator")


_KEYWORDS = {"AND": "and", "OR": "or", "NOT": "not", "IN": "in", "IS": "is",
             "NULL": "None", "TRUE": "True", "FALSE": "False"}
# Preserve strings verbatim when translating keywords and quoting workbook headers.
_TOKEN = re.compile(r'''"(?:[^"\\]|\\.)*"|'(?:[^'\\]|\\.)*'|`[^`]+`|#.*|\b[A-Za-z_]\w*\b''')


def _parse(line: str, names: dict[str, str]) -> ast.expr:
    quoted = {}

    def translate(match: re.Match) -> str:
        word = match.group()
        if word.startswith("`"):
            key = f"_quoted_{len(quoted)}"
            quoted[key] = word[1:-1]
            return key
        return _KEYWORDS.get(word.upper(), word)

    expression = ast.parse(_TOKEN.sub(translate, line), mode="eval").body
    for node in ast.walk(expression):
        if isinstance(node, ast.Name):
            name = quoted.get(node.id, node.id)
            if name not in names and re.fullmatch(r"(?:MANGO(?:_[FPC])?|huMAP)_\d+_recovery", name):
                raise ValueError(f"No saved cutoff for {name}. Use matching optimised_params.toml and a target from 1 to 100")
            if name not in names:
                raise ValueError(f"unknown gene column {name!r}")
            node.id = names[name]
    return expression


@dataclass(frozen=True, slots=True)
class _Rule:
    name: str
    expression: str
    condition: ast.expr


def _match_names(matches: pd.DataFrame) -> list[str]:
    """Collect every matching rule in file order, regardless of the summary index."""
    names = [[] for _ in range(len(matches))]
    for rule, mask in matches.items():
        for position in mask.to_numpy(dtype=bool).nonzero()[0]:
            names[position].append(rule)
    return ["; ".join(row) for row in names]


@dataclass(frozen=True, slots=True)
class GeneHitRules:
    include: tuple[_Rule, ...]
    exclude: tuple[_Rule, ...]
    cutoffs: dict[str, float] = field(default_factory=dict)

    def check_scores(self, params, go, humap):
        """Reject missing or mismatched score tables before applying recovery rules."""
        for name, prefix, scores in (("go", "MANGO_", go), ("humap", "huMAP_", humap)):
            if not any(key.startswith(prefix) for key in self.cutoffs):
                continue
            if scores is None:
                raise ValueError(f"Recovery rules require matching {name} scores")
            expected = params.get("recovery_fingerprints", {}).get(name)
            if expected != score_fingerprint(name, scores):
                raise ValueError(f"The {name} scores do not match the saved recovery thresholds")

    def select(self, summary: pd.DataFrame, predictors: pd.DataFrame) -> pd.Series:
        return self.evaluate(summary, predictors)[0]

    def evaluate(
        self, summary: pd.DataFrame, predictors: pd.DataFrame, cohort: str = "all",
    ) -> tuple[pd.Series, pd.DataFrame, pd.DataFrame]:
        """Return the final mask, evidence aligned to summary rows and one row per rule.

        Count unknown results before treating them as non-matches for selection.
        A rule's unique contribution is the number of final decisions that would
        change if that rule alone were removed.
        """
        columns = _Columns(summary, predictors)
        for key, value in self.cutoffs.items():
            columns.cache[key] = pd.Series(value, index=summary.index, dtype="Float64")
        results = {rule.name: _predicate(rule.condition, columns)
                   for rule in (*self.include, *self.exclude)}

        def matches(rules: tuple[_Rule, ...]) -> pd.DataFrame:
            return pd.DataFrame(
                {rule.name: results[rule.name].fillna(False) for rule in rules},
                index=summary.index,
            )

        inclusions, exclusions = matches(self.include), matches(self.exclude)
        hits = inclusions.sum(axis=1).astype("int64")
        vetoes = exclusions.sum(axis=1).astype("int64")
        selected = (hits.gt(0) & vetoes.eq(0)).astype("boolean")
        excluded = hits.gt(0) & vetoes.gt(0)
        evidence = pd.DataFrame({
            "cohort": cohort, "Gene": columns.genes,
            "matched_rules": _match_names(inclusions),
            "exclusion_rules": _match_names(exclusions),
            "n_matched_rules": hits, "selected": selected,
            **{name: values for name, values in columns.cache.items() if name != "Gene"},
        }, index=summary.index)

        rows = []
        for kind, rules, unique in (
            ("include", self.include, selected & hits.eq(1)),
            ("exclude", self.exclude, excluded & vetoes.eq(1)),
        ):
            for rule in rules:
                result = results[rule.name]
                rows.append({
                    "cohort": cohort, "rule": rule.name, "type": kind,
                    "expression": rule.expression, "n_genes": len(summary),
                    "n_passed": int(result.sum()), "n_failed": int((~result).sum()),
                    "n_missing": int(result.isna().sum()),
                    "n_selected": int((result & selected).sum()),
                    "n_excluded": int((result & excluded).sum()),
                    "n_unique": int((result & unique).sum()),
                })
        return selected, evidence, pd.DataFrame(rows)


def load_gene_hit_rules(path: str | Path | None = None, *, workbooks: Iterable[str] = (),
                        recovery_cutoffs=None) -> GeneHitRules:
    """Validate the whole file before loading cohorts. Optional fields may be missing."""
    source = DEFAULT_RULES if path is None else Path(path)
    names = _column_names(workbooks)
    variables = {f"{model}_{target}_recovery": value for model, table in (recovery_cutoffs or {}).items()
                 for target, value in table.items()}
    names.update({key: key for key in variables})
    include, exclude = [], []
    empty = _Columns(pd.DataFrame(), pd.DataFrame())
    used_names = set()
    pending_name, header_line = None, 0
    for number, raw in enumerate(source.read_text(encoding="utf-8-sig").splitlines(), 1):
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        if line.startswith("["):
            if pending_name is not None:
                raise ValueError(f"{source}:{header_line}: expected an expression after [{pending_name}]")
            header = re.fullmatch(r"\[([^\[\]]*)\]\s*(?:#.*)?", line)
            if not header or not header[1].strip():
                raise ValueError(f"{source}:{number}: expected a non-empty [rule name]")
            pending_name, header_line = header[1].strip(), number
            continue
        name = pending_name or f"Rule {number}"
        if name.casefold() in used_names:
            location = header_line if pending_name else number
            raise ValueError(f"{source}:{location}: duplicate rule name {name!r}")
        used_names.add(name.casefold())
        pending_name = None
        prefix = re.match(r"EXCLUDE\b\s*", line, re.IGNORECASE)
        expression = line[prefix.end():] if prefix else line
        # Omit trailing comments while retaining '#' within quoted strings and headers.
        for token in _TOKEN.finditer(expression):
            if token.group().startswith("#"):
                expression = expression[:token.start()].rstrip()
                break
        try:
            expr = _parse(expression, names)
            _predicate(expr, empty)
        except (SyntaxError, ValueError, TypeError, OverflowError, RecursionError) as error:
            detail = error.msg if isinstance(error, SyntaxError) else str(error)
            raise ValueError(f"{source}:{number}: {detail}") from error
        (exclude if prefix else include).append(_Rule(name, expression, expr))
    if pending_name is not None:
        raise ValueError(f"{source}:{header_line}: expected an expression after [{pending_name}]")
    if not include:
        raise ValueError(f"{source}: expected at least one inclusion rule")
    used = {key: variables[key] for key in empty.cache if key in variables}
    return GeneHitRules(tuple(include), tuple(exclude), used)
