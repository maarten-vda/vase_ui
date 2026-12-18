"""Read plain-text gene filters and apply only the supported operations to columns."""

import ast
from collections.abc import Iterable
from dataclasses import dataclass
import math
import operator
from pathlib import Path
import re

import pandas as pd

from .reference_data import DATA_DIR


DEFAULT_RULES = DATA_DIR / "default_candidate_genes.rules"
CANDIDATE_COLUMNS = {
    "Gene": "Gene",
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
_TEXT = {"Gene", "uniprot", "full_name"}
_SUBSET_FIELDS = {
    "total_n_variants", "n_unique_variants", "n_de_novo_calls", "n_clinvar_pathogenic",
    "n_het_probands", "n_phenotype_pairs", "mean_phenotype_similarity",
    *(name for name in CANDIDATE_COLUMNS if name.startswith("n_")),
}


def _column_names(workbooks: Iterable[str]) -> dict[str, str]:
    """Accept summary headers and the shorter aliases on the candidate sheet."""
    names = {
        *_TEXT, *_PREDICTORS, "gene_length", "in_panel", "f_enrichment",
        "p_enrichment", "c_enrichment", "mean_go_enrichment", *_SUBSET_FIELDS,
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
        self.predictors = predictors
        self.cache: dict[str, pd.Series] = {}

    def __getitem__(self, name: str) -> pd.Series:
        if name not in self.cache:
            self.cache[name] = self._read(name)
        return self.cache[name]

    def _read(self, name: str) -> pd.Series:
        if name in _PREDICTORS:
            scores = self.predictors.get(_PREDICTORS[name])
            raw = self.summary["Gene"].map(scores) if scores is not None else None
        else:
            raw = self.summary.get(name)
        if name in _TEXT:
            text = pd.Series(raw, index=self.index, dtype="string")
            text = text.mask(text.str.strip().eq(""))
            return text.str.strip().str.upper() if name == "Gene" else text
        if name == "in_panel" or name.startswith("shared_gene_"):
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
            if name not in names:
                raise ValueError(f"unknown gene column {name!r}")
            node.id = names[name]
    return expression


@dataclass(frozen=True, slots=True)
class GeneHitRules:
    include: tuple[ast.expr, ...]
    exclude: tuple[ast.expr, ...]

    def select(self, summary: pd.DataFrame, predictors: pd.DataFrame) -> pd.Series:
        columns = _Columns(summary, predictors)
        selected = pd.Series(False, index=summary.index, dtype="boolean")
        for rule in self.include:
            selected |= _predicate(rule, columns).fillna(False)
        for rule in self.exclude:
            selected &= ~_predicate(rule, columns).fillna(False)
        return selected


def load_gene_hit_rules(path: str | Path | None = None, *, workbooks: Iterable[str] = ()) -> GeneHitRules:
    """Validate the whole file before loading cohorts. Optional fields may be missing."""
    source = DEFAULT_RULES if path is None else Path(path)
    names = _column_names(workbooks)
    include, exclude = [], []
    empty = _Columns(pd.DataFrame(), pd.DataFrame())
    for number, raw in enumerate(source.read_text(encoding="utf-8-sig").splitlines(), 1):
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        prefix = re.match(r"EXCLUDE\b\s*", line, re.IGNORECASE)
        try:
            expr = _parse(line[prefix.end():] if prefix else line, names)
            _predicate(expr, empty)
        except (SyntaxError, ValueError, TypeError, OverflowError, RecursionError) as error:
            detail = error.msg if isinstance(error, SyntaxError) else str(error)
            raise ValueError(f"{source}:{number}: {detail}") from error
        (exclude if prefix else include).append(expr)
    if not include:
        raise ValueError(f"{source}: expected at least one inclusion rule")
    return GeneHitRules(tuple(include), tuple(exclude))
