"""Case-sensitive identifier mappings scoped to one CLI invocation."""

from contextlib import contextmanager
from contextvars import ContextVar
import csv
from dataclasses import dataclass, field


@dataclass
class Aliases:
    path: str | None = None
    genes: dict = field(default_factory=dict)
    proteins: dict = field(default_factory=dict)

    def gene(self, value):
        return self.genes.get(value, value)

    def protein(self, value):
        return self.proteins.get(value, value)

    def seed(self, value, mapping):
        if value in self.proteins:
            if value in self.genes or value in mapping:
                raise ValueError(f"Ambiguous seed {value!r} matches both gene_name and uniprot_id")
            return self.protein(value), self.protein(value)
        return self.gene(value), None

    def normalize_scores(self, scores):
        if self.proteins:
            original = scores["Key"]
            keys = original.map(self.protein)
            if keys.duplicated().any():
                raise ValueError(f"Duplicate score accession after alias resolution: {keys[keys.duplicated()].iloc[0]}")
            scores["Key"] = keys


def read_aliases(path):
    result = Aliases(path)
    if not path:
        return result
    tables = {"gene_name": result.genes, "uniprot_id": result.proteins}
    with open(path, encoding="utf-8-sig", newline="") as stream:
        rows = csv.reader(stream, delimiter="\t")
        if next(rows, None) != ["Id", "aliases", "type"]:
            raise ValueError(f"{path}: expected tab-separated header Id, aliases, type")
        for row in rows:
            if not row:
                continue
            location = f"{path}:{rows.line_num}"
            if len(row) != 3:
                raise ValueError(f"{location}: expected three columns")
            target, names, kind = map(str.strip, row)
            if kind not in tables:
                raise ValueError(f"{location}: expected gene_name or uniprot_id")
            table = tables[kind]
            for name in [target, *names.split(",")]:
                name = name.strip()
                if not name:
                    raise ValueError(f"{location}: empty identifier or alias")
                previous = table.setdefault(name, target)
                if previous != target:
                    raise ValueError(f"{location}: ambiguous {kind} {name!r} maps to {previous} and {target}")
    return result


current = ContextVar("aliases", default=Aliases())


@contextmanager
def using_aliases(data):
    token = current.set(data)
    try:
        yield
    finally:
        current.reset(token)
