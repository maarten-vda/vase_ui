"""Define validation blocks independently of scoring hyperparameters."""

from collections import defaultdict
import csv
from pathlib import Path

from .reference_data import DATA_DIR

import networkx as nx
import numpy as np
import pandas as pd


CORUM = DATA_DIR / "corum_human_5.3.tsv"


def memberships(source=None):
    """Read human CORUM complexes, preserving isoform-specific accessions."""
    path = Path(source or CORUM)
    groups = defaultdict(set)
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        required = {"complex_id", "organism", "subunits_uniprot_id"}
        if not required.issubset(reader.fieldnames or []):
            raise ValueError(f"{path} must be a CORUM TSV with columns {sorted(required)}")
        for row in reader:
            if (row["organism"] or "").strip().casefold() != "human":
                continue
            group = (row["complex_id"] or "").strip()
            if not group:
                raise ValueError(f"Missing CORUM complex ID at line {reader.line_num}")
            for key in (row["subunits_uniprot_id"] or "").split(";"):
                if key.strip() not in ("", "-"):
                    groups[key.strip()].add(group)
    if not groups:
        raise ValueError(f"No human CORUM memberships in {path}")
    return groups


def panel_blocks(keys, memberships):
    graph = nx.Graph()
    first = {}
    for key in sorted(keys):
        if key not in memberships:
            continue
        graph.add_node(key)
        for group in memberships[key]:
            graph.add_edge(key, first.setdefault(group, key))
    blocks = {}
    for component in nx.connected_components(graph):
        label = min(component)
        blocks.update(dict.fromkeys(component, label))
    return blocks


def grouped_splits(indices, count, rng, blocks):
    members = defaultdict(list)
    for i in indices:
        members[blocks[i]].append(i)
    if len(members) < 2:
        raise ValueError("Need at least two distinct training blocks per search")
    bins = [[] for _ in range(min(count, len(members)))]
    for key in sorted(rng.permutation(sorted(members)), key=lambda k: -len(members[k])):
        min(bins, key=len).extend(members[key])
    for held in bins:
        yield np.setdiff1d(indices, held), np.asarray(held)


def annotate(outer, memberships, blocks):
    fold = dict(zip(outer.Key, outer.outer_fold))
    by_group = defaultdict(set)
    for key, number in fold.items():
        for group in memberships.get(key, ()):
            by_group[group].add(number)
    def status(key):
        if key not in blocks:
            return "No membership"
        if any(len(by_group[g]) > 1 for g in memberships[key]):
            return "Partner in training"
        return "No partner in training"
    outer["corum_complex_ids"] = outer.Key.map(lambda key: ";".join(sorted(memberships.get(key, ()))))
    outer["partner_status"] = outer.Key.map(status)
    outer["block"] = outer.Key.map(blocks)
    outer["block_size"] = outer.block.map(outer.block.value_counts()).fillna(0).astype(int)


def stratify(root, outer, params, plots, grouped):
    from .optimise import metrics, recovery_curve

    groups = outer.groupby("partner_status")
    if grouped:
        groups = outer.groupby(np.where(outer.block_size > 1, "Multiple panel members", "One panel member"))
    rows = []
    if plots:
        from matplotlib.figure import Figure
        fig = Figure(figsize=(6, 4), layout="constrained")
        ax = fig.subplots()
        x = np.linspace(0, 100 * params["optimisation"]["partial_auc_limit"], 501)
        ax.plot(x, x, "--", color=".5", label="Random expectation")
    for label, part in groups:
        rows.append(dict(stratum=label, n=len(part), **metrics(part, params)))
        if plots:
            ax.plot(x, recovery_curve(part, x), label=f"{label} (n={len(part)})")
    pd.DataFrame(rows).to_csv(root / "stratified_recovery.tsv", sep="\t", index=False)
    if plots:
        ax.set(title=f"{root.name} recovery by " + ("block size" if grouped else "training partner status"),
               xlabel="Top fraction of candidates (%)", ylabel="Held-out recovery (%)")
        ax.legend()
        for ext in ("pdf", "png"):
            fig.savefig(root / f"stratified_recovery.{ext}", dpi=300)


GUIDE = """# Reading the optimisation figures

## Which question does each run answer?

The main folders assess an individual accession in a randomly held-out subset.
Other disease-associated proteins can remain in training. This estimates recovery
when some related proteins may already be known. It is not leave-one-out.

The grouped folders assess recovery when all eligible panel proteins linked by
the grouping rule are withheld together. Inner tuning respects the same groups.
The interaction network and GO annotations remain available. Only disease seed
labels are withheld. A missing grouped run is explained in grouped_status.tsv.

Compare the models within each design as a secondary analysis. A change between
designs can reflect coverage, training size or fold composition. Check the evaluated
accessions and candidate counts before comparing scores. A held-out group can
still share a pathway with training proteins. Neither experiment establishes a
new pathway or a new disease mechanism. CORUM defines groups independently of the RWR
score threshold. Curated evidence can overlap with hu.MAP or GO. A block may
combine multiple CORUM complexes through shared panel proteins. A training
partner must share a complex directly. Missing membership means no exact match
in this release and does not establish that a protein acts alone.

## What each figure can show

* **optimisation** shows the full-panel parameter search and the recovery of
  unseen outer-fold accessions. Trial IDs are local to each search.
  Partial AUC rewards early retrieval. The diagonal gives expected random recovery.
  MANGO component curves use the combined model's selected settings and the same
  candidates. See recovery.tsv for cutoffs across the full ranking.
* **parameter_sensitivity** shows how average inner-validation performance varies
  across pairs of initial grid settings. Only round zero contributes, so the
  extra trials near promising settings do not skew these averages. Missing
  trials can change the averages. For RWR, mean_iterations in parameter_search.tsv
  records the cost of converged fits at the fixed solver accuracy.
  Compare proband exponents with other parameters held fixed to assess
  the effect of frequent diagnoses. Equal accession weights still allow several
  proteins from one complex to contribute. A one-column panel cannot distinguish
  exponents.
* **recovery_tradeoff** shows the Pareto frontier of gene and proband partial
  AUCs on full-panel tuning folds. The two recovery panels use held-out outer
  ranks for the configured objective. Recurrence group sizes count accessions.
  Compare outer scores for all three selection rules in objective_optima.tsv.
* **parameter_stability** shows whether different training subsets select the
  same settings as the full panel. Fixed settings and tied scores can make a
  parameter look stable even if it has little effect.
* **paired_performance** compares initial and tuned settings on identical test
  accessions. Each line joins one fold's scores. Training sets overlap, so the
  lines are not independent replicates. Bands condition on the fitted models.
* **rank_changes** identifies proteins most affected by tuning. Positive values
  mean earlier retrieval. The 1.5 IQR flags are exploratory, not significance tests.
* **stratified_recovery** in the main folders asks whether recovery differs when
  at least one other mapped disease seed directly shares a membership with the
  test protein and is in that fold's training set. Unknown membership is separate.
  Differences may reflect annotation coverage or network degree. In grouped runs
  no partner can remain in training, so curves distinguish single-member blocks
  from blocks with several panel proteins. Only the latter test simultaneous
  exclusion of multiple linked panel proteins. Each accession counts once.
"""
