"""Run-level provenance and a human-readable methods draft. No sample records are exported."""

import csv
from datetime import datetime, timezone
from hashlib import sha256
from importlib import metadata
import json
from pathlib import Path
import platform
import subprocess
from tempfile import NamedTemporaryFile

from . import gencc, gene_hit_rules
from .go_validation import companion_paths
from .hpo_similarity import METRICS
from .reference_data import DATA_DIR


def _timestamp():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _fingerprint(path):
    """Read large workbooks, references and HTML files in bounded chunks."""
    digest = sha256()
    size = 0
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
            size += len(block)
    return {"name": path.name, "bytes": size, "sha256": digest.hexdigest()}


def _software():
    root = Path(__file__).resolve().parents[1]
    commit = None
    if (root / ".git").exists():
        try:
            commit = subprocess.check_output(
                ["git", "rev-parse", "HEAD"], cwd=root, text=True, stderr=subprocess.DEVNULL, timeout=5,
            ).strip()
        except (OSError, subprocess.SubprocessError):
            pass
    # Include local changes and support images without Git metadata.
    digest = sha256()
    sources = [root / "run_vase_ui.py", root / "make_go_enrichments.py", *(root / "vase_ui").rglob("*.py")]
    for path in sorted(sources):
        digest.update(path.relative_to(root).as_posix().encode() + b"\0")
        digest.update(sha256(path.read_bytes()).digest())
    packages = {}
    for name in ("pandas", "numpy", "scipy", "openpyxl", "matplotlib", "networkx", "requests", "tomli"):
        try:
            packages[name] = metadata.version(name)
        except metadata.PackageNotFoundError:
            continue
    return {"name": "VASE UI", "git_commit": commit, "source_sha256": digest.hexdigest(),
            "python": platform.python_version(), "system": platform.system(), "packages": packages}


class MethodsReport:
    """Collect only files and analyses selected by this invocation."""

    def __init__(self, args):
        self.directory = Path(args.output or ".")
        self.args = vars(args).copy()  # Optimisation changes the active training and parameter paths.
        options = {k: Path(v).name if isinstance(v, str) and v else v
                   for k, v in self.args.items() if k not in {"input", "ped", "output"}}
        self.data = {"schema_version": 1, "started_utc": _timestamp(), "software": _software(),
                     "options": options, "inputs": {}, "references": {}, "models": {}, "workbooks": []}
        self._inputs = {}
        self._outputs = set()
        self._workbooks = {}
        if args.params:
            self.data["inputs"]["parameter_overrides"] = self._file(args.params)

    def _file(self, path):
        path = Path(path)
        if path not in self._inputs:
            self._inputs[path] = _fingerprint(path)
        return self._inputs[path]

    def outputs(self, *paths):
        self._outputs.update(map(Path, paths))

    def configure(self, params, rules, submissions):
        self.data["parameters"] = dict(params, references={
            key: Path(path).name for key, path in params["references"].items()
        })
        inputs = self.data["inputs"]
        inputs["default_parameters"] = self._file(DATA_DIR / "params.toml")
        if rules is None:
            return
        inputs["gene_hit_rules"] = self._file(self.args["gene_hit_rules"] or gene_hit_rules.DEFAULT_RULES)
        self.data["rules"] = [
            {"name": rule.name, "type": kind, "expression": rule.expression}
            for kind, group in (("include", rules.include), ("exclude", rules.exclude)) for rule in group
        ]
        refs = self.data["references"]
        for name in ("hs_gene_to_uniprot.json", "hs_uniprot.json", "x_genes.txt",
                     "template_multisample.html", "per_gene_view_template.html",
                     "report_navigation.js", "loading_screen.html"):
            refs[name] = self._file(DATA_DIR / name)
        if submissions is not None:
            refs["gencc"] = self._file(self.args["gencc"] or gencc.DEFAULT_GENCC)
            self.data["gencc_submissions"] = len(submissions)

    def analysis_inputs(self, panel, selected, phenotypes):
        for name, values in (("panel", panel), ("undiagnosed", selected), ("phenotype_similarity", phenotypes)):
            if values is not None:
                self.data["inputs"][name] = self._file(self.args[name])
        if self.args["diagnoses"]:
            self.data["inputs"]["diagnoses"] = self._file(self.args["diagnoses"])
        hp = self.data["parameters"]["phenotypes"]
        if phenotypes is not None and (self.args["compare_phenotype_metrics"] or hp["metric"] != "jaccard"):
            self.data["references"]["hpo_hierarchy"] = self._file(DATA_DIR / "hpo_hierarchy.json")
        if self.args["plots"] != "none":
            if self.data["models"] and self.args["plots"] == "all":
                self.data["references"]["hs_gene_to_uniprot.json"] = self._file(DATA_DIR / "hs_gene_to_uniprot.json")
            for filename in ("centromeres.bed", "ucsc_centromeres.sorted.bed"):
                if (DATA_DIR / filename).is_file():
                    self.data["references"]["centromeres"] = self._file(DATA_DIR / filename)
                    break

    def _training(self, model, source, params):
        self.data["inputs"][model + "_training"] = self._file(source)
        refs = self.data["references"]
        refs["hs_gene_to_uniprot.json"] = self._file(DATA_DIR / "hs_gene_to_uniprot.json")
        key = "goa" if model == "go" else "humap"
        refs[key] = self._file(params["references"][key])

    def optimisation(self, inputs, params, baseline):
        self.data["optimisation_baseline"] = baseline
        from .complex_validation import CORUM, GUIDE
        source = self.args["corum_complexes"]
        self.data["references"]["corum"] = self._file(source or CORUM)
        release = "User-supplied CORUM" if source else "CORUM 5.3"
        definition = (f"{release} human complexes defined validation groups by exact UniProt accession. "
                      "Isoform IDs were preserved. A partner shared at least one CORUM complex directly. "
                      "Overlapping complexes were joined through mapped panel proteins for fold assignment. "
                      "CORUM memberships were not used to calculate either model's scores.")
        self.data["group_definition"] = definition
        guide = self.directory / "optimisation_figure_guide.md"
        guide.write_text(GUIDE + "\n## Group definition for this run\n\n" + definition + "\n", encoding="utf-8")
        status = self.directory / "grouped_status.tsv"
        coverage = self.directory / "gene_coverage.tsv"
        self.outputs(guide, status, coverage, self.directory / "gene_membership.tsv")
        for key in ("goa", "humap"):
            if Path(params["references"][key]).is_file():
                self.data["references"][key] = self._file(params["references"][key])
        with coverage.open() as stream:
            self.data["gene_coverage"] = list(csv.DictReader(stream, delimiter="\t"))
        with status.open() as stream:
            rows = list(csv.DictReader(stream, delimiter="\t"))
        self.data["grouped_validation"] = rows
        grouped = [row["model"] for row in rows if row["status"] == "evaluated"]
        for model, path in inputs.items():
            self._training(model, path, params)
            self.data["models"][model] = "optimised"
            self.outputs(self.directory / model / "unmatched.tsv")
        for folder, models in [(self.directory, inputs), (self.directory / "grouped", grouped)]:
            if not models:
                continue
            self.outputs(folder / "default_vs_optimised.tsv", folder / "optimisation_summary.tsv",
                         folder / "optimised_params.toml")
            for model in models:
                figures = ("parameter_stability", "rank_changes", "paired_performance", "stratified_recovery")
                for stem in (*figures, "scores", "recovery", "outer_validation", "inner_searches", "parameter_search",
                             "objective_optima", "recurrence_recovery", "pareto_frontier"):
                    self.outputs(folder / model / f"{stem}.tsv")
                if self.args["plots"] != "none":
                    for stem in (*figures, "optimisation", "parameter_sensitivity", "recovery_tradeoff"):
                        for ext in ("pdf", "png"):
                            self.outputs(folder / model / f"{stem}.{ext}")

    def scores(self, model, source, path, params, *, generated):
        self.data["models"][model] = "generated" if generated else "reused"
        terms, folds = companion_paths(path)
        companions = [terms, folds] if model == "go" else [folds]
        if generated:
            self._training(model, source, params)
            if model == "go":
                self.data["references"]["go"] = self._file(params["references"]["go"])
            if self.args["no_reports"]:
                self.data.setdefault("temporary_scores", {})[model] = self._file(path)
            else:
                self.outputs(path, *companions)
        else:
            inputs = self.data["inputs"]
            inputs[model + "_scores"] = self._file(path)
            if self.args["plots"] == "all":
                for companion in companions:
                    if companion.is_file():
                        inputs[model + ("_terms" if companion == terms else "_validation")] = self._file(companion)

    def workbook(self, report, ped_path):
        retained = sum(map(len, report.families.values()))
        item = {
            "workbook": self._file(report.input_path), "pedigree": self._file(ped_path),
            "family_sheets": len(report.families), "affected_ped_individuals": len(report.probands),
            "input_rows": report.n_input_rows, "after_panel_rows": report.n_panel_rows,
            "alt_mismatch_rows_removed": report.n_panel_rows - retained, "retained_transcript_rows": retained,
        }
        selected = report.options.undiagnosed_ids
        if selected is not None:
            item["undiagnosed_family_sheets"] = len(set(report.families).intersection(selected))
        self._workbooks[report.input_path] = item
        self.data["workbooks"].append(item)

    def report(self, report, counts, n_rows, stats_path, workbook):
        item = self._workbooks[report.input_path]
        item.update(grouped_rows=n_rows, cohorts=counts)
        with Path(stats_path).open(encoding="utf-8", newline="") as stream:
            item["cohort_statistics"] = {
                row["Statistic"]: int(row["Count"]) for row in csv.DictReader(stream, delimiter="\t")
            }
        self.outputs(stats_path, workbook)
        if self.args["compare_phenotype_metrics"]:
            self.outputs(f"{report.output_prefix}_phenotype_metrics.tsv",
                         f"{report.output_prefix}_phenotype_ranks.tsv",
                         f"{report.output_prefix}_phenotype_thresholds.tsv")

    def _paragraphs(self):
        data, args = self.data, self.args
        version = data["software"]
        yield f"VASE UI was run with Python {version['python']} on {version['system']}."
        if args["offline"]:
            yield "Analysis ran offline with remote UniProt lookups disabled."
        if data["workbooks"]:
            if args["panel_filter"]:
                yield "Rows were restricted to exact gene symbols in the supplied panel."
            elif args["panel"] and not args["no_reports"]:
                yield "Panel membership was annotated without restricting the genes reported."
            yield ("Transcript rows with a demonstrable mismatch between the annotated ALT and affected "
                   "carriers were removed. Unresolved allele assignments were retained.")
        if "rules" in data:
            yield ("Within each family, rows were grouped by site and gene. Transcript selection preferred "
                   "MANE Select, then VEP canonical transcripts, then worksheet order. A site comprised "
                   "chromosome, position, REF and the complete ordered ALT field.")
            yield ("Carrier counts required complete haploid or diploid alternate genotypes. Recurrence "
                   "required the same chromosome, position, REF and carried ALT in at least two families. "
                   "Potential compound heterozygotes had heterozygous calls at two or more distinct positions "
                   "in a gene without phase inference. De novo candidates required two distinct reported "
                   "parents with complete reference genotypes.")
            if len(data["workbooks"]) > 1:
                yield "Cross-workbook overlap was assessed by gene symbol and by distinct reported sites within each gene."
            if "gencc" in data["references"]:
                yield ("GenCC submissions were matched by gene symbol across diseases. The broad flag accepted "
                       "Limited, Supportive, Moderate, Strong or Definitive evidence. The stricter flag required "
                       "at least one Moderate, Strong or Definitive submission.")
            if args["phenotype_similarity"]:
                hp = data["parameters"]["phenotypes"]
                yield (f"Mean HPO similarity (`{hp['metric']}`) was calculated across affected carrier pairs "
                       "from different families. The null distribution matched family composition and HPO "
                       "counts in powers-of-two bins, sampling without replacement within each draw. "
                       f"With {hp['permutations']:,} draws and seed {hp['random_seed']}, the one-sided empirical "
                       "p-value was (1 + draws at least as large as observed) / (1 + draws). Benjamini–Hochberg "
                       "adjustment covered all testable genes within each cohort before candidate selection.")
                if args["compare_phenotype_metrics"] or hp["metric"] not in ("jaccard", "ancestor_jaccard"):
                    yield "Information content used Seco's intrinsic method based on unique HPO descendant counts."
                if args["compare_phenotype_metrics"]:
                    yield (f"Known diagnoses were used to compare {', '.join(METRICS)}. Within each proband, "
                           "carried genes were ranked by decreasing cohort similarity Z-score with average "
                           "ranks for ties. Recall and mean reciprocal rank counted unranked diagnoses in "
                           "profiled probands as misses. Median rank and Z-score used ranked diagnoses only. "
                           "Normalised recovery AUC averaged recall at every integer cutoff through rank 10 "
                           "or 100. Diagnostic recovery was also tabulated at adjusted p-values of 0.01, "
                           "0.05 and 0.10 without changing the candidate rules.")
            if any("mean_AlphaMissense" in r["expression"] or "mean_ESM1b" in r["expression"]
                   for r in data["rules"]):
                yield ("Predictor means used the highest available AlphaMissense and lowest available ESM1b "
                       "score per gene and site across retained transcripts, averaged separately over scored sites.")
            yield ("Genes meeting any inclusion rule were selected unless an exclusion matched. "
                   "Missing comparisons alone did not qualify a gene.")
            if args["undiagnosed"]:
                yield "Candidate selection was repeated independently on the specified undiagnosed family sheets."
        if args["optimise"] is not None:
            yield data["group_definition"]
            yield ("Individual validation stratified recovery by direct membership shared with a training seed. "
                   "Grouped validation excluded unassigned seeds and kept transitive overlaps among panel "
                   "accessions together in inner and outer folds. Main settings used individual validation. "
                   "See optimisation_figure_guide.md for the purpose and limitations of each plot.")
            for row in data["grouped_validation"]:
                yield (f"{row['model']} grouped validation used {row['eligible']} eligible accessions in "
                       f"{row['blocks']} blocks, with status {row['status']}.")
            opt = data["parameters"]["optimisation"]
            yield (f"Nested cross-validation grouped training genes by accession with up to {opt['outer_folds']} "
                   f"outer and {opt['inner_folds']} inner folds and seed {opt['random_seed']}. Selection maximised "
                   f"normalised partial recovery AUC through the top {opt['partial_auc_limit']:.2%} of ranks. "
                   f"Proband-weighted recovery contributed {opt['proband_recovery_weight']:.2%} "
                   "and equal-accession recovery contributed the remainder.")
            yield (f"Each search started from the configured grid and used up to {opt['refinement_rounds']} "
                   f"rounds of interval bisection around the best {opt['refinement_centres']} settings. "
                   "All rounds reused that search's inner folds. Refinement stopped after two rounds "
                   f"without a cumulative partial AUC gain above {opt['refinement_min_gain']:g}, or when "
                   "no new settings remained. "
                   "The hu.MAP solver tolerance and iteration limit were fixed across trials.")
            if "go" in data["optimisation_baseline"]:
                if opt["refine_aspect_weights"]:
                    yield ("Initial F/P/C weights were normalised to sum to one. Refinement transferred "
                           "up to 25 percentage points between pairs of aspects, halving the step each round.")
                    if opt["refinement_rounds"]:
                        yield (f"Within each search, branch and bound then checked all F/P/C mixtures in "
                               f"increments of 1/{opt['aspect_weight_units']} for up to {opt['refinement_centres']} "
                               "distinct leading exponent and scaling combinations. It retained earlier "
                               "settings on equal partial AUC.")
                else:
                    yield "MANGO used the configured discrete GO weight profiles."
                yield ("MANGO component recovery used the same outer-fold training sets, selected exponents, "
                       "proband scaling and candidate backgrounds as combined MANGO. Each GO aspect was "
                       "ranked independently, including aspects with zero weight in the combined score.")
            yield ("For integer recovery targets from 1% through 100%, the first crossing of pooled "
                   "outer recovery gave the candidate percentage. The inclusive percentile cutoff "
                   "used the last required non-training accession in the final ranking, rounding the "
                   "candidate count up and retaining boundary ties.")
            yield ("Each outer training set was scored with the initial parameters and the inner-fold winner. "
                   "Both ranked the same held-out accessions against all model accessions excluding training. "
                   "Recovery interpolated uniformly across ties. Random ordering recovers the cutoff fraction "
                   "in expectation. Rank gains subtract optimised midrank percentiles from initial percentiles. "
                   "Paired comparisons exclude folds where initial scoring failed to converge. "
                   "Selection was repeated on all mapped accessions for deployment.")
            if args["plots"] != "none":
                yield ("Shading shows pointwise 95% percentile intervals from 1,000 bootstrap samples "
                       "of held-out accessions (whole blocks for grouped validation) using the optimisation seed. Paired curves use identical draws. "
                       "Intervals condition on the fitted models. Stability counts outer-fold winners only.")
            yield ("Each training accession contributed its summed count raised to the model's "
                   "proband exponent. Zero gives equal votes and one gives linear scaling. "
                   "Proband recovery always used the original held-out counts.")
            for model, settings in data["optimisation_baseline"].items():
                label = "GO similarity" if model == "go" else "hu.MAP random walk with restart"
                yield (f"{label} initial settings were `{json.dumps(settings, sort_keys=True)}`. "
                       f"Final settings were `{json.dumps(data['parameters'][model], sort_keys=True)}`.")
        for model, mode in data["models"].items():
            name = "GO" if model == "go" else "hu.MAP"
            if mode == "reused":
                yield f"Precomputed {name} scores were imported. Their training settings cannot be inferred from this run."
            elif mode == "generated":
                if model == "go":
                    yield ("The MANGO percentile used the minimum rank of the weighted mean across all "
                           "scored GO accessions, including training proteins, divided by their count.")
                method = "GO term enrichment" if model == "go" else "hu.MAP random walk with restart"
                yield (f"Scores were generated by {method} with leave-one-accession-out validation. "
                       f"Model settings were `{json.dumps(data['parameters'][model], sort_keys=True)}`.")
            else:
                yield f"The {name} model was tuned and the final refit scores were saved for reuse."
        if args["plots"] != "none" and data["workbooks"]:
            yield f"Figure generation used the {args['plots']} plot collection and {args['figure_style']} style."

    def _markdown(self):
        data = self.data
        lines = ["# VASE UI analysis methods", "", f"Completed {data['completed_utc']}", "",
                 *[text + "\n" for text in data["methods"]]]
        if "gene_coverage" in data:
            labels = {"GO_MF": "GO molecular function", "GO_BP": "GO biological process",
                      "GO_CC": "GO cellular component", "huMAP": "hu.MAP", "CORUM": "CORUM"}
            lines.extend(["## Causative gene coverage", "",
                          "Each resolved gene symbol was counted once across training lists, before model "
                          "exclusions and without weighting by case count. Percentages use all listed genes. "
                          "Unknown indicates an unmapped accession or unavailable reference.", "",
                          "| Reference | Present | Absent | Unknown | Total | Coverage (%) |",
                          "| --- | ---: | ---: | ---: | ---: | ---: |"])
            for row in data["gene_coverage"]:
                lines.append(f"| {labels[row['resource']]} | {row['present']} | {row['absent']} | "
                             f"{row['unknown']} | {row['total']} | {row['percent_of_total']} |")
            lines.extend(["", "GO coverage requires at least one positive annotation in the aspect, including "
                          "root terms. hu.MAP coverage requires a network node before interaction filtering. "
                          "CORUM coverage requires membership in a human complex. See gene_membership.tsv "
                          "for individual accessions, distinct GO term counts and CORUM IDs.", ""])
        for item in data["workbooks"]:
            lines.extend([f"## `{item['workbook']['name']}`", "",
                          f"Paired pedigree file `{item['pedigree']['name']}`", "",
                          "| Measure | Count |", "| --- | ---: |",
                          f"| Family sheets | {item['family_sheets']} |",
                          f"| Affected individuals in the pedigree | {item['affected_ped_individuals']} |",
                          f"| Input annotation rows | {item['input_rows']} |",
                          f"| Rows after panel processing | {item['after_panel_rows']} |",
                          f"| Rows removed for an ALT mismatch | {item['alt_mismatch_rows_removed']} |",
                          f"| Retained transcript rows | {item['retained_transcript_rows']} |"])
            if "grouped_rows" in item:
                lines.append(f"| Family, gene and site observations | {item['grouped_rows']} |")
                lines.extend(f"| {name} | {value} |" for name, value in item["cohort_statistics"].items())
            if "undiagnosed_family_sheets" in item:
                lines.append(f"| Matched undiagnosed family sheets | {item['undiagnosed_family_sheets']} |")
            if "cohorts" in item:
                lines.extend(["", "| Cohort | Genes evaluated | Candidates | Qualifying genes excluded | Genes tested for HPO overlap |",
                              "| --- | ---: | ---: | ---: | ---: |"])
            for cohort, counts in item.get("cohorts", {}).items():
                label = "Full cohort" if cohort == "all" else "Undiagnosed cohort"
                lines.append(f"| {label} | {counts['genes_evaluated']} | {counts['candidate_genes']} | "
                             f"{counts['excluded_hits']} | {counts.get('genes_with_hpo_test', '—')} |")
            lines.append("")
        if "rules" in data:
            lines.extend(["## Candidate rules", ""])
            for rule in data["rules"]:
                lines.append(f"- {rule['type'].title()} **{rule['name']}** — ``{rule['expression']}``")
        lines.extend(["", "## Reproducibility", "",
                      "See `analysis_manifest.json` for file checksums, settings and software versions.",
                      "Upstream VASE filtering and VEP versions must be documented separately.", ""])
        if not self.args["offline"]:
            lines.append("Online UniProt fallback was permitted. Remote responses were not archived.\n")
        return "\n".join(lines)

    def write(self):
        """Publish only after the analysis succeeds, with the JSON manifest written last."""
        self.data["methods"] = list(self._paragraphs())
        self.data["outputs"] = [
            dict(_fingerprint(path), name=path.relative_to(self.directory).as_posix())
            for path in sorted(self._outputs)
        ]
        self.data["completed_utc"] = _timestamp()
        for name, text in (("methods_report.md", self._markdown()),
                           ("analysis_manifest.json", json.dumps(self.data, indent=2, ensure_ascii=False,
                                                                allow_nan=False) + "\n")):
            with NamedTemporaryFile("w", dir=self.directory, encoding="utf-8", delete=False) as out:
                out.write(text)
            Path(out.name).replace(self.directory / name)
            print(f"Saved {self.directory / name}")
