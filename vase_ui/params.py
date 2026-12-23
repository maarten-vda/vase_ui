"""Per-run configuration. Defaults and search grids share the same validation."""

import json
import math
from pathlib import Path

try:
    import tomllib
except ImportError:  # Python 3.10
    import tomli as tomllib

from .hpo_similarity import METRICS
from .reference_data import DATA_DIR


CARRIER_PLOTS = {
    "genotype_quality", "allele_balance", "depth_vs_balance", "zygosity",
    "variants_per_proband", "recurrence", "top_genes", "inheritance_by_proband",
}
VARIANT_PLOTS = {
    "variant_type", "substitutions", "indel_length", "consequence", "impact", "inheritance",
    "clin_sig", "qual", "cadd_phred", "alphamissense", "revel", "spliceai", "esm1b", "varity_r",
    "sift", "polyphen", "loeuf", "pli", "predictor_correlation", "gnomad_exomes",
    "gnomad_genomes", "annotation_completeness",
}
DISCOVERY_PLOTS = {
    "gene_recurrence", "candidate_filtering", "go_top_terms", "go_top_genes",
    "humap_top_genes", "go_held_out_genes", "go_validation_curve", "humap_held_out_genes",
    "humap_validation_curve", "phenotype_recovery", "phenotype_ranks", "phenotype_enrichment",
}
PLOT_NAMES = {"ideogram", "read_depth"} | CARRIER_PLOTS | VARIANT_PLOTS | DISCOVERY_PLOTS


def _valid(name, value):
    def number(x):
        return type(x) in (float, int) and math.isfinite(x)

    if name == "include":
        return (isinstance(value, list) and bool(value)
                and all(isinstance(x, str) and x in PLOT_NAMES for x in value))
    if name in ("proband_scaling", "refine_aspect_weights"):
        return type(value) is bool
    if name == "aspect_weights":
        return (isinstance(value, list) and len(value) == 3
                and all(number(x) and x >= 0 for x in value) and 0 < sum(value) < math.inf)
    if name == "recovery_thresholds":
        return isinstance(value, list) and value and all(number(x) and 0 < x <= 100 for x in value)
    if name == "metric":
        return value in METRICS
    if name in ("humap", "goa", "go"):
        return isinstance(value, str) and value.strip()
    if name in ("alpha", "partial_auc_limit"):
        return number(value) and 0 < value <= 1
    if name in ("minimum_interaction_score", "degree_exponent", "proband_exponent", "proband_recovery_weight"):
        return number(value) and 0 <= value <= 1
    if name == "tolerance":
        return number(value) and 0 < value < 1
    if name in ("frequency_exponent", "annotation_exponent"):
        return number(value) and value >= 0
    if name == "aspect_weight_units":
        return type(value) is int and 1 <= value <= 1_000_000
    if name == "refinement_min_gain":
        return number(value) and 0 <= value <= 1
    if name in ("random_seed", "refinement_rounds"):
        return type(value) is int and value >= 0
    minimum = 2 if name.endswith("_folds") else 1
    return type(value) is int and value >= minimum


RECOVERY_SECTIONS = ("recovery", "recovery_cutoffs", "recovery_fingerprints")
RECOVERY_SCORES = {"MANGO": "mean_go_enrichment_norm", "MANGO_F": "F_enrichment_norm",
                   "MANGO_P": "P_enrichment_norm", "MANGO_C": "C_enrichment_norm",
                   "huMAP": "humap_score_norm"}
RECOVERY_TARGETS = tuple(str(i) for i in range(1, 101))


def _validate_recovery(section, tables):
    if not isinstance(tables, dict):
        raise ValueError(f"Expected a TOML table for {section}")
    if section == "recovery_fingerprints":
        for key, digest in tables.items():
            if (key not in ("go", "humap") or not isinstance(digest, str) or len(digest) != 64
                    or any(c not in "0123456789abcdef" for c in digest)):
                raise ValueError(f"Invalid score fingerprint in {section}.{key}")
        return
    maximum = 100 if section == "recovery" else 1
    for name, table in tables.items():
        if (name not in RECOVERY_SCORES or not isinstance(table, dict)
                or table.keys() != set(RECOVERY_TARGETS)):
            raise ValueError(f"Invalid {section}.{name}, expected targets 1 through 100")
        values = [table[key] for key in RECOVERY_TARGETS]
        if (not all(type(v) in (int, float) and 0 <= v <= maximum for v in values)
                or values != sorted(values, reverse=section == "recovery_cutoffs")):
            raise ValueError(f"Invalid or unordered thresholds in {section}.{name}")


def _merge(defaults, custom, section=""):
    if not isinstance(custom, dict):
        raise ValueError(f"Expected a TOML table for {section}")
    for key, value in custom.items():
        name = f"{section}.{key}" if section else key
        # Leave optional plot selections out of snapshots unless explicitly supplied.
        legacy_solver = section == "optimisation.humap" and key in ("tolerance", "max_iterations")
        if key == "proband_scaling" and "proband_exponent" in defaults:
            defaults.pop("proband_exponent")
            defaults[key] = value
            continue
        if key not in defaults and name != "plots.include" and not legacy_solver:
            raise ValueError(f"Unknown parameter {name}")
        if isinstance(defaults.get(key), dict):
            _merge(defaults[key], value, name)
        else:
            defaults[key] = value


def _read_overrides(path):
    with Path(path).open("rb") as stream:
        return tomllib.load(stream)


def has_plot_selection(path):
    plots = _read_overrides(path).get("plots")
    return isinstance(plots, dict) and "include" in plots


# Each entry maps a command-line option to its TOML section and key.
CLI_SETTINGS = {
    "--goa": ("references", "goa"),
    "--go": ("references", "go"),
    "--humap": ("references", "humap"),
    "--phenotype-metric": ("phenotypes", "metric"),
    "--phenotype-permutations": ("phenotypes", "permutations"),
    "--phenotype-seed": ("phenotypes", "random_seed"),
}


def _apply_cli_settings(params, custom, args):
    conflicts = []
    for flag, (section, key) in CLI_SETTINGS.items():
        value = getattr(args, flag[2:].replace("-", "_"), None)
        if value is None:
            continue
        if section == "references":
            value = str(Path(value).resolve())
        configured = params[section][key]
        if key in custom.get(section, {}) and value != configured:
            conflicts.append(f"{flag} {value!r} conflicts with [{section}].{key} = {configured!r}")
        else:
            params[section][key] = value
    if conflicts:
        raise ValueError(". ".join(conflicts) + ". Choose one source or use matching values in --params and on the command line.")


def load_params(path=None, *, cli_args=None):
    with (DATA_DIR / "params.toml").open("rb") as stream:
        params = tomllib.load(stream)
    custom = {}
    if path:
        custom = _read_overrides(path)
        for section in RECOVERY_SECTIONS:
            if section in custom:
                _validate_recovery(section, custom[section])
                params[section] = custom.pop(section)
        _merge(params, custom)
    for section, settings in params.items():
        if section in RECOVERY_SECTIONS:
            continue
        for key, value in settings.items():
            if section == "optimisation" and key in ("go", "humap"):
                for field, grid in value.items():
                    if not isinstance(grid, list) or not grid or not all(_valid(field, x) for x in grid):
                        raise ValueError(f"Invalid search grid {section}.{key}.{field}")
            elif not _valid(key, value):
                raise ValueError(f"Invalid parameter {section}.{key} = {value!r}")
    for key, value in params["references"].items():
        base = Path(path).resolve().parent if key in custom.get("references", {}) else DATA_DIR
        params["references"][key] = str((base / value).resolve())
    if cli_args is not None:
        _apply_cli_settings(params, custom, cli_args)
    return params


def write_params(path, params):
    """These settings contain strings, booleans, finite numbers and arrays."""
    with Path(path).open("w", encoding="utf-8") as out:
        def write_table(section, values):
            if section == "recovery":
                print("# Target recovery (%) = top percentage of non-training candidates", file=out)
            elif section == "recovery_cutoffs":
                print("# Target recovery (%) = inclusive full-background percentile cutoff (0 to 1)", file=out)
            print(f"[{section}]", file=out)
            for key, value in values.items():
                if not isinstance(value, dict):
                    print(f"{key} = {json.dumps(value, ensure_ascii=False, allow_nan=False)}", file=out)
            print(file=out)
            for key, value in values.items():
                if isinstance(value, dict):
                    write_table(f"{section}.{key}", value)
        for section, values in params.items():
            write_table(section, values)


# Python API defaults. CLI calls always resolve their own settings per run.
DEFAULTS = load_params()
