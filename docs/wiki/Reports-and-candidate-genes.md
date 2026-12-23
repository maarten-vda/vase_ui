VASE UI is used to convert Excel variant reports produced by [VASE](https://github.com/maarten-vda/vase) to HTML reports for ease of clinical interpretation. By default, each input produces the following reports.
1. Per-family report: Variants in the input VASE report organised by family ID, which is the same structure as the VASE excel reports.
2. Per-gene report: Variants in the input VASE report organised by gene. This allows quick searching of variants in a gene of interest across a cohort.
3. The per-gene workbook `<input-stem>_per_gene.xlsx` lists variant counts for each gene, including recurrent, de novo and ClinVar pathogenic variants.
4. Cohort statistics: `<input-stem>_stats.tsv` with proband and family structure counts, total and de novo variant counts, variant counts by zygosity, recurrent variant counts, and compound heterozygous probands. De novo counts include variants carried by a proband whose two parents are present in the corresponding family sheet and have reference genotypes. Family structures count parents only when their samples are columns in the corresponding family sheet. Scaled counts count each site once per proband. For recurrence, the unit is a carried ALT allele observed in at least two families. The scaled recurrence count sums the number of distinct probands carrying each recurrent allele.

## Reading the per-gene workbook

The summary and both candidate sheets start with `Gene`, `full_name` and `gene_length`, in that order.

| Column | Meaning |
| --- | --- |
| `full_name` | Full protein name from the UniProt record linked to the gene. |
| `gene_length` | UniProt protein sequence length in amino acids. A zero indicates a missing UniProt record. |
| `in_panel` | When you supply `--panel PATH`, TRUE means the gene symbol appears in the file. |
| `total_n_variants` | Family worksheet observations after transcript grouping. A site reported in three families contributes three. |
| `n_unique_variants` | Distinct reported sites for the gene, regardless of the number of families. |
| `n_families` | Family sheets with at least one affected carrier with a complete alternate genotype. Siblings on the same sheet count once. |
| `n_recurrent` | Distinct carried alleles present in at least two families for this gene. Each chromosome, position, REF and individual ALT combination counts once, regardless of the number of families or siblings. |
| `n_unique_alleles` | Distinct chromosome, position, REF and individual ALT combinations actually carried by affected individuals. A complete `1/2` contributes two alleles and one site when both ALTs are annotated for this gene. |
| `n_het_probands`, `n_hom_probands` | Heterozygous or homozygous alternate calls, once per affected individual and site. These include `0/2`, `2/0`, `1/2`, `2/2` and phased equivalents. |
| `n_comp_het_probands` | Affected individuals with heterozygous calls at two or more distinct chromosome and position pairs in this gene. Two `0/1` calls at different positions qualify. Splitting alternate alleles at one position cannot qualify. Each individual counts once. The count makes no inference about phase. |
| `n_de_novo_variants` | Distinct variant sites carried by a proband with fully called reference genotypes for both parents on the family sheet. |
| `n_de_novo_calls` | Distinct proband and site pairs meeting the same de novo criteria. A site found de novo in two probands contributes two calls. |
| `n_clinvar_pathogenic` | Distinct sites with at least one ClinVar label of pathogenic, likely pathogenic or pathogenic/likely pathogenic. A site counts once per gene across transcripts and families. |

Sites are identified by chromosome, position, REF and the complete ALT field. When you select families with `--undiagnosed`, the adjacent `_undiagnosed` columns give the counts for those families.

## Candidate genes

Every `_per_gene.xlsx` includes a second sheet named `Candidate_genes`. The first sheet retains all genes in the report. VASE UI automatically loads [data/default_candidate_genes.rules](https://github.com/maarten-vda/vase_ui/blob/main/data/default_candidate_genes.rules) from the installation directory. The full candidate list uses all families after any panel filtering. With `--undiagnosed`, `Candidate_genes_undiagnosed` applies the same rules independently to the selected family sheets. Variant and family counts, phenotype statistics, comparisons with other selected cohorts and predictor means are recalculated on this subset. The GO scores and reference annotations are shared. When evaluating rules for this sheet, both `n_families` and `n_families_undiagnosed` refer to the selected cohort. An empty selection produces an empty candidate sheet with headers.

The default rules exclude OBSCN, PLEC, NEB, SYNE1, MACF1 and TTN. All other genes appear once if they meet any of the following rules.

| Recurrent alleles | Compound heterozygotes + homozygous calls | Additional condition |
| --- | --- | --- |
| ≥ 2 | ≥ 3 | None |
| Any | ≥ 10 | None |
| ≥ 1 | Any | Mean GO > 0.95 |
| ≥ 1 | ≥ 5 | Mean GO > 0.8 |
| Any | > 5 | Mean AlphaMissense > 0.9 or mean ESM1b < −15 |
| Any | Any | > 8 distinct de novo sites |
| Any | Any | > 3 hemizygotes |
| ≥ 1 | Any | ≥ 3 distinct de novo sites |

`n_alts` counts distinct carried ALT alleles. `n_de_novos` counts distinct de novo sites. The combined threshold adds `n_comp_hets` (probands) to `n_homs` (proband–site calls). The sum can include multiple observations from one person. `n_hemizygotes` counts male haploid or homozygous alternate calls in X-linked genes, also by proband and site. `mean_HPO_overlap` is the mean pairwise similarity under the selected phenotype metric (default Jaccard). Unavailable GO or HPO means are blank.

For the predictor rule, each distinct site contributes once per gene in the cohort being evaluated. VASE UI takes the highest AlphaMissense and lowest ESM1b score across transcript annotations at each site, then averages available sites separately for each predictor. Missing scores cannot satisfy a threshold. Each candidate sheet includes the cohort, matching rule names (`matched_rules`), match count (`n_matched_rules`), exclusion rules, selection flag and values used by the rules. Existing candidate columns retain their short names and appear only once. Only selected genes appear on these sheets, so `selected` is TRUE and `exclusion_rules` is blank. The rule summary counts excluded matches.

The `rule_summary` sheet records the name and expression of each rule for each cohort. `n_passed`, `n_failed` and `n_missing` partition the evaluated genes by the result of the whole expression. For exclusions, a pass means the exclusion condition matched. `n_selected` and `n_excluded` count matching genes that reached the final list or were vetoed after matching an inclusion rule. `n_unique` counts decisions that would change if that rule alone were removed. A gene can match several rules, so counts across rules can overlap.

The candidate sheet includes `mean_go_enrichment_norm` when GO scores are available. For example, `(n_homs + n_comp_hets >= 3) AND (mean_go_enrichment_norm >= 0.95)` uses the MANGO percentile across the GO background. The default rules continue to compare the weighted mean in `mean_go_enrichment`.

The `mango_is_seed` and `humap_is_seed` flags indicate which proteins contributed to each model. Older MANGO files without a flag leave seed membership unknown. See [saved recovery cutoffs](Gene-scoring-and-optimisation.md#saved-recovery-cutoffs) to use variables such as `MANGO_25_recovery` and `huMAP_75_recovery` with saved scores.

### Custom gene hit rules

Copy the default file to keep its exclusions, edit the copy, then pass it with `--gene-hit-rules`. A custom file **replaces all default rules and exclusions** for every input workbook in that run. It controls both candidate lists, their evidence columns and the rule summary. The full gene summary remains available.

    cp data/default_candidate_genes.rules my_genes.rules
    python run_vase_ui.py --input cohort.xlsx --ped cohort.ped \
        --output results --gene-hit-rules my_genes.rules

Write one expression per line in a UTF-8 text file. Put an optional unique `[name]` above each expression. Unnamed rules receive a label based on their line number. A gene qualifies if any inclusion line matches. Lines starting with `EXCLUDE` override all inclusion lines, regardless of order. Blank lines and comments starting with `#` are ignored. For example, the following file selects genes based on recessive calls and GO scores, or on the proportion of families that are undiagnosed.

```text
[Recessive calls with a high mean GO score]
(n_comp_hets + n_homs > 5) AND (mean_go_enrichment > 0.8)

# Requires --undiagnosed for the subset count
[Enriched in undiagnosed families]
(n_families >= 5) AND (n_families_undiagnosed / n_families > 0.8)

[Frequently recurrent genes]
EXCLUDE Gene IN ("OBSCN", "PLEC", "NEB", "SYNE1", "MACF1", "TTN")
```

- Use column names from the summary or candidate sheet, including `mean_HPO_overlap`, plus `mean_AlphaMissense` and `mean_ESM1b`. Match the header's capitalisation. Use backticks around peer workbook headers such as `` `n_isec_other.xlsx` ``.
- Combine conditions with `AND`, `OR`, `NOT` and parentheses. Arithmetic supports `+`, `-`, `*` and `/`. Comparisons support `==`, `!=`, `<`, `<=`, `>`, `>=`, `IN` and `NOT IN`. Quote gene symbols. Gene matching ignores case and surrounding whitespace.
- Missing optional columns, missing numeric scores and division by zero give an unknown value. Comparisons against these values cannot qualify a gene on their own. Use `IS NULL` or `IS NOT NULL` to check availability explicitly. Recorded zeros are numeric values.
- VASE UI checks syntax and column names before opening the input workbooks. The file must contain at least one inclusion rule.

## Gene panels

Use one gene symbol per line. Matching is case-sensitive. To mark panel membership in the workbook and keep every gene in the reports and plots, run

    python run_vase_ui.py --input cohort.xlsx --ped cohort.ped \
        --output results --panel "$PANEL_PATH"

To restrict all reports and figures to panel genes, add `--panel-filter`. This replaces the previous custom panel filtering command.

    python run_vase_ui.py --input cohort.xlsx --ped cohort.ped \
        --output results --panel "$PANEL_PATH" --panel-filter

## Identifier aliases

Use `--aliases aliases.tsv` with `run_vase_ui.py` or `make_go_enrichments.py`.
The first column gives the canonical identifier. Matching is case-sensitive.

```tsv
Id	aliases	type
P12345	P23456,P34567	uniprot_id
CENPJ	CPAP,CENP-H	gene_name
```

Gene aliases apply to workbook SYMBOL values, panels and scoring seeds.
UniProt mappings apply to report accessions, score keys and seeds. To use an
accession directly as a seed, list it in a uniprot_id row. Choose canonical
IDs used by your reference data. Explicit mappings take precedence over
ordinary gene lookups. Conflicting targets within a type, chains, duplicate
resolved score keys and seeds matching both types cause errors.
