<p align="center">
  <img src="logos/ui_logo.svg" alt="VASE UI" width="200">
</p>

VASE UI is a program for easier viewing of genetic variants produced by [VASE](https://github.com/maarten-vda/vase), as well as the identification of novel causative genes.

## INTRODUCTION

VASE UI pairs each VASE Excel workbook with a pedigree file and creates secure, self-enclosed HTML reports organised by family and by gene.
You can review recurrent and de novo variants across families and use custom rules to shortlist candidate genes in an Excel workbook.
Cohort statistics and plots summarise inheritance patterns, read depth and the distribution of variants across the genome.
To prioritise genes for further investigation, you can compare patient phenotypes and score genes using the MANGO score derived from Gene Ontology annotations, the huMAP-RWR score derived from hu.MAP protein interaction data, and HPO term similarity between carriers of the same gene.

## INSTALLATION

Install VASE UI directly from GitHub with Python 3.10 or later and Git.

```bash
pip3 install git+https://github.com/maarten-vda/vase_ui.git --user
```

### Installing from source

On GitHub, select **Code → Download ZIP** and extract the archive. From the directory containing [setup.py](setup.py), run the following command.

```bash
pip3 install . --user
```

### Apptainer

Use Apptainer to pull the VASE UI image directly from Docker Hub. This also downloads required data files for generating the MANGO and huMAP-RWR scores.

```bash
apptainer pull vase_ui.sif docker://mvandenancker/vase_ui
apptainer exec --bind /path/to/input/,path/to/other_inputs vase_ui.sif vase_ui --help
```


### Reference files

 For a Python installation, download only the files needed for the desired features (See MANGO score, huMAP-RWR score, HPO similarity). Reports and plots work without these downloads.

| Reference file | Used for | Command-line option |
| --- | --- | --- |
| [`goa_human.gaf.gz`](https://current.geneontology.org/annotations/goa_human.gaf.gz) | Human gene annotations for Gene Ontology (GO) scoring | `--goa FILE` |
| [`go.json`](https://purl.obolibrary.org/obo/go.json) | GO terms and their relationships for GO scoring | `--go FILE` |
| [`gencc.tsv`](https://thegencc.org/download/action/submissions-export-tsv?format=new) | GenCC gene–disease annotations | `--gencc FILE` |
| [`humap3_complex_pairs_20240929.pairsWprob`](https://humap3.proteincomplexes.org/static/downloads/humap3/humap3_complex_pairs_20240929.pairsWprob) | hu.MAP protein interactions for network scoring | `--humap FILE` |
| [`corum_human_5.3.tsv`](https://mips.helmholtz-muenchen.de/fastapi-corum/public/file/download_current_file?file_id=human&file_format=txt) | Human CORUM protein complexes for model optimisation | `--corum-complexes FILE` |


## USAGE/OPTIONS

**Required** applies to standard workbook analysis. Score generation or optimisation and workflow diagrams can run without `--input` or `--ped`. 

### Inputs and annotations

| Option | Purpose | Input | Required |
| --- | --- | --- | --- |
| `-h`, `--help` | Show usage and exit. | None | No |
| `--input` | VASE reports to analyse. | One or more comma-separated VASE Excel paths with distinct filename stems | Yes |
| `--ped` | Determine family pedigrees. | Comma-separated PED paths, one per workbook in the same order as --input | Yes |
| `--output` | Output directory. | Directory path (default is current directory). Directory is created if it does not already exist | No |
| `--aliases` | Map alternative gene symbols and UniProt IDs to canonical identifiers. | TSV with columns `Id`, `aliases` and `type` | No |
| `--panel` | Highlight panel genes in the per-gene output. | Text file with one gene symbol per line | No |
| `--panel-filter` | Filter reports and plots for genes in --panel. Requires `--panel`. | None | No |
| `--undiagnosed` | Highlight undiagnosed probands in reports and generate separate statistics for only undiagnosed probands in the per-gene output. | Text file with one proband ID per line | No |
| `--gene-hit-rules` | Replace the [default filtering rules](data/default_candidate_genes.rules) in the identification of candidate causative genes. | Candidate gene rules file | No |
| `--params` | Override selected settings or reference paths in [params.toml](data/params.toml). These parameters influence the generation and optimisation of the phenotype comparison and gene scoring, figure generation, and report generation. | TOML file | No |
| `--gencc` | Annotate whether genes in per-gene output are known to be causative. | GenCC submissions TSV | No |
| `--offline` | Skip UniProt web lookups for unmapped gene symbols. | None | No |

### Reports and figures

| Option | Purpose | Input | Required |
| --- | --- | --- | --- |
| `--plots` | Disable plots, draw density and read depth, or add cohort figures and a combined PDF. | `none`, `basic` (default) or `all` | No |
| `--figure-style` | Select the layout. Publication and thesis layouts add multi-panel figures with `--plots all`. | `standard` (default), `publication` or `thesis` | No |
| `--no-reports` | Skip HTML, Excel and TSV report generation, only generate figures. | None | No |
| `--methods-report` | Write `analysis_manifest.json` and `methods_report.md`. These files detail a technical record of the image used, and a description of analysis methodology. | None | No |
| `--plot-programmatic-workflow` | Generate diagrams of the overall workflow and role of specific scripts. | None | No |

### Phenotype comparisons

Phenotype comparison identifies genes where probands share similar phenotypes, based on supplied HPO terms (see [example](test_data/phenotypes.tsv)). All phenotype options require `--phenotype-similarity`. For benchmarking, use `--compare-phenotype-metrics` and `--diagnoses` together.

| Option | Purpose | Input | Required |
| --- | --- | --- | --- |
| `--phenotype-similarity` | Compare carrier phenotypes across families. | TSV of proband IDs and Human Phenotype Ontology (HPO) IDs, see [example](test_data/phenotypes.tsv) | No |
| `--phenotype-metric` | Select the similarity metric for the report. | `jaccard` (default), `ancestor_jaccard`, `simgic`, `resnik_bma`, `lin_bma` or `jiang_bma` | No |
| `--phenotype-permutations` | Set the number of matched draws per testable gene. | Positive integer (default 10,000) | No |
| `--phenotype-seed` | Set the random seed for matched comparisons. | Nonnegative integer (default 0) | No |
| `--compare-phenotype-metrics` | Benchmark all six metrics against known diagnoses. Use this option to determine optimal parameters for phenotype comparison on a cohort where some members have diagnoses. `--diagnoses` is required with this option. | None | No |
| `--diagnoses` | Identify known diagnoses for benchmarking. `--compare-phenotype-metrics` is required with this option. | TSV of proband IDs and causative genes | No |

### Gene scoring and optimisation

VASE UI contains two models to identify potential causative genes. The MANGO score is based on Gene Ontology labels and can identify genes in relevant biological processes, and the HuMap-RWR score is based on hu.MAP interaction data collated from several large scale AP-MS experiments. Model structure and optimisation details are found on the wiki. 

To generate both sets of scores using downloaded references without a TOML file, run:

```bash
vase_ui --make_go_enrichments genes.tsv --make_humap_rwr genes.tsv \
    --goa data/goa_human.gaf.gz --go data/go.json \
    --humap data/humap3_complex_pairs_20240929.pairsWprob \
    --output results
```

Or alternatively with singularity (where reference files are automatically downloaded):
```bash
apptainer exec --bind path/to/genes.tsv vase_ui \
    --make_go_enrichments genes.tsv \
    --make_humap_rwr genes.tsv \
    --output results
```

[`genes.tsv`](test_data/genes.tsv) contains one gene symbol per line, optionally followed by a proband count to weight MANGO and huMAP-RWR scores by occurence in a cohort. 


| Option | Purpose | Input | Required |
| --- | --- | --- | --- |
| `--goa` | Map proteins to GO terms for scoring and optimisation. | Gzip-compressed GO annotation file (`.gaf.gz`) | No |
| `--go` | Label terms in generated GO scores. | GO ontology JSON file | No |
| `--humap` | Define the network for scoring and optimisation. | hu.MAP interaction pairs file | No |
| `--make_go_enrichments` | Generate or reuse GO scores. | `genes.tsv` or saved GO scores TSV | No |
| `--make_humap_rwr` | Generate or reuse hu.MAP network scores. | `genes.tsv` or saved hu.MAP scores TSV | No |
| `--optimise` | Tune both models, or omit the list to tune only the models selected by the generation options. | `genes.tsv` (optional) | No |
| `--corum-complexes` | Define validation groups for a new optimisation run. | Human CORUM complex TSV | No |
| `--optimise-use-cached` | Redraw results without refitting. Requires `--optimise` without `genes.tsv`. | Directory containing saved optimisation results | No |

## AUTHOR

Written by Maarten van den Ancker at the University of Edinburgh.

LLM Usage Disclosure: Coding tasks were assisted by the Language Models GPT 4o, GPT 6 Luna, Claude Sonnet 4.5, and GitHub copilot. All LLM outputs were verified by the author and used in accordance with the [University of Edinburgh Generative AI policy](https://information-services.ed.ac.uk/computing/communication-and-collaboration/elm/generative-ai-guidance-for-students/using-generative).

## COPYRIGHT AND LICENSE

Copyright (c) 2026 Maarten van den Ancker

VASE UI is distributed under the [MIT License](LICENSE).

<details>
<summary>Full guide to reports, scoring, validation and development</summary>

### Default outputs

VASE UI is used to convert Excel variant reports produced by [VASE](https://github.com/david-a-parry/vase) to HTML reports for ease of clinical interpretation. By default, each input produces the following reports and figures.
1. Per-family report: Variants in the input VASE report organised by family ID, which is the same structure as the VASE excel reports. 
2. Per-gene report: Variants in the input VASE report organised by gene. This allows quick searching of variants in a gene of interest across a cohort. 
3. The per-gene workbook `<input-stem>_per_gene.xlsx` lists variant counts for each gene, including recurrent, de novo and ClinVar pathogenic variants.
4. Cohort statistics: `<input-stem>_stats.tsv` with proband and family structure counts, total and de novo variant counts, variant counts by zygosity, recurrent variant counts, and compound heterozygous probands. De novo counts include variants carried by a proband whose two parents are present in the corresponding family sheet and have reference genotypes. Family structures count parents only when their samples are columns in the corresponding family sheet. Scaled counts count each site once per proband. For recurrence, the unit is a carried ALT allele observed in at least two families. The scaled recurrence count sums the number of distinct probands carrying each recurrent allele.
5. Genome-wide density figure in PDF, SVG and PNG for reports with valid variant coordinates.
6. Read depth histogram in PDF, SVG and 600 dpi PNG when carrier depths are available.

### Reading the per-gene workbook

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

### Candidate genes

Every `_per_gene.xlsx` includes a second sheet named `Candidate_genes`. The first sheet retains all genes in the report. VASE UI automatically loads [data/default_candidate_genes.rules](data/default_candidate_genes.rules) from the installation directory. The full candidate list uses all families after any panel filtering. With `--undiagnosed`, `Candidate_genes_undiagnosed` applies the same rules independently to the selected family sheets. Variant and family counts, phenotype statistics, comparisons with other selected cohorts and predictor means are recalculated on this subset. The GO scores and reference annotations are shared. When evaluating rules for this sheet, both `n_families` and `n_families_undiagnosed` refer to the selected cohort. An empty selection produces an empty candidate sheet with headers.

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

#### Custom gene hit rules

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

### GenCC annotations

Docker downloads the [GenCC submissions TSV](https://thegencc.org/download/action/submissions-export-tsv?format=new) into `/app/data/gencc.tsv` at build time. Analysis uses this local file and requires no GenCC network access. For a local installation, place the same export in `data/gencc.tsv` or supply `--gencc PATH` to use a specific release. Keep the original TSV and its checksum with each analysis.

VASE UI matches `gene_symbol` to the workbook symbol, ignoring case and surrounding whitespace. The summary and candidate sheets keep one row per gene. When the reference is available, they include five fields aggregated over all submissions and diseases for that gene.

- `known_disease_gene` is TRUE for at least one Limited, Supportive, Moderate, Strong or Definitive submission.
- `known_disease_gene_moderate_or_higher` is TRUE for at least one Moderate, Strong or Definitive submission.
- `GenCC_diseases` lists distinct `disease_title` values.
- `GenCC_inheritance` lists distinct `moi_title` values.
- `GenCC_classification` lists all distinct evidence classifications, including disputed and refuted submissions.

The flags apply across diseases. A disputed or refuted submission remains visible and does not cancel a positive submission. FALSE means the threshold was unmet in this release, including when the symbol was absent. It cannot establish novelty. The combined lists are sorted independently, so their entries cannot be paired by position.

Use the original GenCC TSV to check individual submissions and resolve which classifications belong to each disease. No gene is excluded on the basis of GenCC unless a custom rule explicitly requests it. If no local reference is available, GenCC fields are unavailable to rules. An explicit path to an invalid file raises an error.

### Comparing phenotypes offline

Supply a tab-separated file with one proband ID and one HPO ID per row. The columns can appear in either order. The optional header uses `proband_id` (or `participant_id`) and `hpo_id`. Without a header, the first complete row identifies the HPO column by the `HP:` prefix followed by seven digits. Rows with either ID missing or blank are skipped. Match the proband ID to the individual ID in the PED, including any leading zeroes.

```tsv
participant_id	hpo_id
001	HP:0001250
001	HP:0000252
002	HP:0000252
002	HP:0001263
```

    python run_vase_ui.py --input cohort.xlsx --ped cohort.ped --output results \
        --phenotype-similarity "$PHENOTYPES_TSV" --offline

For each gene, VASE UI compares unordered pairs of affected carriers from **different PED families**. This excludes siblings and all other within-family comparisons. Each eligible pair has equal weight. Jaccard similarity divides the number of shared exact HPO IDs by the number of distinct IDs in either profile. If the example participants belong to different families, their score is 1/3. Duplicate annotations do not increase the score. Default Jaccard scoring uses only the TSV and requires no ontology or internet connection. The optional `--offline` flag also disables the UniProt fallback for unmapped genes.

`n_phenotyped_families`, `n_phenotype_pairs` and `mean_phenotype_similarity` describe the observed comparisons. Fewer than two profiled carrier families leave the mean blank. For exact Jaccard, zero means no shared terms. `Phenotype_pairs` contains participant IDs and observed pair scores. `shared_phenotypes` lists HPO IDs present in at least two carrier families, together with counts, denominators and proportions among profiled carrier families and all profiled families. Each family contributes at most once per term. Both detailed worksheets describe the full cohort and continue on numbered sheets if needed.

#### Selecting a similarity metric

Set `metric` under `[phenotypes]` in `data/params.toml` or a custom `--params` file. A command-line override such as `--phenotype-metric lin_bma` takes precedence. The same metric applies to the observed scores, permutations and pair worksheet. The shared terms worksheet always lists exact input annotations.

| Metric | Calculation |
| --- | --- |
| `jaccard` | Intersection size divided by union size for the original profiles |
| `ancestor_jaccard` | Jaccard after adding all ancestors except the universal root |
| `simgic` | Sum of information content (IC) in the expanded intersection divided by that in the expanded union |
| `resnik_bma` | IC of the most informative common ancestor (MICA), aggregated by best match average |
| `lin_bma` | Twice the MICA IC divided by the sum of the two term ICs, aggregated by best match average |
| `jiang_bma` | Jiang–Conrath similarity `1 / (1 + IC(a) + IC(b) - 2 IC(MICA))`, aggregated by best match average |

Best match average takes each original term's best match in the other profile, averages within each direction, then averages the two directions equally. All ontology metrics read `data/hpo_hierarchy.json` locally. Intrinsic Seco IC is `1 - log(1 + unique descendants) / log(number of terms)`. This measures ontology specificity independently of cohort prevalence. The root has IC 0 and leaves have IC 1. Unknown IDs are isolated with IC 1 and can match only themselves. Undefined zero-denominator comparisons score zero.

#### Benchmarking with known diagnoses

Use a two-column tab-separated file. The header is optional. Preserve leading zeroes in IDs and use exact gene symbols as reported in the workbook. Duplicate proband–gene pairs count once.

```tsv
proband_id	causative_gene
001	SCN1A
002	KCNQ2
```

```bash
python run_vase_ui.py --input cohort.xlsx --ped cohort.ped --output results \
    --phenotype-similarity phenotypes.tsv --compare-phenotype-metrics \
    --diagnoses diagnoses.tsv --offline --plots all --figure-style thesis
```

Comparison evaluates all six metrics using the same seed and matched draws on each full workbook. The selected metric still supplies the report and any undiagnosed subset. Comparison runs separately from `--optimise` and leaves the default unchanged.

- `<stem>_phenotype_metrics.tsv` reports coverage, median causal gene rank, recall at 1, 5 and 10, mean reciprocal rank, median causal gene Z-score, normalised recovery AUC through ranks 10 and 100, and elapsed seconds per metric.
- `<stem>_phenotype_ranks.tsv` lists each diagnosis, number of rankable candidates, rank, Z-score and status per metric.
- `<stem>_phenotype_thresholds.tsv` counts tested genes, genes passing each HPO FDR cutoff and profiled diagnoses recovered. Recovery requires the proband to carry the causal gene and that gene to pass the cutoff. These counts describe the HPO condition alone, before candidate inclusion and exclusion rules.

For each profiled proband, rank their carried genes by decreasing cohort Z-score, calculated as (observed mean − permutation mean) / permutation standard deviation. Tied genes receive their average rank. Genes without a matched test or with effectively zero null variation cannot be ranked. Missing, uncarried and unrankable causal genes count as misses for recall and reciprocal rank. Medians use ranked diagnoses only. Unprofiled or out-of-cohort IDs are listed and excluded from aggregate performance. Check coverage alongside the medians, particularly for genes seen in only one family.

Runtime includes scoring and permutations, excluding shared ontology setup, ranking and file writing. The program caches repeated term and participant comparisons and processes metrics in sequence. For a quick trial, add `--phenotype-permutations 1000`. Use more draws for stable ranks and p-values.

#### Reading the comparison figures

With `--plots all`, the `<stem>_plots/gene_discovery/` directory contains PDF, SVG, PNG and caption files. The combined visualisations PDF also includes these plots. Use `--plots none` for tables alone.

- **phenotype_recovery** shows the fraction of profiled diagnoses recovered within the first *k* genes. Normalised recovery AUC through *K* is the mean of recall at every integer cutoff from 1 through *K*. A gene ranked second contributes 0.9 to AUC through rank 10. A missed diagnosis contributes zero. The logarithmic axis changes only the display. This is a review-budget measure, distinct from ROC AUC. When candidate lists are short, also inspect recall at 1 and the number of rankable candidates.
- **phenotype_ranks** compares causal genes with other carried genes in the same probands. A proband must have a ranked causal gene and at least one ranked comparator. Each proband–gene pair contributes once, so longer candidate lists contribute more background observations. The other genes are not independently verified negatives. The plot shows dots for groups with no rank variation.
- **phenotype_enrichment** compares the number of profiled carrier families against the gene's similarity Z-score. Each metric uses one point per rankable gene carried by a diagnosed proband. Highlighted genes are causal in at least one such carrier. Genes shared by several probands appear once per panel.

Plots without eligible observations are omitted. With one causal gene per proband and *k* predictions per proband, precision at *k* equals recall at *k* divided by *k*. A separate rank-based precision–recall plot would largely repeat the recovery curve.

#### Choosing an HPO candidate rule

Choose a review budget before comparing metrics. For example, use `recovery_auc_10` if reviewing up to ten genes per proband. Then compare the number of genes flagged and the diagnostic recall at `HPO_FDR` cutoffs of 0.01, 0.05 and 0.10. A possible inclusion rule for a 5% target is

```text
[Phenotype enrichment across families]
HPO_FDR <= 0.05
```

This tests enrichment relative to the matched permutation background. It does not estimate the probability of gene causality. The BH adjustment is within each metric and cohort. Selecting a metric or cutoff on the same diagnoses used for evaluation can overstate performance. Freeze both choices and validate with independent families, recomputing scores and permutations on the validation cohort. To preserve the existing defaults, use a copy of `data/default_candidate_genes.rules` with `--gene-hit-rules`. Adding an inclusion rule allows genes to qualify through that rule alone, subject to exclusions.

If few genes pass, check permutation resolution. With *B* draws the smallest possible empirical p-value is 1 / (*B* + 1). Detecting a single isolated hit at BH level 0.05 among 10,000 tested genes can require at least 199,999 permutations.

#### Matched permutation analysis

The null distribution estimates how much phenotype overlap would occur among comparable groups of affected participants in the same cohort. Eligible participants have a nonempty profile, a matching PED family and a sample column on that family's worksheet. Background participants can include carriers. The procedure uses 10,000 permutations and seed 0 by default. Override these using `--phenotype-permutations N` and `--phenotype-seed N`.

1. Group participants by the number of distinct HPO terms, using bins of 1, 2–3, 4–7, 8–15 and so on. Match families by the complete set of these bins, including multiplicities.
2. Exchange families within each matching group without replacement per draw. Within each sampled family, draw the required number of participants from each bin. This preserves the number of carrier families, profiled family sizes, carrier counts per family and approximate annotation depth.
3. Recompute the cross-family mean using the selected metric in each draw. Genes with identical matching requirements share the same null draws. `expected_HPO_overlap` is the mean of these simulated statistics. `HPO_overlap_difference` is observed minus expected.
4. For B draws and b simulated means at least as large as the observed mean, `HPO_empirical_p` is the one-sided probability estimate (b + 1) / (B + 1). Ties count towards b. `HPO_FDR` is the Benjamini–Hochberg adjusted p-value across all testable genes before candidate selection. The full and undiagnosed cohorts are evaluated and adjusted separately.

Inferential fields remain blank when there are no cross-family comparisons or when matching permits no alternative set of carriers. These tests measure phenotype convergence conditional on the matched variables. They do not establish causality.

### Choosing plots and reports

| Options | Outputs per input |
| --- | --- |
| `--plots none` | Reports only |
| `--plots basic` (default) | Reports, genome density and read depth |
| `--plots all` | Reports and the full figure collection |
| `--no-reports` | Genome density and read depth only |
| `--plots all --no-reports` | Full figure collection only |

All data analyses require a workbook and PED. Plots use transcript rows after optional panel filtering and checks for mismatched ALT annotations. Full plots can use GO scores and undiagnosed family IDs even with `--no-reports`. Basic plots alone skip these inputs.

To create just the full collection, run

    python run_vase_ui.py --input cohort.xlsx --ped cohort.ped --output results --plots all --no-reports

Basic mode writes figures beside the reports. Full mode places all available figures in `results/cohort_plots/`, with one PDF, editable SVG and 600 dpi PNG per figure and a combined `cohort_visualisations.pdf`. Each figure has a `_legend.txt` file. The combined PDF includes a numbered legend beneath each plot. Plots that lack usable data are omitted.

| Folder | Figures |
| --- | --- |
| `quality_control` | Carrier read depth, genotype quality, REF/ALT allele balance, depth versus balance, variant QUAL |
| `variant_characteristics` | Genome density, variant type, transitions and transversions, signed indel length, zygosity, consequence, impact, VASE inheritance model and ClinVar significance |
| `pathogenicity` | Available CADD PHRED, AlphaMissense, REVEL, SpliceAI, ESM1b, VARITY-R, SIFT, PolyPhen, LOEUF and pLI distributions and Spearman correlations |
| `population_frequency` | gnomAD exome and genome frequency distributions on log scales with missing frequencies counted as zero |
| `cohort_statistics` | Variants per proband, recurrence, top genes by distinct carrier count, inheritance by ranked proband and annotation completeness |
| `gene_discovery` | Family recurrence against distinct sites, candidate filtering, highest GO means and, when available, training terms, held-out ranks and validation curve |
| `multi_panel` | In publication and thesis styles, combined figures for groups with at least two available plots |

Use `--figure-style standard` for the default layout, `publication` for 85 mm compact and 180 mm wide figures, or `thesis` for 165 mm figures. Both print styles assemble lettered multi-panel figures with `--plots all`. The individual exports remain available.

    python run_vase_ui.py --input cohort.xlsx --ped cohort.ped --output results \
        --plots all --figure-style thesis --undiagnosed families.txt

The gene recurrence scatter plot counts families with affected carriers on the horizontal axis and distinct reported sites on the vertical axis. Larger circles represent coincident genes. The flowchart counts distinct gene symbols after each applicable step, including optional panel filtering and undiagnosed family selection. The final group has affected carriers in at least two families. This descriptive subset does not change the workbook or impose an additional frequency filter.

Allele balance uses called ALT depth divided by REF plus called ALT depth for REF/ALT heterozygotes with usable AD. Proband ranks hide sample IDs. Each carrier call contributes once to the stacked plot, with overlapping VASE models grouped together. VASE models describe the search criteria and do not establish inheritance.

The balance histogram and the depth–balance plot mark equal REF and ALT contributions at 0.5. The SNV substitution figure gives the transition/transversion ratio, which is undefined when no transversions are present. The gnomAD plots count missing frequencies as AF = 0 in the hatched bar and show positive frequencies on a log scale. The subtitle reports how many values in the zero bar were missing.

The variant quality (QUAL) histogram spans 0–10,000 in bins of 5. Scores above 10,000 enter the final bin and the subtitle reports how many were capped. The median uses the original scores. The recurrence histogram shows carrier probands per reported site, including siblings, with a logarithmic scale for the site count. Use `n_recurrent` for the cross-family allele count.

ClinVar labels are matched without regard to case, repeated spaces, underscores or spacing around a slash. Combined labels such as `pathogenic/likely pathogenic` remain a single category.

Variant type and substitution plots count alternate alleles. Indel length is ALT length minus REF length. For categorical annotations, a variant contributes once to each distinct label across transcripts. Predictor plots use one value per variant, taking the minimum for SIFT, ESM1b and LOEUF and the maximum for the other scores. Gene constraint scores therefore describe the genes represented by reported variants, weighted by variant count. Correlations use raw score directions and require at least three shared variants and variation in both predictors. Completeness uses distinct variants as the denominator.

### Reading the depth histogram

The `<input-stem>_read_depth` figure counts one observation per affected PED sample and distinct variant (chromosome, position, reference and alternate alleles). It uses the sample's total `FORMAT/DP` whenever `GT` contains a called alternate allele. For example, two probands carrying the same variant contribute two depths, while a single `1/2` call contributes one. Reference-only calls and genotypes with no called alternate allele contribute nothing.

The histogram uses the input sheets after optional gene panel filtering, before HTML annotation filtering. Duplicate transcript rows count once. The console reports carrier calls with missing or invalid DP separately. The dashed line marks the median.

### Reading the density figure

The figure assumes **GRCh38** coordinates. Each chromosome uses the same physical scale. Triangles mark the midpoints of the bundled UCSC centromere intervals. Mitochondrial variants contribute to the overall count and are listed separately in the subtitle.

Each coloured window counts distinct combinations of chromosome, position, reference and alternate alleles across the filtered report. Repeated observations across families count once. Positions 1 through 1,000,000 form the first window. The final window on each chromosome shows the raw count for its remaining bases. The colour bar uses a square-root scale from zero to the largest nuclear window count in that report. Check the scale when comparing reports. Counts reflect the reported variants and can vary with sequencing coverage and filtering.

Use `<input-stem>_ideogram.pdf` for vector artwork with embedded fonts, `_ideogram.svg` for editable labels, or `_ideogram.png` for a 600 dpi raster at 180 mm width.

The family and per-gene HTML reports are automatically split into numbered parts when needed to keep each file at or below 20 MB. Reports with no splitting use the original output filename; reports split into multiple parts use `_part_001`, `_part_002`, `_part_003`, and so on. Each part's selector lists every family or gene, and selecting one in another part opens the corresponding file. A single family or gene is kept intact even if it exceeds 20 MB; the generator prints a warning in that case.

The DNA helix appears while the selected tables load. Short same-file switches skip the animation. Each HTML part includes the animation and navigation scripts for offline use. Keep the two reports, their unnumbered entry pages and all numbered parts together when moving a split report.

___
## Usage and options

### Python quickstart

Run the examples from the repository root. See [Installing from source](#installing-from-source) to get a local copy.

After [installation](#installation), run the supplied example.

    python run_vase_ui.py --input test_data/tooltip_annotations_vase.xlsx \
        --ped test_data/tooltip_annotations.ped --output results

Open `results/tooltip_annotations_vase_report.html` in a browser. The same directory contains the per-gene HTML report, Excel workbook, cohort TSV and both basic figures.

### Programmatic workflow and script overview

To generate the workflow figures without reading a workbook or pedigree, run

    python run_vase_ui.py --plot-programmatic-workflow --output output

The first page of `output/vase_workflow.pdf` groups the Python scripts by processing stage. The next four pages cover execution order, plotting, report processing, Gene Ontology scoring and HTML rendering. The figures contain no sample data.

For a standalone image of the script overview, use `output/vase_workflow_overview.pdf`, the editable `.svg` or the 600 dpi `.png`.

Add `--plot-programmatic-workflow` to any analysis command to save these files alongside the requested outputs. VASE UI writes them once per run, even with multiple workbooks. The flag is independent of `--plots`. Combining `--no-reports --plots none` is valid only when requesting the workflow.

### General usage

    python run_vase_ui.py --input VASE_REPORT[,VASE_REPORT...] --ped PED[,PED...]
        [--output OUTPUT_DIR] [--plots {none,basic,all}] [--no-reports] [--plot-programmatic-workflow]
        [--panel PATH [--panel-filter]] [--undiagnosed UNDIAGNOSED_IDS] [--offline]
        [--phenotype-similarity PHENOTYPES_TSV [--phenotype-metric METRIC]
            [--phenotype-permutations N] [--phenotype-seed N]
            [--compare-phenotype-metrics --diagnoses TSV]]
        [--gene-hit-rules PATH] [--gencc TSV] [--methods-report]
        [--figure-style {standard,publication,thesis}]
        [--go_scores GO_TSV | --make_go_enrichments INPUT_TSV]
        [--goa GAF.GZ] [--go JSON] [--humap FILE]
        [--make_humap_rwr INPUT_TSV] [--params TOML] [--optimise [GENES]]

For multiple reports, list the workbook and PED paths in matching order. Each workbook uses its own pedigree.

    python run_vase_ui.py --input file1.xlsx,file2.xlsx,file3.xlsx \
        --ped file1.ped,file2.ped,file3.ped --output results

`--output` names a directory that VASE UI creates if needed. Without `--output`, files are written to the current working directory. Each workbook needs a distinct filename stem because the stem forms the prefix for its outputs. Only the per-gene spreadsheets compare input files. For each peer workbook, `shared_gene_<filename>` is TRUE when the gene also appears there, and `n_isec_<filename>` counts identical sites in that gene. A shared gene can have zero identical sites.

### Recording analysis methods

Add `--methods-report` to save a record of the whole invocation, including all workbook and PED pairs.

    python run_vase_ui.py --input cohort.xlsx --ped cohort.ped \
        --undiagnosed families.txt --phenotype-similarity phenotypes.tsv \
        --methods-report --offline --output results

- `results/methods_report.md` provides a methods draft with the applicable counting conventions, statistical methods, candidate rules and aggregate results for each cohort.
- `results/analysis_manifest.json` records UTC times, the Git commit when available, a SHA-256 digest of the Python sources, software versions, options, resolved parameter values, input pairings, reference files and output checksums. It distinguishes generated and imported GO and hu.MAP scores. The `parameters` section includes defaults and the final settings after overrides or optimisation. The `models` section identifies which models ran.

VASE UI computes SHA-256 checksums in chunks. This requires additional disk reads, including for large workbooks, references and figures. The inventory covers analysis outputs from the current run and excludes the two documentation files. Without the flag, no manifest or methods draft is generated. Use a separate output directory for each run because subsequent successful runs with the flag replace both files.

Input paths use filenames only. The reports omit participant records and family identifiers. Review filenames, custom rule text and small cohort counts before sharing. Keep the original inputs and reference releases alongside the manifest. Upstream VASE filters, genome build, VEP release and the training methods behind imported scores require separate documentation. Online UniProt responses are not archived.

### Gene panels

Use one gene symbol per line. Matching is case-sensitive. To mark panel membership in the workbook and keep every gene in the reports and plots, run

    python run_vase_ui.py --input cohort.xlsx --ped cohort.ped \
        --output results --panel "$PANEL_PATH"

To restrict all reports and figures to panel genes, add `--panel-filter`. This replaces the previous custom panel filtering command.

    python run_vase_ui.py --input cohort.xlsx --ped cohort.ped \
        --output results --panel "$PANEL_PATH" --panel-filter

### Docker

The Docker image runs `vase_ui` as its entry point. Pass the arguments directly after the image name. These commands build a local image, mount the supplied inputs read-only and save the outputs to `results/` on the host.

    docker build -t vase_ui:local .
    mkdir -p results
    docker run --rm -v "$PWD/test_data:/input:ro" -v "$PWD/results:/output" vase_ui:local \
        --input /input/tooltip_annotations_vase.xlsx \
        --ped /input/tooltip_annotations.ped --output /output

### Apptainer

If you haven't downloaded the image yet, pull it from Docker Hub.

    apptainer pull vase_ui.sif docker://mvandenancker/vase_ui

Invoke `vase_ui` explicitly after the image path.

    apptainer exec vase_ui.sif vase_ui --help
    mkdir -p results
    apptainer exec --bind "$PWD/test_data:/input:ro" --bind "$PWD/results:/output" \
        vase_ui.sif vase_ui --input /input/tooltip_annotations_vase.xlsx \
        --ped /input/tooltip_annotations.ped --output /output

### Required arguments for data analysis

		--input VASE_REPORT[,...]	Comma-separated paths to input VASE Excel reports

		--ped PED[,...]			Comma-separated PED paths in the same order as --input

### Optional Arguments

		--plots {none,basic,all}	Select figure collection (default basic).
		--figure-style {standard,publication,thesis}	Select the print layout.
		--phenotype-similarity PHENOTYPES_TSV	Add cross-family HPO comparisons to the workbook.
		--phenotype-metric METRIC	Choose a report metric (default jaccard).
		--compare-phenotype-metrics	Benchmark all six metrics separately from --optimise.
		--diagnoses TSV			Known proband–gene pairs for comparison (optional header).
		--phenotype-permutations N	Number of matched draws per test (default 10000).
		--phenotype-seed N		Nonnegative seed for HPO permutations (default 0).
		--gene-hit-rules PATH		Replace the default rules and exclusions for both candidate sheets.
		--methods-report		Save analysis_manifest.json and methods_report.md once per run.
		--gencc TSV			Override the local GenCC submissions file.
		--offline	Disable UniProt web lookups for unmapped symbols.
		--plot-programmatic-workflow	Write the workflow PDF and script overview once per run.
		--no-reports			Skip HTML, Excel and TSV reports.

		--output OUTPUT_DIR		Directory for output files (created if needed;
						defaults to the current working directory)

		--panel PATH			Add in_panel to the per-gene workbook using a file
						of gene symbols, one per line.

		--panel-filter			Restrict reports and plots to the genes in --panel PATH.

		--go_scores GO_TSV		Path to an existing Gene Ontology similarity scores TSV.

		--make_go_enrichments INPUT_TSV	Generate or reuse GO similarity scores.
		--make_humap_rwr INPUT_TSV	Generate or reuse hu.MAP network scores.
		--goa GAF.GZ			Compressed GO annotations.
		--go JSON			GO ontology.
		--humap FILE			hu.MAP interaction pairs.
		--params TOML			Override settings in data/params.toml.
		--optimise [GENES]		Tune both models on GENES or use the --make_* inputs.

		--undiagnosed UNDIAGNOSED_IDS	Path to TXT file of family IDs with undiagnosed 
						probands. This enables highlighting in reports 
						which variants are in undiagnosed probands and 
						identification of recurrent variants in 
						undiagnosed families.



___
## Gene scoring and parameter files

Both models accept a headerless list of human gene symbols, one per line, or a two-column TSV of symbols and positive integer proband counts. Use a single format throughout the file. The local gene map converts symbols to UniProt accessions. Use `--offline` to disable web lookups for unmapped symbols. A one-column list gives each mapped accession one vote, including when multiple aliases are present. In a two-column list all counts for the same accession are summed. Check for accidental duplicates before running.

    python run_vase_ui.py --input cohort.xlsx --ped cohort.ped --offline \
        --make_go_enrichments genes.tsv --make_humap_rwr genes.tsv \
        --plots all --output results

Omit the workbook and pedigree to generate score files alone. Each model runs once for all workbooks. To reuse scores, pass the resulting files to the same flags. The loader recognises their headers. Saved scores retain the original model's weighting. Keep the validation and term files beside their score file to regenerate the corresponding plots.

    python run_vase_ui.py --input another.xlsx --ped another.ped \
        --make_go_enrichments results/go_enrichment_scores.tsv \
        --make_humap_rwr results/humap_scores.tsv --output another_analysis

[The bundled parameter file](data/params.toml) defines the defaults and search grids. Pass a partial file with `--params my_params.toml`. The remaining settings use the defaults. Explicit phenotype and reference file flags override their TOML values. Relative paths in a custom `[references]` section resolve beside that file. Use paths visible inside the container for Docker runs.

```toml
[humap]
alpha = 0.6

[go]
aspect_weights = [1, 2, 1]

[reports]
max_html_file_size_bytes = 50000000
```

Other sections control the phenotype metric, phenotype permutations, the random seed, validation cutoffs in percent, ranking plot lengths, ideogram bin size in base pairs and the QUAL histogram. Rule expressions remain in the separate candidate rules file. Runs with custom settings or a generation flag save `analysis_params.toml` when writing reports. This records the invocation settings. Keep the original generation settings with any reused score files. Optimisation writes its selected settings to `optimised_params.toml`.

### hu.MAP random walk with restart

Docker downloads and verifies the [hu.MAP 3.0 complex pairs](https://humap3.proteincomplexes.org/download). For local generation, run

    wget -P data https://humap3.proteincomplexes.org/static/downloads/humap3/humap3_complex_pairs_20240929.pairsWprob

Each tab-separated record gives two UniProt accessions and their predicted interaction probability. VASE UI loads the headerless release or a labelled file starting with `uniprot1` and `uniprot2`. It keeps edges at or above the configured minimum and retains all original nodes, including newly isolated proteins.

Let A be the undirected weighted adjacency matrix after filtering and D the diagonal matrix of weighted degrees. The restart vector p₀ is proportional to the matched seed counts and sums to one. With restart probability α and degree exponent b, the update is

$$p_{t+1}=(1-\alpha)D^{-b} A D^{b-1} p_t + \alpha p_0.$$

At b = 0.5 this is symmetric normalisation. Varying b balances the degree correction between receiving and sending proteins while keeping the operator similar to the random walk matrix on connected nodes. Isolates receive only the restart contribution. Defaults use α = 0.4, all edges, at most 100 iterations and an L1 change below 0.000001. The scorer returns the newest iterate and reports an error if it fails to converge.

`humap_scores.tsv` contains the accession (`Key`), gene symbol, raw `humap_score`, `humap_score_norm` (minimum rank divided by network size), `humap_is_seed`, normalised seed weight and weighted degree. Raw scores measure diffusion strength. A percentile of 0.95 indicates a rank near the top 5%. The workbook and custom candidate rules expose both scores and the seed flag. The HTML header shows the percentile and identifies seeds. Missing proteins have blank scores. Unreachable proteins have zero raw scores. The original diffusion script's CSV with `uniprot_id,rwr_score,is_seed` is also accepted, with percentiles calculated over its rows.

`humap_scores_validation.tsv` holds out one accession at a time, renormalises the remaining weights and reruns diffusion. The held-out protein remains in the graph. Ranks exclude all training accessions. Unmapped genes and folds with no other seeds are reported separately. With `--plots all`, VASE UI plots top non-seed report genes, held-out ranks and the tie-aware recovery curve when data are available.

### Nested cross-validation and optimisation

Tune both models on a shared training file, or specify one model with a generation flag. Optimisation requires the original genes and their reference data.

    python run_vase_ui.py --optimise genes.tsv --offline --output tuning
    python run_vase_ui.py --optimise --make_humap_rwr genes.tsv --output tuning_humap
    python run_vase_ui.py --optimise --make_go_enrichments genes.tsv --output tuning_go

Each model directory includes a vector `optimisation.pdf` and a 300 dpi `optimisation.png` unless you specify `--plots none`. Panel A shows eligible settings from the final cross-validation search. Look up trial IDs in `parameter_search.tsv`. Panel B estimates performance on held-out outer folds, pooling accessions with equal weight. The faint lines show individual folds. The random baseline is the expected recovery under random ranking.

The accompanying `parameter_sensitivity.pdf` and `.png` show every parameter pair. Each cell averages full-panel cross-validation scores over eligible combinations of the remaining parameters. A dash means no eligible combination. Convergence failures can change the mix of settings contributing to each mean. Use `parameter_search.tsv` to inspect individual trials.

Optimisation automatically writes `methods_report.md` and `analysis_manifest.json`. The default comparator uses the starting model settings, including any `--params` overrides. In `paired_performance.tsv` each row compares the same outer test fold under those settings and the winner selected using only that fold’s training data. The corresponding figure connects each pair and shows pooled recovery against the expected random diagonal. Folds with a nonconvergent baseline are flagged and excluded from paired plots.

Each model’s `rank_changes.tsv` lists input gene symbols, including unmatched genes with missing ranks. Aliases share one accession-level evaluation. Positive gains mean better ranks after tuning. The rank change figure highlights gains outside Q1 − 1.5 × IQR or Q3 + 1.5 × IQR and labels up to five extreme gains and losses each. These are descriptive flags, not significance tests. Both figures are exported as PDF and PNG unless `--plots none` is set.

The pooled recovery curves show pointwise 95% bootstrap intervals from 1,000 accession resamples using the optimisation seed. Both paired curves use the same draws. Intervals describe held-out accessions conditional on the fitted models and do not capture refitting or split variability. `default_vs_optimised.tsv` pools matched accessions and reports optimised minus default. Lower median rank percentiles are better. Each model's `parameter_stability.tsv` and heatmap compare inner-search winners across outer folds with the full-panel winner. Match counts exclude the final column. Fixed settings always match, and ties follow grid order.

To redraw all five figures per model and rebuild the stability and comparison tables without scoring or downloading references, run

    python run_vase_ui.py --optimise --optimise-use-cached tuning

This reads the saved TOML, summary and model TSVs, including rank changes and paired performance. It writes to `tuning/regenerated/` by default. Use `--output PATH` for another destination. The original methods report and manifest describe the fitting run. A run with `--plots none` also saves the tables needed for regeneration.

### Causative gene coverage

A fresh `--optimise` run writes `gene_membership.tsv` for the union of the submitted training lists and `gene_coverage.tsv` for the counts and percentages in `methods_report.md`. Each resolved symbol counts once regardless of training weight. The membership table includes the UniProt accession, training lists, distinct positive GO term counts for molecular function (MF), biological process (BP) and cellular component (CC), hu.MAP network presence before edge filtering, and human CORUM complex IDs. GO counts include root terms and exclude negated annotations. An unmapped symbol or unavailable optional reference yields `Unknown`. Percentages use all submitted resolved symbols. The validation folds still operate on distinct mapped accessions.

### Human CORUM validation groups

Both models use human complexes from [CORUM](https://mips.helmholtz-muenchen.de/corum/) for validation. hu.MAP still supplies the RWR interaction network. GO scoring uses GO annotations. Neither model uses CORUM memberships as scoring features.

Docker downloads the [human table](https://mips.helmholtz-muenchen.de/fastapi-corum/public/file/download_current_file?file_id=human&file_format=txt) and verifies the CORUM 5.3 checksum. For local runs save that release as `data/corum_human_5.3.tsv` or specify a CORUM export explicitly. The TSV must include `complex_id`, `organism` and `subunits_uniprot_id`. Only Human records are used. Semicolon-separated UniProt accessions are matched exactly, retaining isoform suffixes.

    python run_vase_ui.py --optimise genes.tsv --corum-complexes corum_human.tsv --output tuning

Individual validation retains all model-mapped panel accessions. The main `stratified_recovery.tsv` and figure distinguish a training protein sharing a CORUM complex, no such training protein, and no CORUM match. `outer_validation.tsv` records `corum_complex_ids` separately from the block label. Main deployment settings come from individual validation.

In `grouped/`, each model excludes unassigned seeds and keeps overlapping complexes connected through mapped panel proteins together during inner and outer splitting. The full candidate background remains available. Confidence bands resample whole blocks. A block may span several complexes. The stratified figure separates blocks with one panel protein from blocks with several. Check `grouped_status.tsv` for eligible counts and insufficient blocks. Different model coverage can yield different folds. Curated evidence can overlap with GO and hu.MAP. Holding out complexes does not establish generalisation to unseen pathways.

Run a fresh optimisation in a new output directory when changing membership sources. Cached plotting preserves the original folds and partner classifications. See `optimisation_figure_guide.md` for each plot's purpose.

The RWR search tables include `mean_iterations` over converged inner fits. Compare eligible rows with the same remaining settings when assessing computational cost. Selection still maximises partial AUC with grid order breaking ties.

Use one or both generation flags with bare `--optimise` to supply model-specific training lists. Add `--input` and `--ped` to generate reports using the selected settings in the same run. Otherwise use `--params tuning/optimised_params.toml` when generating scores later. The exported file includes resolved reference paths. Update those paths if moving to another environment.

Both models default to `proband_scaling = true`. Both search grids include `proband_scaling = [true, false]` on identical folds. With scaling, GO terms receive summed proband counts and RWR restart probabilities are proportional to counts. Without scaling each mapped accession contributes one vote after combining aliases. Evaluation gives each held-out accession equal weight in both cases. This removes the effect of unequal counts but complexes with more distinct seed proteins can still contribute more weight.

Use a two-column input with varying counts to compare the modes. With a one-column list they coincide and the default grid favours scaling on an exact tie between otherwise identical trials. Inspect `proband_scaling` in `parameter_search.tsv` and `inner_searches.tsv` for each design. The selected mode is saved separately for each model in `optimised_params.toml`.

Edit the arrays under `[optimisation.humap]` or `[optimisation.go]` to change the grid. A one-element array fixes that parameter. The hu.MAP search evaluates restart probability, interaction threshold, degree exponent, iteration limit and convergence tolerance. Any trial that fails to converge on an inner fold is excluded. The selected trial must also converge on refit. Iteration limits and tolerances control numerical accuracy, so inspect convergence before interpreting small ranking differences.

For each GO aspect the raw score is

$$S(g) = \frac{\sum_{t \in T_g} C_t / f_t^{\beta}}{|T_g|^{\gamma}}.$$

Here C is the summed training weight for the term, f is its background frequency, β is `frequency_exponent` and γ is `annotation_exponent`. Empty aspects score zero. The model takes the weighted mean of the three percentile ranks using `aspect_weights` in molecular function, biological process and cellular component order. The search includes individual aspects, pairs and unequal combinations. Exponents of one and equal weights recover the original equations below.

Each model partitions distinct matched accessions independently, with five outer and five inner folds by default. The fold count is reduced to the number available. At least three accessions and two training accessions per outer fold are required. All trials use identical inner splits within each outer fold. Inner folds select the highest normalised partial area under the recovery curve over the top 10% of candidates by default. This rewards early recovery, gives each accession equal weight and integrates linearly through tied ranks. The expected value for a random ranking at this limit is 0.05. Exact ties favour the first trial in grid order.

Each outer fold evaluates the selected settings on its untouched accessions. A separate search across the entire training list selects settings for future use. Read `optimisation_summary.tsv` and each model's `outer_validation.tsv` for estimated performance. The model directories also contain `inner_searches.tsv`, the final `parameter_search.tsv` and `unmatched.tsv`. Ordinary leave-one-out plots generated after tuning use the final settings and can be optimistic. Compare coverage and background sizes before comparing models. Small panels can give unstable estimates.

### Interpreting network specificity

The diffusion score measures proximity to the supplied seeds. Degree normalisation adjusts individual edges and restart limits propagation distance. Neither measures how often a given protein would rank highly for unrelated seed lists. A separate specificity experiment could rerun diffusion on random lists matched by seed count, degree and weight distribution. For each candidate, omit draws where it was a seed and compare its observed score to its own background distribution. A high rank under many unrelated lists suggests broad network influence. This alone cannot establish experimental contamination. VASE UI does not apply this additional adjustment or remove ribosomal genes.

## GO similarity metric
### Definition
The GO similarity metric is designed to identify novel disease genes in related pathways for disorders where multiple genes are causative. The GO similarity metric is defined as follows

**Equation 1: GO Enrichment Score**
$$\large S(g) = \frac{\sum_{i \in GO\_terms} W_i}{N_{GO}}$$
*Formula to calculate GO enrichment score $S(g)$. One scores is calculated per gene per ontology. $W_i$ is the weight for GO term $i$. $N_{GO}$ is the number of GO annotations associated with gene $g$.*



**Equation 2: Weight Calculation for GO Term**
$$\large W_{GO\_term} = \frac{Scaled\ Count(GO\_term)}{Background\ Freq(GO\_term)}$$
*Formula to calculate the weights for GO term i. The scaled count equals the number of probands where the causative gene has GO term i. The background frequency is the frequency of that term across all genes annotated in GO. Scaled Count equals the number of probands where the causative gene has that GO term. Background frequency is calculated from the reference population.*


### Using GO scores

If you already have a GO similarity TSV, supply it with `--go_scores` or `--make_go_enrichments`.

    python run_vase_ui.py --input cohort.xlsx --ped cohort.ped \
        --output results --go_scores go_scores.tsv

To generate weighted scores, prepare `gene_counts.tsv` with a gene symbol and the number of probands for whom that gene is causative on each line. Separate the fields with a tab and omit the header. The first four rows of the [example file](test_data/genes.tsv) show the format.

```
ATP1A1	45
DDX11	22
TTN	12
OBSCN	1
```

The Docker image includes the human GO annotations and ontology. For local Python runs, download these files into `data/` before generating scores.

    wget -P data https://current.geneontology.org/annotations/goa_human.gaf.gz
    wget -P data https://purl.obolibrary.org/obo/go.json

Use `--make_go_enrichments` to save `go_enrichment_scores.tsv` in the output directory. All input workbooks in the same run use this file. You can reuse it in later runs with `--go_scores`.

    python run_vase_ui.py --input cohort.xlsx --ped cohort.ped \
        --output results --make_go_enrichments gene_counts.tsv

To generate only the scores, run the standalone script. Its `--output` argument names the TSV file.

    python make_go_enrichments.py --input gene_counts.tsv --output go_scores.tsv

### GO scores and leave-one-gene-out validation

By default the workbook and HTML average the three normalised aspect scores, including recorded zeroes. For example, 0, 0.6 and 0.9 give 0.5. Previously the workbook returned 0 whenever any component was zero. Missing accessions or missing components leave the mean unavailable. HTML rounds to two decimal places. Generated aspect scores use the minimum rank in tied groups divided by the number of background accessions, so a raw zero can have a small positive percentile.

Both generation commands also write `<scores-stem>_terms.tsv` and `<scores-stem>_validation.tsv`. Keep these files together with the corresponding scores when using `--go_scores`. The term table sums the selected training weights once per distinct term per accession. The GAF reader retains the first non-comment record and excludes negated (`NOT`) relationships. Regenerate scores to apply these corrections to earlier analyses.

Each validation fold removes a training gene's entire UniProt accession, including duplicate rows and aliases. VASE UI recomputes term weights, background scores and aspect percentiles using the remaining training genes. It ranks the held-out accession by mean GO score against the background after excluding remaining training accessions. The output records the candidate count, best and worst positions within a tie, midpoint rank as a percentage from the top, number of annotations and status. Genes without annotations and folds with no remaining training genes are reported separately and excluded from the curve.

With `--plots all`, the GO figures show the top ten training terms by summed training weight, the fifteen highest mean scores among locally mapped report genes, the best fifteen held-out ranks, and recovery across all evaluated folds. The curve compares recovery with random ranking and reports the top 1%, 5% and 10%. Ties receive fractional credit. The training list and term contributions cannot be reconstructed from a scores-only TSV, so in that case only the report-gene ranking is available.

This checks retrieval of previously associated genes within the supplied annotations. To test generalisation further, evaluate a separate set of subsequently published genes and compare recovery with random sets matched on annotation count. Keep the GO and annotation releases fixed across comparisons.

## Package architecture

`run_vase_ui.py` is the entry point for report generation in Python and via the container's `vase_ui` command. Python callers can import helpers directly from the modules below.

| Task | Modules under `vase_ui/` |
| --- | --- |
| Validate flags, pair workbooks and PEDs, choose output prefixes | `cli.py` |
| Load workbooks, pedigrees, panels, family IDs and GO scores, then check ALT assignments and group transcripts | `loader.py`, `transcripts.py` |
| Keep the run options and each workbook's data together | `models.py` |
| Record methods, settings, file checksums and aggregate analysis counts | `methods.py` |
| Parse VCF sample fields and derive allele depths, carrier status and zygosity | `genotypes.py` |
| Prepare HGVS, gnomAD IDs, SpliceAI values and numeric predictor scores | `annotations.py`, `predictors.py` |
| Calculate gene and cohort statistics and compare reports | `gene_statistics.py`, `cohort_statistics.py`, `intersections.py` |
| Validate and apply the default or custom candidate gene rules | `gene_hit_rules.py` |
| Score HPO profiles and evaluate HPO and GO similarity | `hpo_similarity.py`, `phenotypes.py`, `phenotype_validation.py`, `go_validation.py` |
| Load reference annotations, chromosome data and GenCC submissions | `reference_data.py`, `gencc.py` |
| Format cells, assemble tables, render templates and split HTML pages | `reports/formatting.py`, `tables.py`, `tooltips.py`, `html.py`, `splitting.py` |
| Configure and export figures, draw the ideogram and generate the other plots | `plots/common.py`, `ideogram.py`, `quality_control.py`, `pathogenicity.py`, `variant_characteristics.py`, `cohort.py` |
| Draw discovery figures, add captions and assemble multi-panel layouts | `plots/discovery.py`, `plots/presentation.py` |
| Draw the script overview and detailed workflow | `plots/workflow.py` |

### From workbook to report

1. Each input becomes a `VaseReport` with its own pedigree, probands, family sheets and output prefix. The reports in one invocation share a `ReportOptions` instance containing the requested panel, family IDs and GO scores.
2. Plots use the worksheets before transcript grouping. Only `--panel-filter` restricts them to panel genes. With `--no-reports`, processing ends here. With `--plots none`, Matplotlib stays unloaded unless you request the workflow PDF.
3. Reports group family rows by site, gene ID and gene symbol. Each group combines its distinct ClinVar significance and inheritance labels. The other fields come from one representative transcript. Predictor means use all retained annotations before display grouping.
4. For multiple workbooks, intersections compare distinct sites per gene. The family HTML, per-gene workbook, cohort TSV and per-gene HTML use each workbook's own pedigree. The HTML templates are `data/template_multisample.html` and `data/per_gene_view_template.html`.

**Transcripts and ALT selection.** One VCF record can contain multiple VEP consequences in CSQ. VASE's reporter writes separate rows for matching features and segregating alleles. A site can therefore appear under two overlapping genes in an XLSX file. Both HTML views keep one row per family, gene and site. Each gene retains its own evidence in the workbook. The cohort site total counts the site once across genes. VASE UI works on those expanded rows. It cannot recover annotations excluded during VASE export. It checks the one-based VASE `ALLELE`, VEP `ALLELE_NUM` or sequence-valued `Allele` against affected GT indices before plotting, scoring or grouping. Clear conflicts are removed. Original ALT order and indices are preserved for AD and GT. When annotation or genotype data cannot resolve the allele, the row is retained.

For display within a gene and site, a nonempty `MANE_SELECT` accession takes priority, then a VEP `CANONICAL=YES` designation, then worksheet order for ties or missing designations. MANE Select is a jointly agreed RefSeq and Ensembl reference transcript. VEP's canonical transcript designation is separate. To retain the relevant fields, request `--mane --canonical --allele_number` in VEP and keep the matching features in the VASE export. Check the MANE ID, Gencode Transcript ID and CANONICAL columns in the HTML gene and protein table. If neither designation is present, the first row is a display fallback and has no implied canonical status. Transcript choice for display does not establish which transcript is disease relevant.

**Multiallelic recurrence.** For `REF=A` and `ALT=C,G`, a `0/1` carrier has C and a `0/2` carrier has G. Those two calls alone contribute zero recurrent alleles. If a second family carries `0/2` with `ALT=G,C` at the same chromosome, position and REF, C recurs once. A split record with `ALT=C` also matches C. The workbook, gene HTML and cohort TSV use the same allele criterion. Siblings alone cannot establish recurrence. Two different ALT alleles can each recur at a single site. This comparison does not left-align indels or reconcile chromosome aliases. The site totals and between-workbook `n_isec_` columns continue to use the complete ordered ALT field. The compound heterozygote calculation uses distinct chromosome and position pairs to avoid counting two alleles at a single locus.

**Genotype eligibility.** Family, individual and parental identifiers are read as text. PED IDs should be unique per individual in each workbook and zero-padded worksheet headers should be stored as text. Sample discovery uses PED identifiers. GT, AD, DP and GQ are read by FORMAT position, including GT-only, haploid, phased and non-leading GT. Previously, the HTML, de novo and TSV paths recognised only a subset of slash-separated GT-first strings. Workbook and cohort discovery counts now require complete alternate calls. De novo patterns require two distinct parents with complete reference calls. Partial genotypes remain visible and can contribute to depth plots when a called ALT and usable DP are present.

**Missing frequencies and zeroes.** The HTML core and population-frequency tables still replace blank frequency strings with 0.0 for display. A displayed zero may therefore mean that no annotation was supplied. Check the source workbook before interpreting absence in a population. The frequency plots include missing values in the zero bar without changing annotation completeness. The per-gene workbook now fills absent subset counts with zero while leaving unavailable GO and phenotype means blank.

The two bundled UniProt files with `.json` names contain Python literals. Loading the larger file for the first report can use several GiB of memory. The loader caches it for subsequent workbooks in the same process. For reproducible GO scores, retain the GO annotation and ontology versions used to produce the TSV.

### Running the tests

From the repository root, run the suite with the project dependencies installed.

    python -m unittest discover -s tests -v

The tests cover paired inputs, repeated invocations, genotype edge cases, offline GO fixtures, report splitting, plotting and the command line. The example files in `test_data/` are suitable for a local end-to-end run using the quickstart above.


### Identifier aliases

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

</details>
