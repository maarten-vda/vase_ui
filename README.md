# UI for VASE
___
## Introduction
VASE UI is used to convert Excel variant reports produced by [VASE](https://github.com/david-a-parry/vase) to HTML reports for ease of clinical interpretation. By default, each input produces the following reports and figures.
1. Per-family report: Variants in the input VASE report organised by family ID, which is the same structure as the VASE excel reports. 
2. Per-gene report: Variants in the input VASE report organised by gene. This allows quick searching of variants in a gene of interest across a cohort. 
3. The per-gene workbook `<input-stem>_per_gene.xlsx` lists variant counts for each gene, including recurrent, de novo and ClinVar pathogenic variants.
4. Cohort statistics: `<input-stem>_stats.tsv` with proband and family structure counts, total and de novo variant counts, variant counts by zygosity, recurrent variant counts, and compound heterozygous probands. De novo counts include variants carried by a proband whose two parents are present in the corresponding family sheet and have reference genotypes. Family structures count parents only when their samples are columns in the corresponding family sheet. Scaled variant counts count each variant once per proband; recurrent variant counts include only variants found in more than one proband.
5. Genome-wide density figure in PDF, SVG and PNG for reports with valid variant coordinates.
6. Read depth histogram in PDF, SVG and 600 dpi PNG when carrier depths are available.

### Reading the per-gene workbook

| Column | Meaning |
| --- | --- |
| `in_panel` | When you supply `--panel PATH`, TRUE means the gene symbol appears in the file. |
| `total_n_variants` | Family worksheet observations after transcript grouping. A site reported in three families contributes three. |
| `n_unique_variants` | Distinct reported sites for the gene, regardless of the number of families. |
| `n_families` | Family sheets with at least one affected carrier with a complete alternate genotype. Siblings on the same sheet count once. |
| `n_unique_alleles` | Distinct chromosome, position, REF and individual ALT combinations actually carried by affected individuals. A complete `1/2` at a two-ALT site contributes two alleles and one site. |
| `n_het_probands`, `n_hom_probands` | Heterozygous or homozygous alternate calls, once per affected individual and site. These include `0/2`, `2/0`, `1/2`, `2/2` and phased equivalents. |
| `n_comp_het_probands` | Affected individuals with heterozygous calls at two or more distinct chromosome and position pairs in this gene. Two `0/1` calls at different positions qualify. Splitting alternate alleles at one position cannot qualify. Each individual counts once. The count makes no inference about phase. |
| `n_de_novo_variants` | Distinct variant sites carried by a proband with fully called reference genotypes for both parents on the family sheet. |
| `n_de_novo_calls` | Distinct proband and site pairs meeting the same de novo criteria. A site found de novo in two probands contributes two calls. |
| `n_clinvar_pathogenic` | Distinct sites with at least one ClinVar label of pathogenic, likely pathogenic or pathogenic/likely pathogenic. A site counts once per gene across transcripts and families. |

Sites are identified by chromosome, position, REF and the complete ALT field. When you select families with `--undiagnosed`, the adjacent `_undiagnosed` columns give the counts for those families.

### Candidate genes

Every `_per_gene.xlsx` includes a second sheet named `Candidate_genes`. The first sheet retains all genes in the report. VASE UI automatically loads [data/default_candidate_genes.rules](data/default_candidate_genes.rules) from the installation directory. These defaults use all families after any panel filtering, even when `--undiagnosed` is provided. They exclude OBSCN, PLEC, NEB, SYNE1, MACF1 and TTN. All other genes appear once if they meet any of the following rules.

| Recurrent sites | Compound heterozygotes + homozygous calls | Additional condition |
| --- | --- | --- |
| ≥ 2 | ≥ 3 | None |
| ≥ 1 | Any | Mean GO > 0.95 |
| ≥ 1 | ≥ 5 | Mean GO > 0.8 |
| Any | > 5 | Mean AlphaMissense > 0.9 or mean ESM1b < −15 |
| Any | Any | > 8 distinct de novo sites |
| Any | Any | > 3 hemizygotes |
| ≥ 1 | Any | ≥ 3 distinct de novo sites |

`n_alts` counts distinct carried ALT alleles. `n_de_novos` counts distinct de novo sites. The combined threshold adds `n_comp_hets` (probands) to `n_homs` (proband–site calls). `mean_HPO_overlap` is the mean pairwise Jaccard similarity. Unavailable GO or HPO means are blank.

For the predictor rule, each distinct site contributes once per gene across all families. VASE UI takes the highest AlphaMissense and lowest ESM1b score across transcript annotations at each site, then averages available sites separately for each predictor. Missing scores cannot satisfy a threshold. These two scores are used only for selection.

#### Custom gene hit rules

Copy the default file to keep its exclusions, edit the copy, then pass it with `--gene-hit-rules`. A custom file **replaces all default rules and exclusions** for every input workbook in that run. It affects only the rows on `Candidate_genes`.

    cp data/default_candidate_genes.rules my_genes.rules
    python run_vase_ui.py --input cohort.xlsx --ped cohort.ped \
        --output results --gene-hit-rules my_genes.rules

Write one expression per line in a UTF-8 text file. A gene qualifies if any inclusion line matches. Lines starting with `EXCLUDE` override all inclusion lines, regardless of order. Blank lines and comments starting with `#` are ignored. For example, the following file selects genes based on recessive calls and GO scores, or on the proportion of families that are undiagnosed.

```text
# Recessive calls with a high mean GO score
(n_comp_hets + n_homs > 5) AND (mean_go_enrichment > 0.8)

# Requires --undiagnosed for the subset count
(n_families >= 5) AND (n_families_undiagnosed / n_families > 0.8)

EXCLUDE Gene IN ("OBSCN", "PLEC", "NEB", "SYNE1", "MACF1", "TTN")
```

- Use column names from the summary or candidate sheet, including `mean_HPO_overlap`, plus `mean_AlphaMissense` and `mean_ESM1b`. Match the header's capitalisation. Use backticks around peer workbook headers such as `` `n_isec_other.xlsx` ``.
- Combine conditions with `AND`, `OR`, `NOT` and parentheses. Arithmetic supports `+`, `-`, `*` and `/`. Comparisons support `==`, `!=`, `<`, `<=`, `>`, `>=`, `IN` and `NOT IN`. Quote gene symbols. Gene matching ignores case and surrounding whitespace.
- Missing optional columns, missing numeric scores and division by zero give an unknown value. Comparisons against these values cannot qualify a gene on their own. Use `IS NULL` or `IS NOT NULL` to check availability explicitly. Recorded zeros are numeric values.
- VASE UI checks syntax and column names before opening the input workbooks. The file must contain at least one inclusion rule.

### Comparing phenotypes offline

Supply a tab-separated file with a header and one HPO term per row. Match `participant_id` to the individual ID in the PED, including any leading zeroes.

```tsv
participant_id	hpo_id
001	HP:0001250
001	HP:0000252
002	HP:0000252
002	HP:0001263
```

    python run_vase_ui.py --input cohort.xlsx --ped cohort.ped --output results \
        --phenotype-similarity "$PHENOTYPES_TSV" --offline

For each gene, VASE UI compares every unordered pair of affected carriers with profiles, including siblings. Jaccard similarity divides the number of shared exact HPO IDs by the number of distinct IDs in either profile. The example pair shares one of three terms and scores 1/3. Duplicate annotations do not increase the score. The computation uses only the TSV and needs no ontology or internet connection. The optional `--offline` flag also disables the pre-existing UniProt fallback for unmapped genes during report and GO generation.

The summary gives `n_phenotype_pairs` and `mean_phenotype_similarity`, with corresponding columns for selected undiagnosed families. Fewer than two profiled carriers leave the mean blank. A measured zero means the compared profiles had no shared terms. The `Phenotype_pairs` worksheet contains individual pair scores and participant IDs. Large outputs continue on numbered worksheets.

### Choosing plots and reports

| Options | Outputs per input |
| --- | --- |
| `--plots none` | Reports only |
| `--plots basic` (default) | Reports, genome density and read depth |
| `--plots all` | Reports and the full figure collection |
| `--no-reports` | Genome density and read depth only |
| `--plots all --no-reports` | Full figure collection only |

All data analyses require a workbook and PED. Plots use the original workbook after optional panel filtering. Full plots can use GO scores and undiagnosed family IDs even with `--no-reports`. Basic plots alone skip these inputs.

To create just the full collection, run

    python run_vase_ui.py --input cohort.xlsx --ped cohort.ped --output results --plots all --no-reports

Basic mode writes figures beside the reports. Full mode places all available figures in `results/cohort_plots/`, with one PDF, editable SVG and 600 dpi PNG per figure and a combined `cohort_visualisations.pdf`. Each figure has a `_legend.txt` file. The combined PDF includes a numbered legend beneath each plot. Plots that lack usable data are omitted.

| Folder | Figures |
| --- | --- |
| `quality_control` | Carrier read depth, genotype quality, REF/ALT allele balance, depth versus balance, variant QUAL |
| `variant_characteristics` | Genome density, variant type, transitions and transversions, signed indel length, zygosity, consequence, impact, VASE inheritance model and ClinVar significance |
| `pathogenicity` | Available CADD PHRED, AlphaMissense, REVEL, SpliceAI, ESM1b, VARITY-R, SIFT, PolyPhen, LOEUF and pLI distributions and Spearman correlations |
| `population_frequency` | gnomAD exome and genome frequency distributions on log scales with zero and missing counts shown separately |
| `cohort_statistics` | Variants per proband, recurrence, top genes by distinct carrier count, inheritance by ranked proband and annotation completeness |
| `gene_discovery` | Family recurrence against distinct sites, candidate filtering, highest GO means and, when available, training terms, held-out ranks and validation curve |
| `multi_panel` | In publication and thesis styles, combined figures for groups with at least two available plots |

Use `--figure-style standard` for the default layout, `publication` for 85 mm compact and 180 mm wide figures, or `thesis` for 165 mm figures. Both print styles assemble lettered multi-panel figures with `--plots all`. The individual exports remain available.

    python run_vase_ui.py --input cohort.xlsx --ped cohort.ped --output results \
        --plots all --figure-style thesis --undiagnosed families.txt

The gene recurrence scatter plot counts families with affected carriers on the horizontal axis and distinct reported sites on the vertical axis. Larger circles represent coincident genes. The flowchart counts distinct gene symbols after each applicable step, including optional panel filtering and undiagnosed family selection. The final group has affected carriers in at least two families. This descriptive subset does not change the workbook or impose an additional frequency filter.

Allele balance uses called ALT depth divided by REF plus called ALT depth for REF/ALT heterozygotes with usable AD. Proband ranks hide sample IDs. Each carrier call contributes once to the stacked plot, with overlapping VASE models grouped together. VASE models describe the search criteria and do not establish inheritance.

The balance histogram and the depth–balance plot mark equal REF and ALT contributions at 0.5. The SNV substitution figure gives the transition/transversion ratio, which is undefined when no transversions are present. The gnomAD plots separate recorded zeros in a hatched bar alongside the log-scale distribution of positive frequencies. Missing values are counted separately.

The variant quality (QUAL) histogram spans 0–10,000 in bins of 5. Scores above 10,000 enter the final bin and the subtitle reports how many were capped. The median uses the original scores. The recurrence plot uses a logarithmic scale for the number of variants on the vertical axis.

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

Run the examples from the repository root. If you need a local copy, clone the repository first.

    git clone https://github.com/maarten-vda/vase_ui.git
    cd vase_ui

Use an existing Python 3.10 environment or create one with Conda.

    conda create --name vase_ui python=3.10.11 pip
    conda activate vase_ui

Install the same dependency versions as the Dockerfile and run the supplied example.

    python -m pip install numpy==2.2.6 pandas==2.2.3 requests==2.32.3 \
        scipy==1.15.1 openpyxl==3.1.5 matplotlib==3.10.0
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
        [--phenotype-similarity PHENOTYPES_TSV] [--gene-hit-rules PATH]
        [--figure-style {standard,publication,thesis}]
        [--go_scores GO_TSV | --make_go_enrichments INPUT_TSV]

For multiple reports, list the workbook and PED paths in matching order. Each workbook uses its own pedigree.

    python run_vase_ui.py --input file1.xlsx,file2.xlsx,file3.xlsx \
        --ped file1.ped,file2.ped,file3.ped --output results

`--output` names a directory that VASE UI creates if needed. Without `--output`, files are written to the current working directory. Each workbook needs a distinct filename stem because the stem forms the prefix for its outputs. Only the per-gene spreadsheets compare input files. For each peer workbook, `shared_gene_<filename>` is TRUE when the gene also appears there, and `n_isec_<filename>` counts identical sites in that gene. A shared gene can have zero identical sites.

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

With an Apptainer image named `vase_ui.sif`, invoke `vase_ui` explicitly after the image path.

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
		--phenotype-similarity PHENOTYPES_TSV	Add exact-term HPO comparisons to the workbook.
		--gene-hit-rules PATH		Replace the default rules and exclusions for Candidate_genes.
		--offline	Disable UniProt web lookups for unmapped symbols.
		--plot-programmatic-workflow	Write the workflow PDF and script overview once per run.
		--no-reports			Skip HTML, Excel and TSV reports.

		--output OUTPUT_DIR		Directory for output files (created if needed;
						defaults to the current working directory)

		--panel PATH			Add in_panel to the per-gene workbook using a file
						of gene symbols, one per line.

		--panel-filter			Restrict reports and plots to the genes in --panel PATH.

		--go_scores GO_TSV		Path to an existing Gene Ontology similarity scores TSV.

		--make_go_enrichments INPUT_TSV	Generate Gene Ontology similarity scores from a TSV
						of causative genes and proband counts. Requires the GOA
						and GO files described below. Mutually exclusive with --go_scores.

		--undiagnosed UNDIAGNOSED_IDS	Path to TXT file of family IDs with undiagnosed 
						probands. This enables highlighting in reports 
						which variants are in undiagnosed probands and 
						identification of recurrent variants in 
						undiagnosed families.



___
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

If you already have a GO similarity TSV, supply it with `--go_scores`.

    python run_vase_ui.py --input cohort.xlsx --ped cohort.ped \
        --output results --go_scores go_scores.tsv

To generate scores, prepare `gene_counts.tsv` with a gene symbol and the number of probands for whom that gene is causative on each line. Separate the fields with a tab and omit the header.

```
ATP1A	45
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

Both the workbook and HTML now average the three normalised aspect scores, including recorded zeroes. For example, 0, 0.6 and 0.9 give 0.5. Previously the workbook returned 0 whenever any component was zero. Missing accessions or missing components leave the mean unavailable. HTML rounds to two decimal places. Generated aspect scores use the minimum rank in tied groups divided by the number of background accessions, so a raw zero can have a small positive percentile.

Both generation commands also write `<scores-stem>_terms.tsv` and `<scores-stem>_validation.tsv`. Keep these files together with the corresponding scores when using `--go_scores`. The term table gives proband-weighted counts, with one contribution per input gene per distinct term. The GAF reader retains the first non-comment record and excludes negated (`NOT`) relationships. Regenerate scores to apply these corrections to earlier analyses.

Each validation fold removes a training gene's entire UniProt accession, including duplicate rows and aliases. VASE UI recomputes term weights, background scores and aspect percentiles using the remaining training genes. It ranks the held-out accession by mean GO score against the background after excluding remaining training accessions. The output records the candidate count, best and worst positions within a tie, midpoint rank as a percentage from the top, number of annotations and status. Genes without annotations and folds with no remaining training genes are reported separately and excluded from the curve.

With `--plots all`, the GO figures show the top ten training terms by proband count, the fifteen highest mean scores among locally mapped report genes, the best fifteen held-out ranks, and recovery across all evaluated folds. The curve compares recovery with random ranking and reports the top 1%, 5% and 10%. Ties receive fractional credit. The training list and term contributions cannot be reconstructed from a scores-only TSV, so in that case only the report-gene ranking is available.

This checks retrieval of previously associated genes within the supplied annotations. To test generalisation further, evaluate a separate set of subsequently published genes and compare recovery with random sets matched on annotation count. Keep the GO and annotation releases fixed across comparisons.

## Package architecture

`run_vase_ui.py` is the entry point for report generation in Python and via the container's `vase_ui` command. Python callers can import helpers directly from the modules below.

| Task | Modules under `vase_ui/` |
| --- | --- |
| Validate flags, pair workbooks and PEDs, choose output prefixes | `cli.py` |
| Load workbooks, pedigrees, panels, family IDs and GO scores, then group transcript rows | `loader.py` |
| Keep the run options and each workbook's data together | `models.py` |
| Parse VCF sample fields and derive allele depths, carrier status and zygosity | `genotypes.py` |
| Prepare HGVS, gnomAD IDs, SpliceAI values and numeric predictor scores | `annotations.py`, `predictors.py` |
| Calculate gene and cohort statistics and compare reports | `gene_statistics.py`, `cohort_statistics.py`, `intersections.py` |
| Validate and apply the default or custom candidate gene rules | `gene_hit_rules.py` |
| Compare exact HPO profiles and evaluate GO similarity | `phenotypes.py`, `go_validation.py` |
| Load and cache reference annotations and chromosome data | `reference_data.py` |
| Format cells, assemble tables, render templates and split HTML pages | `reports/formatting.py`, `tables.py`, `tooltips.py`, `html.py`, `splitting.py` |
| Configure and export figures, draw the ideogram and generate the other plots | `plots/common.py`, `ideogram.py`, `quality_control.py`, `pathogenicity.py`, `variant_characteristics.py`, `cohort.py` |
| Draw discovery figures, add captions and assemble multi-panel layouts | `plots/discovery.py`, `plots/presentation.py` |
| Draw the script overview and detailed workflow | `plots/workflow.py` |

### From workbook to report

1. Each input becomes a `VaseReport` with its own pedigree, probands, family sheets and output prefix. The reports in one invocation share a `ReportOptions` instance containing the requested panel, family IDs and GO scores.
2. Plots use the worksheets before transcript grouping. Only `--panel-filter` restricts them to panel genes. With `--no-reports`, processing ends here. With `--plots none`, Matplotlib stays unloaded unless you request the workflow PDF.
3. For reports, each family sheet is grouped by chromosome, position, REF and the complete ALT field. Inheritance models and ClinVar significance annotations are combined across transcripts. Other columns retain the first transcript's value. The annotation step keeps the original recognised sample strings alongside parsed calls.
4. For multiple workbooks, intersections compare distinct sites per gene. The family HTML, per-gene workbook, cohort TSV and per-gene HTML use each workbook's own pedigree. The HTML templates are `data/template_multisample.html` and `data/per_gene_view_template.html`.

The shared parser reads GT, AD, DP and GQ by FORMAT position. Workbook zygosity and phenotype counts use affected sample columns and complete genotypes. HTML sample discovery, de novo counts and cohort TSV calculations still rely on the raw calls recognised by the original GT-first, slash-separated pattern. A phased or non-leading GT can therefore contribute to the workbook zygosity counts without contributing to the TSV. The depth plot also accepts partial genotypes with a known ALT and usable DP.

**Transcript order matters.** For example, if two rows for a single site list transcript A with a synonymous consequence followed by transcript B with a missense consequence, the grouped report displays transcript A and its synonymous consequence. An empty first value can remain empty even when the second row has data. If the same site overlaps two genes, the second symbol can disappear from the grouped workbook and intersections. The merged ClinVar and inheritance labels may originate from either row. The plots use ungrouped rows, so they can represent both annotations.

**Missing frequencies and zeroes.** The HTML core and population-frequency tables still replace blank frequency strings with 0.0 for display. A displayed zero may therefore mean that no annotation was supplied. Check the source workbook before interpreting absence in a population. The frequency plots use the original worksheets and distinguish missing values from recorded zeros. The per-gene workbook now fills absent subset counts with zero while leaving unavailable GO and phenotype means blank.

The two bundled UniProt files with `.json` names contain Python literals. Loading the larger file for the first report can use several GiB of memory. The loader caches it for subsequent workbooks in the same process. For reproducible GO scores, retain the GO annotation and ontology versions used to produce the TSV.

### Running the tests

From the repository root, run the suite with the project dependencies installed.

    python -m unittest discover -s tests -v

The tests cover paired inputs, repeated invocations, genotype edge cases, offline GO fixtures, report splitting, plotting and the command line. The example files in `test_data/` are suitable for a local end-to-end run using the quickstart above.

___
### Author
Written by Maarten van den Ancker at the University of Edinburgh. 

LLM Usage Disclosure: Coding tasks were assisted by the Language Models GPT 4o, GPT 6 Luna, Claude Sonnet 4.5, and GitHub copilot. All LLM outputs were verified by the author and used in accordance with the [University of Edinburgh Generative AI policy](https://information-services.ed.ac.uk/computing/communication-and-collaboration/elm/generative-ai-guidance-for-students/using-generative).
