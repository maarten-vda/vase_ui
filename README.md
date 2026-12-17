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
| `n_de_novo_variants` | Distinct variant sites carried by a proband with fully called reference genotypes for both parents on the family sheet. |
| `n_de_novo_calls` | Distinct proband and site pairs meeting the same de novo criteria. A site found de novo in two probands contributes two calls. |
| `n_clinvar_pathogenic` | Distinct sites with at least one ClinVar label of pathogenic, likely pathogenic or pathogenic/likely pathogenic. A site counts once per gene across transcripts and families. |

Sites are identified by chromosome, position, REF and the complete ALT field. When you select families with `--undiagnosed`, the adjacent `_undiagnosed` columns give the counts for those families.

### Choosing plots and reports

| Options | Outputs per input |
| --- | --- |
| `--plots none` | Reports only |
| `--plots basic` (default) | Reports, genome density and read depth |
| `--plots all` | Reports and the full figure collection |
| `--no-reports` | Genome density and read depth only |
| `--plots all --no-reports` | Full figure collection only |

The CLI rejects `--no-reports --plots none`. Both the workbook and PED are required in all modes. Plotting uses the original workbook after optional panel filtering, including rows without gene annotations. Plots-only mode skips GO processing and report generation.

To create just the full collection, run

    python run_vase_ui.py --input cohort.xlsx --ped cohort.ped --output results --plots all --no-reports

Basic mode writes figures beside the reports. Full mode places all available figures in `results/cohort_plots/`, with one PDF, editable SVG and 600 dpi PNG per figure and a combined `cohort_visualisations.pdf`. Plots that lack usable data are omitted.

| Folder | Figures |
| --- | --- |
| `quality_control` | Carrier read depth, genotype quality, REF/ALT allele balance, depth versus balance, variant QUAL |
| `variant_characteristics` | Genome density, variant type, transitions and transversions, signed indel length, zygosity, consequence, impact, VASE inheritance model and ClinVar significance |
| `pathogenicity` | Available CADD PHRED, AlphaMissense, REVEL, SpliceAI, ESM1b, VARITY-R, SIFT, PolyPhen, LOEUF and pLI distributions and Spearman correlations |
| `population_frequency` | gnomAD exome and genome frequency distributions on log scales with zero and missing counts shown separately |
| `cohort_statistics` | Variants per proband, recurrence, top genes by distinct carrier count, inheritance by ranked proband and annotation completeness |

Allele balance uses called ALT depth divided by REF plus called ALT depth for REF/ALT heterozygotes with usable AD. Proband ranks hide sample IDs. Each carrier call contributes once to the stacked plot, with overlapping VASE models grouped together. VASE models describe the search criteria and do not establish inheritance.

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

### General usage

    python run_vase_ui.py --input VASE_REPORT[,VASE_REPORT...] --ped PED[,PED...]
        [--output OUTPUT_DIR] [--plots {none,basic,all}] [--no-reports]
        [--panel PATH [--panel-filter]] [--undiagnosed UNDIAGNOSED_IDS]
        [--go_scores GO_TSV | --make_go_enrichments INPUT_TSV]

For multiple reports, list the workbook and PED paths in matching order. Each workbook uses its own pedigree.

    python run_vase_ui.py --input file1.xlsx,file2.xlsx,file3.xlsx \
        --ped file1.ped,file2.ped,file3.ped --output results

`--output` names a directory that VASE UI creates if needed. Without `--output`, files are written to the current working directory. Each workbook needs a distinct filename stem because the stem forms the prefix for its outputs. Each per-gene spreadsheet contains an `n_isec_<filename>` column for every other input file. The value is the number of unique variants in that gene shared with that file.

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

### Required Arguments

		--input VASE_REPORT[,...]	Comma-separated paths to input VASE Excel reports

		--ped PED[,...]			Comma-separated PED paths in the same order as --input

### Optional Arguments

		--plots {none,basic,all}	Select figure collection (default basic).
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

## Package architecture

`run_vase_ui.py` is the entry point for report generation in Python and via the container's `vase_ui` command. Python callers can import helpers directly from the modules below.

| Task | Modules under `vase_ui/` |
| --- | --- |
| Validate flags, pair workbooks and PEDs, choose output prefixes | `cli.py` |
| Load workbooks, pedigrees, panels, family IDs and GO scores, then group transcript rows | `loader.py` |
| Keep the run options and each workbook's data together | `models.py` |
| Parse VCF sample fields and derive allele depths, carrier status and zygosity | `genotypes.py` |
| Prepare HGVS, gnomAD IDs, SpliceAI values and other annotations | `annotations.py` |
| Calculate gene and cohort statistics and compare reports | `gene_statistics.py`, `cohort_statistics.py`, `intersections.py` |
| Load and cache reference annotations and chromosome data | `reference_data.py` |
| Format cells, assemble tables, render templates and split HTML pages | `reports/formatting.py`, `tables.py`, `tooltips.py`, `html.py`, `splitting.py` |
| Configure and export figures, draw the ideogram and generate the other plots | `plots/common.py`, `ideogram.py`, `quality_control.py`, `pathogenicity.py`, `variant_characteristics.py`, `cohort.py` |

### From workbook to report

1. Each input becomes a `VaseReport` with its own pedigree, probands, family sheets and output prefix. The reports in one invocation share a `ReportOptions` instance containing the requested panel, family IDs and GO scores.
2. Plots use the worksheets before transcript grouping. Only `--panel-filter` restricts them to panel genes. With `--no-reports`, processing ends here. With `--plots none`, Matplotlib stays unloaded.
3. For reports, each family sheet is grouped by chromosome, position, REF and the complete ALT field. Inheritance models and ClinVar significance annotations are combined across transcripts. Other columns retain the first transcript's value. The annotation step keeps the original recognised sample strings alongside parsed calls.
4. For multiple workbooks, intersections compare distinct sites per gene. The family HTML, per-gene workbook, cohort TSV and per-gene HTML use each workbook's own pedigree. The HTML templates are `data/template_multisample.html` and `data/per_gene_view_template.html`.

The shared parser reads GT, AD, DP and GQ by FORMAT position. The outputs retain their historical counting rules. For example, the depth plot can include a phased ALT call with a usable DP. The report sample columns are discovered from GT-first, slash-separated calls. The workbook's heterozygote count uses literal `0/1`, while the cohort TSV counts distinct sites with eligible heterozygous calls. Keep these units in mind when comparing results.

The two bundled UniProt files with `.json` names contain Python literals. Loading the larger file for the first report can use several GiB of memory. The loader caches it for subsequent workbooks in the same process. For reproducible GO scores, retain the GO annotation and ontology versions used to produce the TSV.

### Running the tests

From the repository root, run the suite with the project dependencies installed.

    python -m unittest discover -s tests -v

The tests cover paired inputs, repeated invocations, genotype edge cases, offline GO fixtures, report splitting, plotting and the command line. The example files in `test_data/` are suitable for a local end-to-end run using the quickstart above.

___
### Author
Written by Maarten van den Ancker at the University of Edinburgh. 

LLM Usage Disclosure: Coding tasks were assisted by the Language Models GPT 4o, GPT 6 Luna, Claude Sonnet 4.5, and GitHub copilot. All LLM outputs were verified by the author and used in accordance with the [University of Edinburgh Generative AI policy](https://information-services.ed.ac.uk/computing/communication-and-collaboration/elm/generative-ai-guidance-for-students/using-generative).
