# UI for VASE
___
## Introduction
VASE UI is used to convert Excel variant reports produced by [VASE](https://github.com/david-a-parry/vase) to HTML reports for ease of clinical interpretation. By default, each input produces the following reports and figures.
1. Per-family report: Variants in the input VASE report organised by family ID, which is the same structure as the VASE excel reports. 
2. Per-gene report: Variants in the input VASE report organised by gene. This allows quick searching of variants in a gene of interest across a cohort. 
3. Per-gene statistics: Excel report on counts of variants in all covered genes. This allows quick searching of genes with recurrent variants, or known disease genes with relevant variants in undiagnosed probands.
4. Cohort statistics: `<input-stem>_stats.tsv` with proband and family structure counts, total and de novo variant counts, variant counts by zygosity, recurrent variant counts, and compound heterozygous probands. De novo counts include variants carried by a proband whose two parents are present in the corresponding family sheet and have reference genotypes. Family structures count parents only when their samples are columns in the corresponding family sheet. Scaled variant counts count each variant once per proband; recurrent variant counts include only variants found in more than one proband.
5. Genome-wide density figure in PDF, SVG and PNG for reports with valid variant coordinates.
6. Read depth histogram in PDF, SVG and 600 dpi PNG when carrier depths are available.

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

    python process_multisample_sheet.py --input cohort.xlsx --ped cohort.ped --output results --plots all --no-reports

Basic mode writes figures beside the reports. Full mode places all available figures in `results/cohort_plots/`, with one PDF, editable SVG and 600 dpi PNG per figure and a combined `cohort_visualisations.pdf`. Plots that lack usable data are omitted.

| Folder | Figures |
| --- | --- |
| `quality_control` | Carrier read depth, genotype quality, REF/ALT allele balance, depth versus balance, variant QUAL |
| `variant_characteristics` | Genome density, variant type, transitions and transversions, signed indel length, zygosity, consequence, impact, VASE inheritance model and ClinVar significance |
| `pathogenicity` | Available CADD PHRED, AlphaMissense, REVEL, SpliceAI, ESM1b, VARITY-R, SIFT, PolyPhen, LOEUF and pLI distributions and Spearman correlations |
| `population_frequency` | gnomAD exome and genome frequency distributions on log scales with zero and missing counts shown separately |
| `cohort_statistics` | Variants per proband, recurrence, top genes by distinct carrier count, inheritance by ranked proband and annotation completeness |

Allele balance uses called ALT depth divided by REF plus called ALT depth for REF/ALT heterozygotes with usable AD. Proband ranks hide sample IDs. Each carrier call contributes once to the stacked plot, with overlapping VASE models grouped together. VASE models describe the search criteria and do not establish inheritance.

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
## Usage/Options
VASE UI has only been tested in a singular conda environment running the following. A YAML file is supplied to create a conda environment with the required dependencies with `conda env create -f environment.yml`
- python 3.10.11
- numpy 2.2.6
- pandas 2.2.3
- requests 2.32.3
- scipy 1.15.3
- openpyxl 3.1.5
- matplotlib 3.10.0

### Quickstart guide
This requires the conda command and installs a conda environment in the default folder

	git clone https://git.ecdf.ed.ac.uk/s2037423/vase-ui.git
	cd vase ui
	conda env create -f environment.yml
	conda activate vase_ui
	python process_multisample_sheet.py --input vase_report.xlsx --ped cohort.ped --output reports 	# Replace with actual filenames

### General usage

	python process_multisample_sheet.py --input VASE_REPORT[,VASE_REPORT...] --ped PED[,PED...] [--output OUTPUT_DIR]
		[--plots {none,basic,all}] [--no-reports] [--panel_path PANEL] [--go_scores GO_TSV | --make_go_enrichments INPUT_TSV] [--undiagnosed UNDIAGNOSED_IDS]

For multiple reports, provide comma-separated input and PED paths in matching order. Each report is processed with its corresponding PED file:

	vase_ui --input file1.xlsx,file2.xlsx,file3.xlsx --ped file1.ped,file2.ped,file3.ped

`--output` is an optional directory for all generated files; it is created if needed. Output filenames are always based on the corresponding input file's stem. Without `--output`, files are written to the current working directory. Input files with duplicate stems cannot be used together because they would produce colliding output filenames. Each per-gene spreadsheet also contains an `n_isec_<filename>` column for every other input file; the value is the number of unique variants in that gene shared with that file.

When using the Apptainer image, invoke the same command with:

	apptainer exec vase_ui.sif vase_ui --help

For outputs to persist outside the container, bind an existing writable host directory and pass a subdirectory within it to `--output`; the program creates that output directory:

	apptainer exec --bind /host/output:/output vase_ui.sif vase_ui --input vase_report.xlsx --ped cohort.ped --output /output/reports

### Required Arguments

		--input VASE_REPORT[,...]	Comma-separated paths to input VASE Excel reports

		--ped PED[,...]			Comma-separated PED paths in the same order as --input

### Optional Arguments

		--plots {none,basic,all}	Select figure collection (default basic).
		--no-reports			Skip HTML, Excel and TSV reports.

		--output OUTPUT_DIR		Directory for output files (created if needed;
						defaults to the current working directory)

		--panel_path PANEL		Path to TXT file of genes to include in output files. 
						One gene symbol (eg RNH2B or RNASEH2B) per line.

		--go_scores GO_TSV		Path to an existing Gene Ontology similarity scores TSV.

		--make_go_enrichments INPUT_TSV	Generate Gene Ontology similarity scores from a TSV
						of causative genes and proband counts. Uses the bundled GOA
						and GO data; cannot be combined with --go_scores.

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


### Usage
To generate GO scores and use them while creating the report, pass the causative-gene/proband-count TSV to `--make_go_enrichments`:

	python process_multisample_sheet.py --input VASE_REPORT --ped PED --output OUTPUT.html --make_go_enrichments INPUT_TSV

The generated score file is temporary and is loaded directly into the report process. The bundled GOA and GO data are used by default.

To generate a standalone GO similarity TSV instead, run:

	python make_go_enrichments.py --input INPUT_TSV --output OUTPUT_TSV

The input TSV is the number of probands where each gene is causative, for example

```
ATP1A	45
DDX11	22
TTN	12
...
OBSCN	1
```

Current versions of Human GO annotations and GO terms can be downloaded from the Gene Ontology website as follows

	wget https://current.geneontology.org/annotations/goa_human.gaf.gz
	wget https://purl.obolibrary.org/obo/go.json

___
### Author
Written by Maarten van den Ancker at the University of Edinburgh. 

LLM Usage Disclosure: Coding tasks were assisted by the Language Models GPT 4o, GPT 6 Luna, Claude Sonnet 4.5, and GitHub copilot. All LLM outputs were verified by the author and used in accordance with the [University of Edinburgh Generative AI policy](https://information-services.ed.ac.uk/computing/communication-and-collaboration/elm/generative-ai-guidance-for-students/using-generative).
