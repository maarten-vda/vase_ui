# UI for VASE
___
## Introduction
VASE UI is used to convert Excel variant reports produced by [VASE](https://github.com/david-a-parry/vase) to an HTML report for ease of clinical interpretation. This produces three outputs:
1. Per-family report: Variants in the input VASE report organised by family ID, which is the same structure as the VASE excel reports. 
2. Per-gene report: Variants in the input VASE report organised by gene. This allows quick searching of variants in a gene of interest across a cohort. 
3. Per-gene statistics: Excel report on counts of variants in all covered genes. This allows quick searching of genes with recurrent variants, or known disease genes with relevant variants in undiagnosed probands.

The family and per-gene HTML reports are automatically split into numbered parts when needed to keep each file at or below 20 MB. The original output filename is used for the first part, with later parts named `_part_002`, `_part_003`, and so on. Each part's selector lists every family or gene, and selecting one in another part opens the corresponding file. A single family or gene is kept intact even if it exceeds 20 MB; the generator prints a warning in that case.

___
## Usage/Options
VASE UI has only been tested in a singular conda environment running the following. A YAML file is supplied to create a conda environment with the required dependencies with `conda env create -f environment.yml`
- python 3.10.11
- numpy 2.2.6
- pandas 2.2.3
- requests 2.32.3
- scipy 1.15.3
- openpyxl 3.1.5

### Quickstart guide
This requires the conda command and installs a conda environment in the default folder

	git clone https://git.ecdf.ed.ac.uk/s2037423/vase-ui.git
	cd vase ui
	conda env create -f environment.yml
	conda activate vase_ui
	python process_multisample_sheet.py --input vase_report.xlsx --ped cohort.ped --output output.html 	# Replace with actual filenames

### General usage

	python process_multisample_sheet.py --input VASE_REPORT --ped PED --output OUTPUT.html 
		[--panel_path PANEL] [--go_scores GO_TSV | --make_go_enrichments INPUT_TSV] [--undiagnosed UNDIAGNOSED_IDS]

When using the Apptainer image, invoke the same command with:

	apptainer exec vase_ui.sif vase_ui --help

### Required Arguments

		--input VASE_REPORT		Path to input VASE Excel report

		--ped PED			Path to corresponding PED file for VASE Excel report

		--output OUTPUT			Prefix for output files

### Optional Arguments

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
