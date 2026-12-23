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

In a native linux environment, use Apptainer to pull the VASE UI image directly from Docker Hub. This also downloads required data files for generating the MANGO and huMAP-RWR scores. Apptainer can be installed to a conda environment with `conda install conda-forge::apptainer`.


```bash
apptainer pull vase_ui.sif docker://mvandenancker/vase_ui
apptainer exec --bind /path/to/input/,path/to/other_inputs vase_ui.sif vase_ui --help
```

On MacOS, apptainer can be run using a Linux Virtual Machine via Docker. First [install Docker Desktop](https://docs.docker.com/desktop/setup/install/mac-install/) and follow the setup instructions to start the Docker Daemon, then run the following commands to make an alias for apptainer.

If using bash as shell:

```bash
cat >> ~/.bash_profile <<'EOF'
apptainer() {
  docker run --rm -it --privileged -v "$PWD":/work -w /work \
    quay.io/singularity/singularity:v4.1.0 "$@"
}
EOF
source ~/.bash_profile
```

If using zsh as shell:

```zsh
cat >> ~/.zshrc <<'EOF'
apptainer() {
  docker run --rm -it --privileged -v "$PWD":/work -w /work \
    quay.io/singularity/singularity:v4.1.0 "$@"
}
EOF
source ~/.zshrc
```


On Windows, apptainer can be run within WSL. See [WSL installation instructions](https://learn.microsoft.com/en-us/windows/wsl/install), then follow the above Linux instructions. 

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
| `--aliases` | Map alternative gene symbols and UniProt IDs to canonical identifiers. | TSV with columns `Id`, `aliases` and `type`. See [illustrative example](test_data/aliases.tsv) | No |
| `--panel` | Highlight panel genes in the per-gene output. | Text file with one gene symbol per line | No |
| `--panel-filter` | Filter reports and plots for genes in --panel. Requires `--panel`. | None | No |
| `--undiagnosed` | Highlight undiagnosed probands in reports and generate separate statistics for only undiagnosed probands in the per-gene output. | Text file with one proband ID per line | No |
| `--gene-hit-rules` | Replace the [default filtering rules](data/default_candidate_genes.rules) in the identification of candidate causative genes. | Candidate gene rules file | No |
| `--params` | Override selected settings or reference paths in [params.toml](data/params.toml). These parameters influence the generation and optimisation of the phenotype comparison and gene scoring, figure generation, and report generation. Some parameters may be specified with arguments as well, if the same parameter is specified in `params.toml` and an argument, they must agree otherwise the program will throw an error message. Only options that differ from the defaults must be specified. | TOML file | No |
| `--gencc` | Annotate whether genes in per-gene output are known to be causative. | GenCC submissions TSV | No |
| `--offline` | Skip UniProt web lookups for unmapped gene symbols. | None | No |


### Reports and figures

| Option | Purpose | Input | Required |
| --- | --- | --- | --- |
| `--plots` | Generate all available figures or disable plots. Omit this flag when `--params` lists plots. | `none` (default) or `all` | No |
| `--figure-style` | Select the layout. Publication and thesis layouts combine related figures when plots are enabled. | `standard` (default), `publication` or `thesis` | No |
| `--no-reports` | Skip reports when generating plots or workflow diagrams. | None | No |
| `--methods-report` | Write `analysis_manifest.json` and `methods_report.md`. These files detail a technical record of the image used, and a description of analysis methodology. | None | No |
| `--plot-programmatic-workflow` | Generate diagrams of the overall workflow and role of specific scripts. | None | No |

### Phenotype comparisons

Phenotype comparison identifies genes where probands share similar phenotypes, based on supplied HPO terms. All phenotype options require `--phenotype-similarity`. For benchmarking, use `--compare-phenotype-metrics` and `--diagnoses` together.

| Option | Purpose | Input | Required |
| --- | --- | --- | --- |
| `--phenotype-similarity` | Compare carrier phenotypes across families. | TSV of proband IDs and Human Phenotype Ontology (HPO) IDs, see [example](test_data/phenotypes.tsv) | No |
| `--phenotype-metric` | Select the similarity metric for the report. | `jaccard` (default), `ancestor_jaccard`, `simgic`, `resnik_bma`, `lin_bma` or `jiang_bma` | No |
| `--phenotype-permutations` | Set the number of matched draws per testable gene. | Positive integer (default 10,000) | No |
| `--phenotype-seed` | Set the random seed for matched comparisons. | Nonnegative integer (default 0) | No |
| `--compare-phenotype-metrics` | Benchmark all six metrics against known diagnoses. Use this option to determine optimal parameters for phenotype comparison on a cohort where some members have diagnoses. `--diagnoses` is required with this option. | None | No |
| `--diagnoses` | Identify known diagnoses for benchmarking. `--compare-phenotype-metrics` is required with this option. | TSV of proband IDs and causative genes, see [example](test_data/diagnoses.tsv) | No |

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

`genes.tsv` contains one gene symbol per line, optionally followed by a proband count to weight MANGO and huMAP-RWR scores by occurence in a cohort. See [example](test_data/genes.tsv).


| Option | Purpose | Input | Required |
| --- | --- | --- | --- |
| `--goa` | Map proteins to GO terms for scoring and optimisation. | Gzip-compressed GO annotation file (`.gaf.gz`) | No |
| `--go` | Label terms in generated GO scores. | GO ontology JSON file | No |
| `--humap` | Define the network for scoring and optimisation. | hu.MAP interaction pairs file | No |
| `--make_go_enrichments` | Generate or reuse GO scores. | `genes.tsv` or saved GO scores TSV | No |
| `--make_humap_rwr` | Generate or reuse hu.MAP network scores. | `genes.tsv` or saved hu.MAP scores TSV | No |
| `--optimise` | Tune both models, or omit the list to tune only the models selected by the generation options. | `genes.tsv` (optional) | No |
| `--optimise-mango-aspect-weights` | Refine F/P/C weights during `--optimise`, or supply a gene list here to tune MANGO alone. | `genes.tsv` (optional) | No |
| `--corum-complexes` | Define validation groups for a new optimisation run. | Human CORUM complex TSV | No |
| `--optimise-humap-rwr-convergence` | Measure solver sensitivity on fixed hu.MAP folds. | `genes.tsv` | No |
| `--optimise-use-cached` | Redraw results without refitting. Requires `--optimise --plots all` without `genes.tsv`. | Directory containing saved optimisation results | No |

## OUTPUTS

### Main outputs

VASE UI writes results to the directory specified by `--output` (default is the current directory). The table shows the default outputs for an input workbook named `cohort.xlsx`.

| Output | Contents |
| --- | --- |
| `cohort_report.html` | Secure variant viewer HTML file organised per family. If there are many families in the input, this file is split into different chunks, and chunks can easily be navigated between with the family selector dropdown. |
| `cohort_per_gene.html` | Secure variant viewer HTML file organised per gene. If there are many genes covered in the input, this file is split into different chunks, and chunks can easily be navigated between with the gene selector dropdown. |
| `cohort_per_gene.xlsx` | Variant counts for each gene, a shortlist of candidate genes and a summary of the filtering rules. |
| `cohort_stats.tsv` | Proband and family counts, family structures and variant counts by zygosity, recurrence and de novo status. |

Phenotype comparisons and gene scores add columns to the per-gene workbook.

### Plots

Plots are off by default (`--plots none`). Use `--plots all` to generate all available figures alongside the reports, or `--plots all --no-reports` for figures only. To generate selected workbook figures, pass `--params new-params.toml`. See [params.toml](data/params.toml) for available names and detailed instructions.


VASE UI skips figures that lack data. It saves each selected figure in PDF, SVG and PNG with a separate `_legend.txt` file and groups them in `cohort_plots/` as shown below.

| Output | Contents |
| --- | --- |
| `quality_control/` | Read depth, allele balance, genotype quality and variant quality. |
| `variant_characteristics/` | Genome-wide variant density, variant types, zygosity, inheritance patterns and predicted consequences. |
| `pathogenicity/` | Distributions of pathogenicity scores and correlations between predictors. |
| `population_frequency/` | Allele frequency distributions in gnomAD exomes and genomes. |
| `cohort_statistics/` | Variants per proband, recurrent variants and genes with the most carriers. |
| `gene_discovery/` | Gene recurrence, candidate filtering, phenotype comparisons, gene rankings and model validation. |
| `multi_panel/` | Related plots combined into a single figure with `--figure-style publication` or `--figure-style thesis`. |
| `cohort_visualisations.pdf` | All figures and their legends in a single PDF. |


Detailed description of plots generated:

<details>
<summary><code>quality_control/</code></summary>

| Figure | Contents |
| --- | --- |
| `cohort_read_depth` | Read depth (DP) for probands carrying an alternate allele. |
| `genotype_quality` | Genotype quality (GQ) for the same carrier calls. |
| `allele_balance` | Fraction of reads supporting the alternate allele in REF/ALT heterozygotes. |
| `depth_vs_balance` | Read depth against allele balance in REF/ALT heterozygotes. |
| `qual` | Highest variant quality (QUAL) reported at each site. |

</details>

<details>
<summary><code>variant_characteristics/</code></summary>

| Figure | Contents |
| --- | --- |
| `cohort_ideogram` | Density of distinct variant sites along each chromosome. |
| `variant_type` | Proportion of alternate alleles of each variant type. |
| `substitutions` | Transition and transversion counts and their ratio (Ti/Tv). |
| `indel_length` | Length change in base pairs, with deletions shown as negative values. |
| `zygosity` | Genotype counts by zygosity across probands. |
| `consequence` | Number of sites per molecular consequence. |
| `impact` | Number of sites per VEP impact category. |
| `inheritance` | Number of sites per VASE inheritance model. |
| `clin_sig` | Number of sites per ClinVar clinical significance category. |

</details>

<details>
<summary><code>pathogenicity/</code></summary>

Each histogram uses one score per site. VASE UI takes the lowest SIFT, ESM1b and LOEUF scores across transcripts and the highest score for each other predictor.

| Figure | Contents |
| --- | --- |
| `cadd_phred` | CADD PHRED scores. |
| `alphamissense` | AlphaMissense pathogenicity scores. |
| `revel` | REVEL scores for missense variants. |
| `spliceai` | Maximum SpliceAI delta score across donor and acceptor gains and losses. |
| `esm1b` | ESM1b scores for protein sequence changes. |
| `varity_r` | VARITY-R pathogenicity scores. |
| `sift` | SIFT scores for amino acid substitutions. |
| `polyphen` | PolyPhen scores for amino acid substitutions. |
| `loeuf` | Loss-of-function observed/expected upper bound fraction (LOEUF). |
| `pli` | Probability of loss-of-function intolerance (pLI). |
| `predictor_correlation` | Heatmap of pairwise Spearman correlations between predictors. |

</details>

<details>
<summary><code>population_frequency/</code></summary>

Both plots show positive frequencies on a logarithmic scale. The zero bar includes sites with missing frequencies.

| Figure | Contents |
| --- | --- |
| `gnomad_exomes` | Maximum allele frequency per site in gnomAD exomes. |
| `gnomad_genomes` | Maximum allele frequency per site in gnomAD genomes. |

</details>

<details>
<summary><code>cohort_statistics/</code></summary>

| Figure | Contents |
| --- | --- |
| `variants_per_proband` | Number of distinct variant sites carried by each proband. |
| `recurrence` | Number of sites shared by a given number of affected carriers, including siblings. |
| `top_genes` | Genes with the most distinct affected carriers. |
| `inheritance_by_proband` | Variant counts by VASE inheritance model for each proband, ordered by total variant count. |
| `annotation_completeness` | Percentage of distinct sites with each annotation or score. |

</details>

<details>
<summary><code>gene_discovery/</code></summary>

| Figure | Contents |
| --- | --- |
| `gene_recurrence` | Number of families with affected carriers against the number of distinct variant sites per gene. |
| `candidate_filtering` | Number of genes retained at each filtering step. The final recurrence filter applies only to this figure. |
| `go_top_terms` | GO terms with the highest summed weights across training genes. |
| `go_top_genes` | Report genes with the highest mean MANGO scores. |
| `humap_top_genes` | Report genes with the highest huMAP-RWR percentiles, excluding seed genes. |
| `go_held_out_genes` | Best ranks achieved by held-out training genes using MANGO. |
| `go_validation_curve` | Proportion of held-out genes recovered at each MANGO rank threshold compared with random ranking. |
| `humap_held_out_genes` | Best ranks achieved by held-out training genes using huMAP-RWR. |
| `humap_validation_curve` | Proportion of held-out genes recovered at each huMAP-RWR rank threshold compared with random ranking. |
| `phenotype_recovery` | Proportion of known diagnoses recovered as more genes are reviewed for each phenotype metric. |
| `phenotype_ranks` | Ranks of known causative genes and other genes carried by the same probands. |
| `phenotype_enrichment` | Phenotype similarity Z-scores against family counts, highlighting known causative genes. |

</details>

<details>
<summary><code>multi_panel/</code></summary>

With publication or thesis layouts, VASE UI combines related plots when at least two panels are available.

| Figure | Contents |
| --- | --- |
| `sequencing_quality` | Read depth, genotype quality, allele balance and depth against allele balance. |
| `cohort_characteristics` | Variants per proband, recurrence, variant types and zygosity. |
| `gene_discovery` | Gene recurrence across families and candidate filtering. |
| `go_similarity` | Most frequent GO terms and highest scoring genes under MANGO. |
| `go_validation` | Held-out gene ranks and recovery curve for MANGO. |
| `humap_validation` | Held-out gene ranks and recovery curve for huMAP-RWR. |

</details>

### MANGO score

Use `--make_go_enrichments genes.tsv` to generate MANGO scores from Gene Ontology (GO) annotations. See the [wiki page](https://github.com/maarten-vda/vase_ui/wiki/Gene-Ontology-similarity) for model details.

| Output | Contents |
| --- | --- |
| `go_enrichment_scores.tsv` | Training status (`mango_is_seed`), weighted mean MANGO score, its overall percentile and the scores and percentiles for molecular function, biological process and cellular component. |
| `go_enrichment_scores_terms.tsv` | Weighted counts of GO terms across the training genes. |
| `go_enrichment_scores_validation.tsv` | Rank of each training protein when its annotations are excluded from the GO term counts. |

Use `mean_go_enrichment_norm` in candidate rules for the MANGO percentile across all scored GO proteins. The existing `mean_go_enrichment` field remains the weighted mean. Changing the cohort does not recalculate percentiles.

To refine relative molecular function, biological process and cellular component weights, use `vase_ui --optimise-mango-aspect-weights genes.tsv` for MANGO alone or `vase_ui --optimise genes.tsv --optimise-mango-aspect-weights` for both models. After local refinement, each inner search checks the full weight grid for the leading exponent and scaling combinations. The default `[optimisation].aspect_weight_units = 1000` gives 0.1 percentage point spacing. See [refining MANGO weights](docs/wiki/Gene-scoring-and-optimisation.md#refining-mango-weights).

### huMAP-RWR score

Use `--make_humap_rwr genes.tsv` to generate huMAP-RWR scores from the hu.MAP protein interaction network. See the [wiki page](https://github.com/maarten-vda/vase_ui/wiki/Gene-scoring-and-optimisation) for model details.

| Output | Contents |
| --- | --- |
| `humap_scores.tsv` | Raw scores, percentile ranks, seed status, seed weights and weighted network degree for each protein. |
| `humap_scores_validation.tsv` | Rank of each training protein when it is excluded from the seed list. |

For either model, supply the scores TSV in place of `genes.tsv` to reuse scores in later analyses. With `--optimise`, VASE UI saves the selected settings in `optimised_params.toml` and summarises model performance in `optimisation_summary.tsv`.

Run the standalone convergence analysis with `python3 run_vase_ui.py --optimise-humap-rwr-convergence genes.tsv --output results --plots all`. It keeps the biological settings from `[humap]` fixed and reuses the same accession splits from `outer_folds` and `random_seed` across trials. It leaves optimisation results untouched.

- At 1,000 maximum iterations, test tolerances of `1e-2`, `1e-3`, `1e-4`, `1e-5`, `1e-6`, `1e-8` and `1e-10`.
- At tolerance `1e-6`, test limits of 10, 25, 50, 100, 200, 500 and 1,000 iterations.

Under `results/humap_convergence/`, `folds.tsv` records held-out accessions, convergence, solver time, iterations, average precision, precision and recall at 10, Spearman correlation and top-10 overlap. Stability uses the same fold at `1e-10` as reference. Training accessions are excluded. Ties share remaining top-10 places equally, with K capped at the candidate count. Average precision groups equal scores. The optional `convergence.pdf` plots fold means from `summary.tsv`. Check convergence rates before comparing means because failed solves contribute only to convergence, timing and iteration statistics. Stability requires a converged reference and correlation requires varying ranks.

By default, `--optimise` tests the initial grid and then refines the best three combinations for up to three rounds within each inner cross-validation search. Set `refinement_rounds = 0` under `[optimisation]` to test only the initial grid. See [refinement settings](docs/wiki/Gene-scoring-and-optimisation.md#adaptive-refinement) and [choosing a score threshold](docs/wiki/Gene-scoring-and-optimisation.md#choosing-a-score-threshold).

Use `go/recovery.tsv` to compare combined MANGO with molecular function (F), biological process (P) and cellular component (C). Both this file and `humap/recovery.tsv` show held-out recovery at the configured candidate cutoffs and the candidate percentages needed for 25%, 50% and 75% recovery. CORUM-grouped runs write the same tables under `grouped/`.

### Reusing scores and recovery cutoffs

A new `--optimise` run saves the final fitted scores and recovery targets from 1% through 100%. To analyse another workbook without rerunning fitting, scoring or calibration, use the files from the same optimisation directory.

```sh
vase_ui --input cohort.xlsx --ped cohort.ped \
    --params tuning/optimised_params.toml \
    --make_go_enrichments tuning/go/scores.tsv \
    --make_humap_rwr tuning/humap/scores.tsv \
    --gene-hit-rules my_genes.rules --output results
```

The compact score files include the percentiles and seed flags used by reports and rules. They omit the detailed GO labels, term counts and leave-one-out validation files. Keep the normal score-generation outputs if you need those plots. `--optimise-use-cached` redraws optimisation plots only.

A custom rule can use `(NOT mango_is_seed) AND (mean_go_enrichment_norm >= MANGO_25_recovery)`. See [saved recovery cutoffs](docs/wiki/Gene-scoring-and-optimisation.md#saved-recovery-cutoffs) for other variables and validation details.

## AUTHOR

Written by Maarten van den Ancker at the University of Edinburgh.

LLM Usage Disclosure: Coding tasks and production of documentation were assisted by the Language Models GPT 4o, GPT 6 Luna, Qwen-35B and Claude Sonnet 4.5 via GitHub copilot, Codex, Ollama, and the Claude Web Interface. All LLM outputs were verified by the author and used in accordance with the [University of Edinburgh Generative AI policy](https://information-services.ed.ac.uk/computing/communication-and-collaboration/elm/generative-ai-guidance-for-students/using-generative).

## COPYRIGHT AND LICENSE

Copyright (c) 2026 Maarten van den Ancker

VASE UI is distributed under the [MIT License](LICENSE).
