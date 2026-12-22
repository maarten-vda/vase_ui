## Choosing plots and reports

| Options | Outputs per input |
| --- | --- |
| `--plots none` (default) | Reports only |
| `--plots all` | Reports and the full figure collection |
| `--plots all --no-reports` | Full figure collection only |

All data analyses require a workbook and PED. Plots use transcript rows after optional panel filtering and checks for mismatched ALT annotations. Full plots can use GO scores and undiagnosed family IDs even with `--no-reports`.

To create just the full collection, run

    python run_vase_ui.py --input cohort.xlsx --ped cohort.ped --output results --plots all --no-reports

To enable selected workbook figures, use `--params new-params.toml` with an `include` list under `[plots]`. The comments in `data/params.toml` list the available names. Omit `--plots` when using the list. Both `--plots all` and `--plots none` conflict with it.

VASE UI places the selected figures in `results/cohort_plots/`, with one PDF, editable SVG and 600 dpi PNG per figure and a combined `cohort_visualisations.pdf`. Each figure has a `_legend.txt` file. The combined PDF includes a numbered legend beneath each plot. Plots that lack usable data are omitted.

| Folder | Figures |
| --- | --- |
| `quality_control` | Carrier read depth, genotype quality, REF/ALT allele balance, depth versus balance, variant QUAL |
| `variant_characteristics` | Genome density, variant type, transitions and transversions, signed indel length, zygosity, consequence, impact, VASE inheritance model and ClinVar significance |
| `pathogenicity` | Available CADD PHRED, AlphaMissense, REVEL, SpliceAI, ESM1b, VARITY-R, SIFT, PolyPhen, LOEUF and pLI distributions and Spearman correlations |
| `population_frequency` | gnomAD exome and genome frequency distributions on log scales with missing frequencies counted as zero |
| `cohort_statistics` | Variants per proband, recurrence, top genes by distinct carrier count, inheritance by ranked proband and annotation completeness |
| `gene_discovery` | Family recurrence against distinct sites, candidate filtering, highest GO means and, when available, training terms, held-out ranks and validation curve |
| `multi_panel` | In publication and thesis styles, combined figures for groups with at least two available plots |

Use `--figure-style standard` for the default layout, `publication` for 85 mm compact and 180 mm wide figures, or `thesis` for 165 mm figures. Both print styles assemble lettered multi-panel figures when plots are enabled. The individual exports remain available.

    python run_vase_ui.py --input cohort.xlsx --ped cohort.ped --output results \
        --plots all --figure-style thesis --undiagnosed families.txt

The gene recurrence scatter plot counts families with affected carriers on the horizontal axis and distinct reported sites on the vertical axis. Larger circles represent coincident genes. The flowchart counts distinct gene symbols after each applicable step, including optional panel filtering and undiagnosed family selection. The final group has affected carriers in at least two families. This descriptive subset does not change the workbook or impose an additional frequency filter.

Allele balance uses called ALT depth divided by REF plus called ALT depth for REF/ALT heterozygotes with usable AD. Proband ranks hide sample IDs. Each carrier call contributes once to the stacked plot, with overlapping VASE models grouped together. VASE models describe the search criteria and do not establish inheritance.

The balance histogram and the depth–balance plot mark equal REF and ALT contributions at 0.5. The SNV substitution figure gives the transition/transversion ratio, which is undefined when no transversions are present. The gnomAD plots count missing frequencies as AF = 0 in the hatched bar and show positive frequencies on a log scale. The subtitle reports how many values in the zero bar were missing.

The variant quality (QUAL) histogram spans 0–10,000 in bins of 5. Scores above 10,000 enter the final bin and the subtitle reports how many were capped. The median uses the original scores. The recurrence histogram shows carrier probands per reported site, including siblings, with a logarithmic scale for the site count. Use `n_recurrent` for the cross-family allele count.

ClinVar labels are matched without regard to case, repeated spaces, underscores or spacing around a slash. Combined labels such as `pathogenic/likely pathogenic` remain a single category.

Variant type and substitution plots count alternate alleles. Indel length is ALT length minus REF length. For categorical annotations, a variant contributes once to each distinct label across transcripts. Predictor plots use one value per variant, taking the minimum for SIFT, ESM1b and LOEUF and the maximum for the other scores. Gene constraint scores therefore describe the genes represented by reported variants, weighted by variant count. Correlations use raw score directions and require at least three shared variants and variation in both predictors. Completeness uses distinct variants as the denominator.

## Reading the depth histogram

The `<input-stem>_read_depth` figure counts one observation per affected PED sample and distinct variant (chromosome, position, reference and alternate alleles). It uses the sample's total `FORMAT/DP` whenever `GT` contains a called alternate allele. For example, two probands carrying the same variant contribute two depths, while a single `1/2` call contributes one. Reference-only calls and genotypes with no called alternate allele contribute nothing.

The histogram uses the input sheets after optional gene panel filtering, before HTML annotation filtering. Duplicate transcript rows count once. The console reports carrier calls with missing or invalid DP separately. The dashed line marks the median.

## Reading the density figure

The figure assumes **GRCh38** coordinates. Each chromosome uses the same physical scale. Triangles mark the midpoints of the bundled UCSC centromere intervals. Mitochondrial variants contribute to the overall count and are listed separately in the subtitle.

Each coloured window counts distinct combinations of chromosome, position, reference and alternate alleles across the filtered report. Repeated observations across families count once. Positions 1 through 1,000,000 form the first window. The final window on each chromosome shows the raw count for its remaining bases. The colour bar uses a square-root scale from zero to the largest nuclear window count in that report. Check the scale when comparing reports. Counts reflect the reported variants and can vary with sequencing coverage and filtering.

Use `<input-stem>_ideogram.pdf` for vector artwork with embedded fonts, `_ideogram.svg` for editable labels, or `_ideogram.png` for a 600 dpi raster at 180 mm width.

The family and per-gene HTML reports are automatically split into numbered parts when needed to keep each file at or below 20 MB. Reports with no splitting use the original output filename; reports split into multiple parts use `_part_001`, `_part_002`, `_part_003`, and so on. Each part's selector lists every family or gene, and selecting one in another part opens the corresponding file. A single family or gene is kept intact even if it exceeds 20 MB; the generator prints a warning in that case.

The DNA helix appears while the selected tables load. Short same-file switches skip the animation. Each HTML part includes the animation and navigation scripts for offline use. Keep the two reports, their unnumbered entry pages and all numbered parts together when moving a split report.

## Programmatic workflow and script overview

To generate the workflow figures without reading a workbook or pedigree, run

    python run_vase_ui.py --plot-programmatic-workflow --output output

The first page of `output/vase_workflow.pdf` groups the Python scripts by processing stage. The next four pages cover execution order, plotting, report processing, Gene Ontology scoring and HTML rendering. The figures contain no sample data.

For a standalone image of the script overview, use `output/vase_workflow_overview.pdf`, the editable `.svg` or the 600 dpi `.png`.

Add `--plot-programmatic-workflow` to any analysis command to save these files alongside the requested outputs. VASE UI writes them once per run, even with multiple workbooks. The flag is independent of `--plots`. Combining `--no-reports --plots none` is valid only when requesting the workflow.
