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

## From workbook to report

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

## Running the tests

From the repository root, run the suite with the project dependencies installed.

    python -m unittest discover -s tests -v

The tests cover paired inputs, repeated invocations, genotype edge cases, offline GO fixtures, report splitting, plotting and the command line. The example files in `test_data/` are suitable for a local end-to-end run using the [[Getting started]] guide.
