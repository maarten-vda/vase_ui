## Definition
The GO similarity metric is designed to identify novel disease genes in related pathways for disorders where multiple genes are causative. The GO similarity metric is defined as follows

**Equation 1: GO Enrichment Score**
$$\large S(g) = \frac{\sum_{i \in GO\_terms} W_i}{N_{GO}}$$
*Formula to calculate GO enrichment score $S(g)$. One scores is calculated per gene per ontology. $W_i$ is the weight for GO term $i$. $N_{GO}$ is the number of GO annotations associated with gene $g$.*



**Equation 2: Weight Calculation for GO Term**
$$\large W_{GO\_term} = \frac{Scaled\ Count(GO\_term)}{Background\ Freq(GO\_term)}$$
*Formula to calculate the weights for GO term i. The scaled count equals the number of probands where the causative gene has GO term i. The background frequency is the frequency of that term across all genes annotated in GO. Scaled Count equals the number of probands where the causative gene has that GO term. Background frequency is calculated from the reference population.*


## Using GO scores

If you already have a GO similarity TSV, supply it with `--make_go_enrichments`.

    python run_vase_ui.py --input cohort.xlsx --ped cohort.ped \
        --output results --make_go_enrichments go_scores.tsv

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

When you pass a gene list to `--make_go_enrichments`, VASE UI saves `go_enrichment_scores.tsv` in the output directory. All workbooks in the run share these scores. To reuse them in a later run, pass the saved TSV to the same option.

    python run_vase_ui.py --input cohort.xlsx --ped cohort.ped \
        --output results --make_go_enrichments gene_counts.tsv

To generate only the scores, run the standalone script. Its `--output` argument names the TSV file.

    python make_go_enrichments.py --input gene_counts.tsv --output go_scores.tsv

## GO scores and leave-one-gene-out validation

By default the workbook and HTML average the three normalised aspect scores, including recorded zeroes. For example, 0, 0.6 and 0.9 give 0.5. Previously the workbook returned 0 whenever any component was zero. Missing accessions or missing components leave the mean unavailable. HTML rounds to two decimal places. Generated aspect scores use the minimum rank in tied groups divided by the number of background accessions, so a raw zero can have a small positive percentile.

The weighted mean is `mean_go_enrichment`. Ranking that mean a second time across all scored GO proteins gives `mean_go_enrichment_norm`, the MANGO percentile. Each tie receives its lowest ascending rank divided by the number of scored proteins. The background includes the training accessions. The loader preserves saved percentiles. For legacy files without this column it ranks valid means across the supplied score table, so use a complete table for comparable percentiles.

Both generation commands also write `<scores-stem>_terms.tsv` and `<scores-stem>_validation.tsv`. Keep these files alongside the corresponding scores when reusing them. The term table sums the selected training weights once per distinct term per accession. The GAF reader retains the first non-comment record and excludes negated (`NOT`) relationships. Regenerate scores to apply these corrections to earlier analyses.

Each validation fold removes a training gene's entire UniProt accession, including duplicate rows and aliases. VASE UI recomputes term weights, background scores and aspect percentiles using the remaining training genes. It ranks the held-out accession by mean GO score against the background after excluding remaining training accessions. The output records the candidate count, best and worst positions within a tie, midpoint rank as a percentage from the top, number of annotations and status. Genes without annotations and folds with no remaining training genes are reported separately and excluded from the curve.

With `--plots all`, the GO figures show the top ten training terms by summed training weight, the fifteen highest mean scores among locally mapped report genes, the best fifteen held-out ranks, and recovery across all evaluated folds. The curve compares recovery with random ranking and marks the cutoffs from `[validation].recovery_thresholds`. Ties receive fractional credit. The training list and term contributions cannot be reconstructed from a scores-only TSV, so in that case only the report-gene ranking is available.

This checks retrieval of previously associated genes within the supplied annotations. To test generalisation further, evaluate a separate set of subsequently published genes and compare recovery with random sets matched on annotation count. Keep the GO and annotation releases fixed across comparisons.
