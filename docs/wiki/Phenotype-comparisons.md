## Comparing phenotypes offline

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

### Selecting a similarity metric

Set `metric` under `[phenotypes]` in `data/params.toml` or a custom `--params` file. You can also pass `--phenotype-metric lin_bma`. The metric, permutation count and seed must agree if supplied both on the command line and in a custom file. The same metric applies to the observed scores, permutations and pair worksheet. The shared terms worksheet always lists exact input annotations.

| Metric | Calculation |
| --- | --- |
| `jaccard` | Intersection size divided by union size for the original profiles |
| `ancestor_jaccard` | Jaccard after adding all ancestors except the universal root |
| `simgic` | Sum of information content (IC) in the expanded intersection divided by that in the expanded union |
| `resnik_bma` | IC of the most informative common ancestor (MICA), aggregated by best match average |
| `lin_bma` | Twice the MICA IC divided by the sum of the two term ICs, aggregated by best match average |
| `jiang_bma` | Jiang–Conrath similarity `1 / (1 + IC(a) + IC(b) - 2 IC(MICA))`, aggregated by best match average |

Best match average takes each original term's best match in the other profile, averages within each direction, then averages the two directions equally. All ontology metrics read `data/hpo_hierarchy.json` locally. Intrinsic Seco IC is `1 - log(1 + unique descendants) / log(number of terms)`. This measures ontology specificity independently of cohort prevalence. The root has IC 0 and leaves have IC 1. Unknown IDs are isolated with IC 1 and can match only themselves. Undefined zero-denominator comparisons score zero.

### Benchmarking with known diagnoses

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

### Reading the comparison figures

With `--plots all`, the `<stem>_plots/gene_discovery/` directory contains PDF, SVG, PNG and caption files. The combined visualisations PDF also includes these plots. Use `--plots none` for tables alone.

- **phenotype_recovery** shows the fraction of profiled diagnoses recovered within the first *k* genes. Normalised recovery AUC through *K* is the mean of recall at every integer cutoff from 1 through *K*. A gene ranked second contributes 0.9 to AUC through rank 10. A missed diagnosis contributes zero. The logarithmic axis changes only the display. This is a review-budget measure, distinct from ROC AUC. When candidate lists are short, also inspect recall at 1 and the number of rankable candidates.
- **phenotype_ranks** compares causal genes with other carried genes in the same probands. A proband must have a ranked causal gene and at least one ranked comparator. Each proband–gene pair contributes once, so longer candidate lists contribute more background observations. The other genes are not independently verified negatives. The plot shows dots for groups with no rank variation.
- **phenotype_enrichment** compares the number of profiled carrier families against the gene's similarity Z-score. Each metric uses one point per rankable gene carried by a diagnosed proband. Highlighted genes are causal in at least one such carrier. Genes shared by several probands appear once per panel.

Plots without eligible observations are omitted. With one causal gene per proband and *k* predictions per proband, precision at *k* equals recall at *k* divided by *k*. A separate rank-based precision–recall plot would largely repeat the recovery curve.

### Choosing an HPO candidate rule

Choose a review budget before comparing metrics. For example, use `recovery_auc_10` if reviewing up to ten genes per proband. Then compare the number of genes flagged and the diagnostic recall at `HPO_FDR` cutoffs of 0.01, 0.05 and 0.10. A possible inclusion rule for a 5% target is

```text
[Phenotype enrichment across families]
HPO_FDR <= 0.05
```

This tests enrichment relative to the matched permutation background. It does not estimate the probability of gene causality. The BH adjustment is within each metric and cohort. Selecting a metric or cutoff on the same diagnoses used for evaluation can overstate performance. Freeze both choices and validate with independent families, recomputing scores and permutations on the validation cohort. To preserve the existing defaults, use a copy of `data/default_candidate_genes.rules` with `--gene-hit-rules`. Adding an inclusion rule allows genes to qualify through that rule alone, subject to exclusions.

If few genes pass, check permutation resolution. With *B* draws the smallest possible empirical p-value is 1 / (*B* + 1). Detecting a single isolated hit at BH level 0.05 among 10,000 tested genes can require at least 199,999 permutations.

### Matched permutation analysis

The null distribution estimates how much phenotype overlap would occur among comparable groups of affected participants in the same cohort. Eligible participants have a nonempty profile, a matching PED family and a sample column on that family's worksheet. Background participants can include carriers. The procedure uses 10,000 permutations and seed 0 by default. Override these using `--phenotype-permutations N` and `--phenotype-seed N`.

1. Group participants by the number of distinct HPO terms, using bins of 1, 2–3, 4–7, 8–15 and so on. Match families by the complete set of these bins, including multiplicities.
2. Exchange families within each matching group without replacement per draw. Within each sampled family, draw the required number of participants from each bin. This preserves the number of carrier families, profiled family sizes, carrier counts per family and approximate annotation depth.
3. Recompute the cross-family mean using the selected metric in each draw. Genes with identical matching requirements share the same null draws. `expected_HPO_overlap` is the mean of these simulated statistics. `HPO_overlap_difference` is observed minus expected.
4. For B draws and b simulated means at least as large as the observed mean, `HPO_empirical_p` is the one-sided probability estimate (b + 1) / (B + 1). Ties count towards b. `HPO_FDR` is the Benjamini–Hochberg adjusted p-value across all testable genes before candidate selection. The full and undiagnosed cohorts are evaluated and adjusted separately.

Inferential fields remain blank when there are no cross-family comparisons or when matching permits no alternative set of carriers. These tests measure phenotype convergence conditional on the matched variables. They do not establish causality.
