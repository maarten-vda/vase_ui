Both models accept a headerless list of human gene symbols, one per line, or a two-column TSV of symbols and positive integer proband counts. Use a single format throughout the file. The local gene map converts symbols to UniProt accessions. Use `--offline` to disable web lookups for unmapped symbols. A one-column list gives each mapped accession one vote, including when multiple aliases are present. In a two-column list all counts for the same accession are summed. Check for accidental duplicates before running.

    python run_vase_ui.py --input cohort.xlsx --ped cohort.ped --offline \
        --make_go_enrichments genes.tsv --make_humap_rwr genes.tsv \
        --plots all --output results

Omit the workbook and pedigree to generate score files alone. Each model runs once for all workbooks. To reuse scores, pass the resulting files to the same flags. The loader recognises their headers. Saved scores retain the original model's weighting. Keep the validation and term files beside their score file to regenerate the corresponding plots.

    python run_vase_ui.py --input another.xlsx --ped another.ped \
        --make_go_enrichments results/go_enrichment_scores.tsv \
        --make_humap_rwr results/humap_scores.tsv --output another_analysis

[The bundled parameter file](https://github.com/maarten-vda/vase_ui/blob/main/data/params.toml) defines the defaults and search grids. Pass a partial file with `--params my_params.toml`. The remaining settings use the defaults. Explicit phenotype and reference file flags must agree with any corresponding values in the custom file. Relative paths in a custom `[references]` section resolve beside that file. Use paths visible inside the container for Docker runs.

```toml
[humap]
alpha = 0.6

[go]
aspect_weights = [1, 2, 1]

[reports]
max_html_file_size_bytes = 50000000
```

Other sections control the phenotype metric, phenotype permutations, the random seed, validation cutoffs in percent, ranking plot lengths, ideogram bin size in base pairs and the QUAL histogram. Rule expressions remain in the separate candidate rules file. Runs with custom settings or a generation flag save `analysis_params.toml` when writing reports. This records the invocation settings. Keep the original generation settings with any reused score files. Optimisation writes its selected settings to `optimised_params.toml`.

## hu.MAP random walk with restart

Docker downloads and verifies the [hu.MAP 3.0 complex pairs](https://humap3.proteincomplexes.org/download). For local generation, run

    wget -P data https://humap3.proteincomplexes.org/static/downloads/humap3/humap3_complex_pairs_20240929.pairsWprob

Each tab-separated record gives two UniProt accessions and their predicted interaction probability. VASE UI loads the headerless release or a labelled file starting with `uniprot1` and `uniprot2`. It keeps edges at or above the configured minimum and retains all original nodes, including newly isolated proteins.

Let A be the undirected weighted adjacency matrix after filtering and D the diagonal matrix of weighted degrees. The restart vector p₀ is proportional to the matched seed counts and sums to one. With restart probability α and degree exponent b, the update is

$$p_{t+1}=(1-\alpha)D^{-b} A D^{b-1} p_t + \alpha p_0.$$

At b = 0.5 this is symmetric normalisation. Varying b balances the degree correction between receiving and sending proteins while keeping the operator similar to the random walk matrix on connected nodes. Isolates receive only the restart contribution. Defaults use α = 0.4, all edges, at most 100 iterations and an L1 change below 0.000001. The scorer returns the newest iterate and reports an error if it fails to converge.

`humap_scores.tsv` contains the accession (`Key`), gene symbol, raw `humap_score`, `humap_score_norm` (minimum rank divided by network size), `humap_is_seed`, normalised seed weight and weighted degree. Raw scores measure diffusion strength. A percentile of 0.95 indicates a rank near the top 5%. The workbook and custom candidate rules expose both scores and the seed flag. The HTML header shows the percentile and identifies seeds. Missing proteins have blank scores. Unreachable proteins have zero raw scores. The original diffusion script's CSV with `uniprot_id,rwr_score,is_seed` is also accepted, with percentiles calculated over its rows.

`humap_scores_validation.tsv` holds out one accession at a time, renormalises the remaining weights and reruns diffusion. The held-out protein remains in the graph. Ranks exclude all training accessions. Unmapped genes and folds with no other seeds are reported separately. With `--plots all`, VASE UI plots top non-seed report genes, held-out ranks and the tie-aware recovery curve when data are available.

## Nested cross-validation and optimisation

Tune both models on a shared training file, or specify one model with a generation flag. Optimisation requires the original genes and their reference data.

    python run_vase_ui.py --optimise genes.tsv --offline --output tuning
    python run_vase_ui.py --optimise --make_humap_rwr genes.tsv --output tuning_humap
    python run_vase_ui.py --optimise --make_go_enrichments genes.tsv --output tuning_go

Each model directory includes a vector `optimisation.pdf` and a 300 dpi `optimisation.png` with `--plots all`. Panel A shows eligible settings from the final cross-validation search. Look up trial IDs in `parameter_search.tsv`. Panel B estimates performance on held-out outer folds, pooling accessions with equal weight. The faint lines show individual folds. The random baseline is the expected recovery under random ranking.

The accompanying `parameter_sensitivity.pdf` and `.png` show parameter pairs from the initial grid. Each cell averages full-panel cross-validation scores over eligible combinations of the remaining parameters. Restricting the figure to round zero avoids overrepresenting areas sampled more densely during refinement. A dash means no eligible combination. Convergence failures can change the mix of settings contributing to each mean. Use `parameter_search.tsv` to inspect individual trials.

Optimisation automatically writes `methods_report.md` and `analysis_manifest.json`. The default comparator uses the starting model settings, including any `--params` overrides. In `paired_performance.tsv` each row compares the same outer test fold under those settings and the winner selected using only that fold’s training data. The corresponding figure connects each pair and shows pooled recovery against the expected random diagonal. Folds with a nonconvergent baseline are flagged and excluded from paired plots.

Each model’s `rank_changes.tsv` lists input gene symbols, including unmatched genes with missing ranks. Aliases share one accession-level evaluation. Positive gains mean better ranks after tuning. The rank change figure highlights gains outside Q1 − 1.5 × IQR or Q3 + 1.5 × IQR and labels up to five extreme gains and losses each. These are descriptive flags, not significance tests. Both figures are exported as PDF and PNG with `--plots all`.

The pooled recovery curves show pointwise 95% bootstrap intervals from 1,000 accession resamples using the optimisation seed. Both paired curves use the same draws. Intervals describe held-out accessions conditional on the fitted models and do not capture refitting or split variability. `default_vs_optimised.tsv` pools matched accessions and reports optimised minus default. Lower median rank percentiles are better. Each model's `parameter_stability.tsv` and heatmap compare inner-search winners across outer folds with the full-panel winner. Match counts exclude the final column. Fixed settings always match, and ties follow grid order.

To redraw all five figures per model and rebuild the stability and comparison tables without scoring or downloading references, run

    python run_vase_ui.py --optimise --plots all --optimise-use-cached tuning

This reads the saved TOML, summary and model TSVs, including rank changes and paired performance. It writes to `tuning/regenerated/` by default. Use `--output PATH` for another destination. The original methods report and manifest describe the fitting run. A run with `--plots none` also saves the tables needed for regeneration.

## Causative gene coverage

A fresh `--optimise` run writes `gene_membership.tsv` for the union of the submitted training lists and `gene_coverage.tsv` for the counts and percentages in `methods_report.md`. Each resolved symbol counts once regardless of training weight. The membership table includes the UniProt accession, training lists, distinct positive GO term counts for molecular function (MF), biological process (BP) and cellular component (CC), hu.MAP network presence before edge filtering, and human CORUM complex IDs. GO counts include root terms and exclude negated annotations. An unmapped symbol or unavailable optional reference yields `Unknown`. Percentages use all submitted resolved symbols. The validation folds still operate on distinct mapped accessions.

## Human CORUM validation groups

Both models use human complexes from [CORUM](https://mips.helmholtz-muenchen.de/corum/) for validation. hu.MAP still supplies the RWR interaction network. GO scoring uses GO annotations. Neither model uses CORUM memberships as scoring features.

Docker downloads the [human table](https://mips.helmholtz-muenchen.de/fastapi-corum/public/file/download_current_file?file_id=human&file_format=txt) and verifies the CORUM 5.3 checksum. For local runs save that release as `data/corum_human_5.3.tsv` or specify a CORUM export explicitly. The TSV must include `complex_id`, `organism` and `subunits_uniprot_id`. Only Human records are used. Semicolon-separated UniProt accessions are matched exactly, retaining isoform suffixes.

    python run_vase_ui.py --optimise genes.tsv --corum-complexes corum_human.tsv --output tuning

Individual validation retains all model-mapped panel accessions. The main `stratified_recovery.tsv` and figure distinguish a training protein sharing a CORUM complex, no such training protein, and no CORUM match. `outer_validation.tsv` records `corum_complex_ids` separately from the block label. Main deployment settings come from individual validation.

In `grouped/`, each model excludes unassigned seeds and keeps overlapping complexes connected through mapped panel proteins together during inner and outer splitting. The full candidate background remains available. Confidence bands resample whole blocks. A block may span several complexes. The stratified figure separates blocks with one panel protein from blocks with several. Check `grouped_status.tsv` for eligible counts and insufficient blocks. Different model coverage can yield different folds. Curated evidence can overlap with GO and hu.MAP. Holding out complexes does not establish generalisation to unseen pathways.

Run a fresh optimisation in a new output directory when changing membership sources. Cached plotting preserves the original folds and partner classifications. See `optimisation_figure_guide.md` for each plot's purpose.

The RWR search tables include `mean_iterations` over converged inner fits. Selection maximises partial AUC with earlier trials breaking ties.

Use one or both generation flags with bare `--optimise` to supply model-specific training lists. Add `--input` and `--ped` to generate reports using the selected settings in the same run. Reuse the compact `go/scores.tsv` and `humap/scores.tsv` saved by optimisation. For full annotation tables and leave-one-out validation, use `--params tuning/optimised_params.toml` when generating scores later. The exported file includes resolved reference paths. Update those paths if moving to another environment.

Both models weight each training accession by its summed count raised to `proband_exponent`. The ordinary scoring default is 1 (linear). Optimisation starts with 0, 0.25, 0.5, 0.75 and 1. Zero gives one vote to each training accession. Legacy `proband_scaling` booleans remain supported. With a one-column list all exponents are equivalent and the first wins ties.

In `[optimisation]`, `proband_recovery_weight = 0.5` gives equal weight to gene and proband partial AUC. Set it to 0 for gene-only selection or 1 for proband-only selection. Gene recovery counts each held-out accession once. Proband recovery weights it by its original count, regardless of the training exponent. This estimates unique proband recovery only if each person contributes once. Existing calibrated recovery cutoffs remain gene-based.

* `objective_optima.tsv` reports the best refittable trial for each objective among the shared trials. Refinement follows the configured objective, which supplies `optimised_params.toml`. Compare the `outer_` columns for nested performance estimates. Each outer fold selects its own winners using only inner folds.
* `recurrence_recovery.tsv` splits outer recovery by 1, 2–3, 4–9 and 10+ probands for each selection rule. Empty strata are omitted.
* `recovery_tradeoff.pdf` and PNG show the full-panel tuning frontier, pooled outer curves and recurrence curves for the configured rule. `pareto_frontier.tsv` gives one representative per nondominated score pair.


## Adaptive refinement

Edit the arrays under `[optimisation.humap]` or `[optimisation.go]` to set the initial grid. A one-element array fixes that parameter. The following defaults apply separately to each inner search, including the final search on the full panel and the CORUM-grouped runs.

```toml
[optimisation]
refinement_rounds = 3
refinement_centres = 3
refinement_min_gain = 0.0001
```

Round zero tests the initial combinations. Each subsequent round takes the highest-scoring eligible combinations seen so far and tries midpoints to their nearest tested values on each continuous axis. It tests both single and simultaneous changes within the initial bounds. For example, a winning restart probability of 0.4 between 0.2 and 0.6 leads to trials at 0.3 and 0.5. Each combination is evaluated once per search on the same inner splits. The outer test ranks never guide refinement.

MANGO refines the frequency and annotation exponents. huMAP-RWR refines restart probability, minimum interaction score and degree exponent. Both models also refine the proband exponent. By default, each centre also retains its GO aspect weight profile.

### Refining MANGO weights

Run either command to refine the relative contributions of molecular function, biological process and cellular component, in that order.

```sh
# Tune MANGO alone
vase_ui --optimise-mango-aspect-weights genes.tsv --output mango

# Tune both models, with weight refinement for MANGO
vase_ui --optimise genes.tsv --optimise-mango-aspect-weights --output both
```

The flag enables `refine_aspect_weights = true` in `[optimisation]`. The normalised initial profiles sum to one. Even a single configured profile becomes a starting point. Within each inner search the optimiser first tries joint changes to the exponents and weights around several promising settings. It transfers up to 25 percentage points between pairs of aspects, halving that step after each round. The third aspect stays fixed during a transfer. A zero-weight aspect can gain weight.

The local search stops at the round limit, when no new trials remain, or after two rounds without a cumulative gain greater than `refinement_min_gain` in normalised partial AUC. The best eligible trial still wins even when the gain is small.

**Final weight search.** Even after a plateau, the optimiser takes the leading distinct combinations of frequency exponent, annotation exponent and proband scaling (up to `refinement_centres`, default 3). For each, it searches the whole F/P/C weight grid using the same inner folds. The default `aspect_weight_units = 1000` divides the total into 1,000 shares. This gives 501,501 mixtures at 0.1 percentage point spacing. Use 10,000 for 0.01 percentage point spacing. Finer searches may take longer, particularly for large panels. Setting `refinement_rounds = 0` disables refinement and is incompatible with the explicit weight refinement flag.

The search uses branch and bound. It divides the possible weight mixtures into smaller regions. Within each region, it counts competitors that must rank ahead of each held-out accession and those that must at least tie. These counts bound the best possible partial AUC. The search skips a region only when it cannot improve the current winner or when all its relevant ranks are fixed. Earlier settings win ties, including initial profiles between grid points. This guarantees the best score across the checked grids and earlier trials. It does not guarantee a unique mixture or an optimum over every possible real-valued exponent and weight.

In `inner_searches.tsv`, use `outer_fold` and `trial` together to identify a trial. The final `parameter_search.tsv` has its own trial IDs. Both tables record `refinement_round`. The starting trial for each final grid check records `weight_grid_regions`, the number of visited regions. A strict improvement appears as a new trial with `weight_grid_parent` identifying that starting trial. The tables omit individual mixtures eliminated by the bounds. The selected profile is stored under `[go].aspect_weights` in `optimised_params.toml`. For example, `[0.625, 0.375, 0]` means 62.5% molecular function and 37.5% biological process.

### Numerical convergence

All huMAP-RWR trials use the same `[humap]` solver controls. The default tolerance is `1e-6` for the sum of absolute score changes and the iteration cap is 100. A fit stops as soon as it meets the tolerance. A trial must converge on every inner fold and on refit. If many trials fail, raise the cap. To check accuracy, repeat with a tighter tolerance and enough iterations, then compare rankings. For older parameter files that specify solver arrays under `[optimisation.humap]`, the smallest supplied tolerance and largest supplied cap override their respective defaults for tuning.

For each GO aspect the raw score is

$$S(g) = \frac{\sum_{t \in T_g} C_t / f_t^{\beta}}{|T_g|^{\gamma}}.$$

Here C is the summed training weight for the term, f is its background frequency, β is `frequency_exponent` and γ is `annotation_exponent`. Empty aspects score zero. The model takes the weighted mean of the three percentile ranks using `aspect_weights` in molecular function, biological process and cellular component order. The search includes individual aspects, pairs and unequal combinations. Exponents of one and equal weights recover the original equations below.

Each model partitions distinct matched accessions independently, with five outer and five inner folds by default. The fold count is reduced to the number available. At least three accessions and two training accessions per outer fold are required. All trials use identical inner splits within each outer fold. Inner folds select the highest normalised partial area under the recovery curve over the top 10% of candidates by default. This rewards early recovery, gives each accession equal weight and integrates linearly through tied ranks. The expected value for a random ranking at this limit is 0.05. Exact ties favour the first trial in grid order.

Each outer fold evaluates the selected settings on its untouched accessions. A separate search across the entire training list selects settings for future use. Read `optimisation_summary.tsv` and each model's `outer_validation.tsv` for estimated performance. The model directories also contain `inner_searches.tsv`, the final `parameter_search.tsv` and `unmatched.tsv`. Ordinary leave-one-out plots generated after tuning use the final settings and can be optimistic. Compare coverage and background sizes before comparing models. Small panels can give unstable estimates.

## Choosing a score threshold

In each five-fold split, 80% of mapped panel proteins train the model. The other 20% are the known positives used to measure recovery. Each of those positives competes against the full reference background after removing that fold's training proteins. For 500 mapped panel proteins and a 20,000-protein background, this means 400 training proteins, 100 held-out positives and 19,600 ranked candidates. Each panel protein contributes once to pooled recovery.

Read `go/recovery.tsv` for combined MANGO (`go`), molecular function (`F`), biological process (`P`) and cellular component (`C`). The components share the combined winner's exponents and training weights. Each is evaluated separately even if the combined score gives it zero weight. Missing aspect annotations remain in the background, so a completely tied aspect has random expected recovery. `go/outer_validation.tsv` includes the component rank intervals for each held-out accession. Newly generated leave-one-out validation files also include these intervals.

Read `humap/recovery.tsv` for huMAP-RWR. The corresponding files under `grouped/` evaluate recovery when training excludes linked CORUM complexes. Cached results created before component ranks were saved need a fresh optimisation run to report those components.

The tables answer two questions.

* `recovery_top_5pct` gives the percentage of held-out positives recovered in the top 5% of candidates. The candidate percentages come from `[validation].recovery_thresholds`.
* `top_pct_for_50pct_recovery` gives the smallest percentage of candidates needed to recover 50% of held-out positives in expectation. The 25%, 50% and 75% targets use the full recovery curve, including cutoffs between or beyond the configured points. All calculations give fractional credit for ties.

For example, if `top_pct_for_50pct_recovery` is 4, use the top 4% of the reference ranking as a starting point. In the final score table, exclude all mapped training accessions and sort descending by `mean_go_enrichment`, an individual aspect score, or `humap_score`. Find the score at the corresponding position in each model's remaining reference background. A rule using `>=` includes all boundary ties and can retain extra proteins. Check the size of the tie, especially at zero. Recalculate cutoffs when the panel or reference data change.

The `mean_go_enrichment` column preserves the weighted mean of aspect percentiles. The `mean_go_enrichment_norm` column ranks that mean across the full GO background using minimum ranks for ties. Both it and `humap_score_norm` include training proteins. Reusing the same score files for another cohort leaves those ranks unchanged. Cross-validation measures recovery among non-training candidates, so a cutoff calibrated to that population can differ from the same nominal percentile in the full table. To apply a calibrated cutoff to a full-table percentile, look up the percentile of the boundary protein selected among non-training accessions.

One possible policy uses a stricter score cutoff (25% recovery) for weak independent evidence and a more permissive one (75% recovery) for strong evidence such as higher `n_homs + n_comp_hets`. These are score-only recovery estimates. Measure the combined rule separately on held-out cases with genotype data. If the same cases informed rule selection, confirm the rule on independent cases before reporting expected performance. Recovery alone cannot establish precision.

## Saved recovery cutoffs

Optimisation saves the following tables in `optimised_params.toml` for each score. The keys are integer recovery targets from 1 through 100. The selected points in `[validation].recovery_thresholds` control the forward summaries independently.

* `[recovery.MANGO]` gives the top percentage of non-training candidates needed to reach each target in the pooled outer folds. The calculation takes the first crossing of the tie-aware curve, including when it reaches 100% early.
* `[recovery_cutoffs.MANGO]` gives the inclusive score boundary on the 0–1 scale. Optimisation rounds the required number of final non-seed proteins up, then takes the percentile of the last included protein in descending order. Percentiles retain their full-background definition. All proteins tied at the boundary qualify with `>=`. If there are no non-seed proteins, the candidate percentages are still saved but no applicable score cutoffs exist.
* `[recovery_fingerprints]` identifies each model's scored accessions, seed flags and percentile values. Rules that use recovery variables check the matching score table before opening the workbooks.

The same tables are available for `MANGO_F`, `MANGO_P`, `MANGO_C` and `huMAP` for the models fitted in the run. Individual and CORUM-grouped results have separate TOML and score files. Keep each design's files together. Grouped models use only the panel accessions assigned to validation blocks as seeds.

| Rule variable example | Compare against | Training flag |
| --- | --- | --- |
| `MANGO_25_recovery` | `mean_go_enrichment_norm` | `mango_is_seed` |
| `MANGO_F_50_recovery` | `f_enrichment` | `mango_is_seed` |
| `MANGO_P_50_recovery` | `p_enrichment` | `mango_is_seed` |
| `MANGO_C_50_recovery` | `c_enrichment` | `mango_is_seed` |
| `huMAP_75_recovery` | `humap_score_norm` | `humap_is_seed` |

Replace the number with any integer from 1 to 100. These variables are threshold values. Add an explicit `NOT mango_is_seed` or `NOT humap_is_seed` condition if looking only for new candidates. The program does not exclude training proteins from other rules. The cutoff estimates sensitivity for mapped positives under validation, with no guarantee of the same recovery or precision for a different gene set.

Use `--params` with the matching score TSVs to reuse cutoffs. Legacy parameter files without these tables still work for ordinary rules. The program reports an error if a requested cutoff is missing. It never runs optimisation or substitutes leave-one-out estimates in response to a missing cutoff.

### What leave-one-out would estimate

For a fixed model, the existing validation TSV records each held-out accession's best and worst tied positions and the number of non-training candidates. To estimate a cutoff from those ranks, keep evaluated rows, calculate recovery as a function of the candidate fraction and find the first fraction reaching the target. Apply that fraction to the final non-seed scores as above. This could use saved validation ranks without refitting. The current saved cutoffs use nested validation exclusively.

Leave-one-out trains on almost the whole panel, which resembles final use. Its training sets overlap heavily and it can leave close complex partners in training. If the full panel was used to choose weights, those choices already reflect the held-out accession. Nested validation repeats selection inside each outer training set. Grouped validation also separates linked CORUM proteins. All three approaches can give uncertain estimates on a small or mechanistically diverse panel.

## Interpreting network specificity

The diffusion score measures proximity to the supplied seeds. Degree normalisation adjusts individual edges and restart limits propagation distance. Neither measures how often a given protein would rank highly for unrelated seed lists. A separate specificity experiment could rerun diffusion on random lists matched by seed count, degree and weight distribution. For each candidate, omit draws where it was a seed and compare its observed score to its own background distribution. A high rank under many unrelated lists suggests broad network influence. This alone cannot establish experimental contamination. VASE UI does not apply this additional adjustment or remove ribosomal genes.
