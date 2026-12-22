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

The accompanying `parameter_sensitivity.pdf` and `.png` show every parameter pair. Each cell averages full-panel cross-validation scores over eligible combinations of the remaining parameters. A dash means no eligible combination. Convergence failures can change the mix of settings contributing to each mean. Use `parameter_search.tsv` to inspect individual trials.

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

The RWR search tables include `mean_iterations` over converged inner fits. Compare eligible rows with the same remaining settings when assessing computational cost. Selection still maximises partial AUC with grid order breaking ties.

Use one or both generation flags with bare `--optimise` to supply model-specific training lists. Add `--input` and `--ped` to generate reports using the selected settings in the same run. Otherwise use `--params tuning/optimised_params.toml` when generating scores later. The exported file includes resolved reference paths. Update those paths if moving to another environment.

Both models default to `proband_scaling = true`. Both search grids include `proband_scaling = [true, false]` on identical folds. With scaling, GO terms receive summed proband counts and RWR restart probabilities are proportional to counts. Without scaling each mapped accession contributes one vote after combining aliases. Evaluation gives each held-out accession equal weight in both cases. This removes the effect of unequal counts but complexes with more distinct seed proteins can still contribute more weight.

Use a two-column input with varying counts to compare the modes. With a one-column list they coincide and the default grid favours scaling on an exact tie between otherwise identical trials. Inspect `proband_scaling` in `parameter_search.tsv` and `inner_searches.tsv` for each design. The selected mode is saved separately for each model in `optimised_params.toml`.

Edit the arrays under `[optimisation.humap]` or `[optimisation.go]` to change the grid. A one-element array fixes that parameter. The hu.MAP search evaluates restart probability, interaction threshold, degree exponent, iteration limit and convergence tolerance. Any trial that fails to converge on an inner fold is excluded. The selected trial must also converge on refit. Iteration limits and tolerances control numerical accuracy, so inspect convergence before interpreting small ranking differences.

For each GO aspect the raw score is

$$S(g) = \frac{\sum_{t \in T_g} C_t / f_t^{\beta}}{|T_g|^{\gamma}}.$$

Here C is the summed training weight for the term, f is its background frequency, β is `frequency_exponent` and γ is `annotation_exponent`. Empty aspects score zero. The model takes the weighted mean of the three percentile ranks using `aspect_weights` in molecular function, biological process and cellular component order. The search includes individual aspects, pairs and unequal combinations. Exponents of one and equal weights recover the original equations below.

Each model partitions distinct matched accessions independently, with five outer and five inner folds by default. The fold count is reduced to the number available. At least three accessions and two training accessions per outer fold are required. All trials use identical inner splits within each outer fold. Inner folds select the highest normalised partial area under the recovery curve over the top 10% of candidates by default. This rewards early recovery, gives each accession equal weight and integrates linearly through tied ranks. The expected value for a random ranking at this limit is 0.05. Exact ties favour the first trial in grid order.

Each outer fold evaluates the selected settings on its untouched accessions. A separate search across the entire training list selects settings for future use. Read `optimisation_summary.tsv` and each model's `outer_validation.tsv` for estimated performance. The model directories also contain `inner_searches.tsv`, the final `parameter_search.tsv` and `unmatched.tsv`. Ordinary leave-one-out plots generated after tuning use the final settings and can be optimistic. Compare coverage and background sizes before comparing models. Small panels can give unstable estimates.

## Interpreting network specificity

The diffusion score measures proximity to the supplied seeds. Degree normalisation adjusts individual edges and restart limits propagation distance. Neither measures how often a given protein would rank highly for unrelated seed lists. A separate specificity experiment could rerun diffusion on random lists matched by seed count, degree and weight distribution. For each candidate, omit draws where it was a seed and compare its observed score to its own background distribution. A high rank under many unrelated lists suggests broad network influence. This alone cannot establish experimental contamination. VASE UI does not apply this additional adjustment or remove ribosomal genes.
