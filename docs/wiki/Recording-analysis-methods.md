## Recording analysis methods

Add `--methods-report` to save a record of the whole invocation, including all workbook and PED pairs.

    python run_vase_ui.py --input cohort.xlsx --ped cohort.ped \
        --undiagnosed families.txt --phenotype-similarity phenotypes.tsv \
        --methods-report --offline --output results

- `results/methods_report.md` provides a methods draft with the applicable counting conventions, statistical methods, candidate rules and aggregate results for each cohort.
- `results/analysis_manifest.json` records UTC times, the Git commit when available, a SHA-256 digest of the Python sources, software versions, options, resolved parameter values, input pairings, reference files and output checksums. It distinguishes generated and imported GO and hu.MAP scores. The `parameters` section includes defaults and the final settings after overrides or optimisation. The `models` section identifies which models ran.

VASE UI computes SHA-256 checksums in chunks. This requires additional disk reads, including for large workbooks, references and figures. The inventory covers analysis outputs from the current run and excludes the two documentation files. Without the flag, no manifest or methods draft is generated. Use a separate output directory for each run because subsequent successful runs with the flag replace both files.

Input paths use filenames only. The reports omit participant records and family identifiers. Review filenames, custom rule text and small cohort counts before sharing. Keep the original inputs and reference releases alongside the manifest. Upstream VASE filters, genome build, VEP release and the training methods behind imported scores require separate documentation. Online UniProt responses are not archived.
