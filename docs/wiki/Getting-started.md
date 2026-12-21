## Python quickstart

Run the examples from the repository root. If you need a local copy, clone the repository first.

    git clone https://github.com/maarten-vda/vase_ui.git
    cd vase_ui

Use an existing Python 3.10 environment or create one with Conda.

    conda create --name vase_ui python=3.10.11 pip
    conda activate vase_ui

Install VASE UI and run the supplied example.

    python -m pip install .
    vase_ui --input test_data/tooltip_annotations_vase.xlsx \
        --ped test_data/tooltip_annotations.ped --output results --offline

Open `results/tooltip_annotations_vase_report.html` in a browser. The same directory contains the per-gene HTML report, Excel workbook, cohort TSV and both basic figures.

## Optional reference data for Python installations

For the examples below, keep downloaded references in the checkout's `data/` directory. The installed command uses its own copy of the bundled templates and defaults. To use downloaded files with the installed command, save the following as `local.toml` in the repository root and pass `--params local.toml` when generating scores. Paths are relative to the TOML file.

```toml
[references]
goa = "data/goa_human.gaf.gz"
go = "data/go.json"
humap = "data/humap3_complex_pairs_20240929.pairsWprob"
```

See [[Gene Ontology similarity]] and [[Gene scoring and optimisation]] for download instructions. Use `--corum-complexes data/corum_human_5.3.tsv` for optimisation and `--gencc data/gencc.tsv` for [[GenCC annotations]].

## Docker

The Docker image runs `vase_ui` as its entry point. Pass the arguments directly after the image name. These commands build a local image, mount the supplied inputs read-only and save the outputs to `results/` on the host.

    docker build -t vase_ui:local .
    mkdir -p results
    docker run --rm -v "$PWD/test_data:/input:ro" -v "$PWD/results:/output" vase_ui:local \
        --input /input/tooltip_annotations_vase.xlsx \
        --ped /input/tooltip_annotations.ped --output /output

## Apptainer

Use Apptainer to pull the VASE UI image directly from Docker Hub. Docker is optional.

    apptainer pull vase_ui.sif docker://mvandenancker/vase_ui

With an Apptainer image named `vase_ui.sif`, invoke `vase_ui` explicitly after the image path.

    apptainer exec vase_ui.sif vase_ui --help
    mkdir -p results
    apptainer exec --bind "$PWD/test_data:/input:ro" --bind "$PWD/results:/output" \
        vase_ui.sif vase_ui --input /input/tooltip_annotations_vase.xlsx \
        --ped /input/tooltip_annotations.ped --output /output

## General usage

Run `vase_ui --help` for the full [option reference](https://github.com/maarten-vda/vase_ui#usage-and-options).

For multiple reports, list the workbook and PED paths in matching order. Each workbook uses its own pedigree.

    python run_vase_ui.py --input file1.xlsx,file2.xlsx,file3.xlsx \
        --ped file1.ped,file2.ped,file3.ped --output results

`--output` names a directory that VASE UI creates if needed. Without `--output`, files are written to the current working directory. Each workbook needs a distinct filename stem because the stem forms the prefix for its outputs. Only the per-gene spreadsheets compare input files. For each peer workbook, `shared_gene_<filename>` is TRUE when the gene also appears there, and `n_isec_<filename>` counts identical sites in that gene. A shared gene can have zero identical sites.
