## Python quickstart

Install VASE UI directly from GitHub with Python 3.10 or later and Git.

```bash
pip3 install git+https://github.com/maarten-vda/vase_ui.git --user
```

## Installing from source

On GitHub, select **Code → Download ZIP** and extract the archive. From the directory containing [setup.py](https://github.com/maarten-vda/vase_ui/blob/main/setup.py), run the following command.

```bash
pip3 install . --user
```

Run the supplied example from the repository root.

    vase_ui --input test_data/tooltip_annotations_vase.xlsx \
        --ped test_data/tooltip_annotations.ped --output results --offline

Open `results/tooltip_annotations_vase_report.html` in a browser. The same directory contains the per-gene HTML report, Excel workbook and cohort TSV. Add `--plots all` to generate figures.

## Optional reference data for Python installations

Pulling the Apptainer image automatically downloads the following reference files as part of the image. For a Python installation, download only the files needed for the features you use. Basic reports and plots work without these downloads.

| Reference file | Used for | Command-line option |
| --- | --- | --- |
| [`goa_human.gaf.gz`](https://current.geneontology.org/annotations/goa_human.gaf.gz) | Human gene annotations for Gene Ontology (GO) scoring | `--goa GAF.GZ` |
| [`go.json`](https://purl.obolibrary.org/obo/go.json) | GO terms and their relationships for GO scoring | `--go JSON` |
| [`gencc.tsv`](https://thegencc.org/download/action/submissions-export-tsv?format=new) | GenCC gene–disease annotations | `--gencc FILE` |
| [`humap3_complex_pairs_20240929.pairsWprob`](https://humap3.proteincomplexes.org/static/downloads/humap3/humap3_complex_pairs_20240929.pairsWprob) | hu.MAP protein interactions for network scoring | `--humap FILE` |
| [`corum_human_5.3.tsv`](https://mips.helmholtz-muenchen.de/fastapi-corum/public/file/download_current_file?file_id=human&file_format=txt) | Human CORUM protein complexes for model optimisation | `--corum-complexes FILE` |

Pass `--goa`, `--go` and `--humap` directly or set them in the custom file supplied to `--params`. If you use both, the resolved paths must match. Relative command-line paths start from the working directory. Omitted options keep their TOML settings or bundled defaults.

Generate both sets of scores using downloaded references without a TOML file.

```bash
vase_ui --make_go_enrichments genes.tsv --make_humap_rwr genes.tsv \
    --goa data/goa_human.gaf.gz --go data/go.json \
    --humap data/humap3_complex_pairs_20240929.pairsWprob \
    --output results --offline
```

Alternatively, save these paths in `local.toml` and pass `--params local.toml`. Relative paths in the file resolve from its directory.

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
