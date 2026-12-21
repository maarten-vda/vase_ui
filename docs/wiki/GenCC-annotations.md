## GenCC annotations

Docker downloads the [GenCC submissions TSV](https://thegencc.org/download/action/submissions-export-tsv?format=new) into `/app/data/gencc.tsv` at build time. Analysis uses this local file and requires no GenCC network access. For a local installation, place the same export in `data/gencc.tsv` or supply `--gencc PATH` to use a specific release. Keep the original TSV and its checksum with each analysis.

VASE UI matches `gene_symbol` to the workbook symbol, ignoring case and surrounding whitespace. The summary and candidate sheets keep one row per gene. When the reference is available, they include five fields aggregated over all submissions and diseases for that gene.

- `known_disease_gene` is TRUE for at least one Limited, Supportive, Moderate, Strong or Definitive submission.
- `known_disease_gene_moderate_or_higher` is TRUE for at least one Moderate, Strong or Definitive submission.
- `GenCC_diseases` lists distinct `disease_title` values.
- `GenCC_inheritance` lists distinct `moi_title` values.
- `GenCC_classification` lists all distinct evidence classifications, including disputed and refuted submissions.

The flags apply across diseases. A disputed or refuted submission remains visible and does not cancel a positive submission. FALSE means the threshold was unmet in this release, including when the symbol was absent. It cannot establish novelty. The combined lists are sorted independently, so their entries cannot be paired by position.

Use the original GenCC TSV to check individual submissions and resolve which classifications belong to each disease. No gene is excluded on the basis of GenCC unless a custom rule explicitly requests it. If no local reference is available, GenCC fields are unavailable to rules. An explicit path to an invalid file raises an error.
