"""Build the VASE UI command and its report resources."""

from setuptools import find_packages, setup

setup(
    name="vase-ui",
    version="0.1.8.10",
    description="Review VASE variant reports and prioritise candidate genes",
    license="MIT",
    author="Maarten van den Ancker",
    url="https://github.com/maarten-vda/vase_ui",
    python_requires=">=3.10",
    packages=find_packages(include=["vase_ui", "vase_ui.*"]) + ["vase_ui.data"],
    package_dir={"vase_ui.data": "data"},
    package_data={"vase_ui.data": [
        "default_candidate_genes.rules", "params.toml", "hpo_hierarchy.json",
        "hs_gene_to_uniprot.json", "hs_uniprot.json", "x_genes.txt",
        "ucsc_centromeres.sorted.bed", "loading_screen.html",
        "per_gene_view_template.html", "template_multisample.html",
        "report_navigation.js",
    ]},
    py_modules=["run_vase_ui", "make_go_enrichments", "cohort_plots"],
    entry_points={"console_scripts": ["vase_ui=run_vase_ui:main"]},
    install_requires=[
        "numpy==2.2.6", "networkx==3.4.2", "tomli==2.2.1", "pandas==2.2.3",
        "requests==2.32.3", "scipy==1.15.1", "openpyxl==3.1.5", "matplotlib==3.10.0",
    ],
)
