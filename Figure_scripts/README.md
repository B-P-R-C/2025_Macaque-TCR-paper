# Figure notebooks

These notebooks generate T-cell receptor (TCR) figures from VDJ-Insights-formated annotation reports. Edit the input and output paths in the first settings cell of each notebook. Relative paths are resolved from the notebook kernel’s working directory.

## Shared setup

Use a Python 3.12 environment. Install JupyterLab and the packages shared by both notebooks in that environment, then select its Python kernel when opening a notebook.

```bash
python -m pip install jupyterlab numpy pandas matplotlib biopython openpyxl
```

Install the extra dependencies below for the notebook you plan to run. Start JupyterLab from this directory with `jupyter lab`.

## Phylogenetic trees

[`Phylogenetic-trees_TCR.ipynb`](Phylogenetic-trees_TCR.ipynb) builds neighbor-joining trees, subtrees, and combined TCR trees. It uses the shared Python packages plus **scikit-bio** for distance matrices and tree construction. **MAFFT** must be on `PATH` when generating new alignments or running the combined-tree sections.

```bash
python -m pip install scikit-bio
```

If the notebook environment is managed by Conda, install MAFFT there and confirm that the executable is available.

```bash
conda install -c conda-forge -c bioconda mafft
mafft --version
```

- To prepare alignments, point `annotation_paths` to the macaque, human, and chimpanzee `.xlsx` reports. The mouse germline FASTA is enabled by default. Set `mouse_fasta` to your library or set `include_mouse = False` to generate only primate alignments.
- To build per-region trees from existing alignments, point `outdir` to the directory containing `tree_alignments/` or `tree_alignments_mouse/`. This skips annotation loading and MAFFT for that step.

## CDR1 and CDR2 bar charts

[`CDR_barchart.ipynb`](CDR_barchart.ipynb) compares amino-acid and amino-acid-class frequencies for macaque and human TCR V segments. It uses the shared Python packages. Fresh CDR extraction also requires **ANARCII** (https://github.com/oxpig/ANARCII).

```bash
python -m pip install anarcii
```

- Set `MACAQUE_XLSX` and `HUMAN_XLSX` to the annotation reports. The macaque report needs an `Included` column. The notebook expects 0-based, half-open CDR coordinates.
- To reuse a saved extraction, set `BASELINE_XLSX` to the extraction workbook and set `REUSE_SAVED_EXTRACTION = True`. This mode checks the workbook against both annotation reports and runs without ANARCII. The notebook’s plotting alignment is implemented in Python.
