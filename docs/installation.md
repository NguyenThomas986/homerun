# Installation

HOMERun can be installed three ways. **Conda is recommended**, because it also installs the external bioinformatics tools HOMERun depends on (HOMER, STAR, HISAT2, samtools, and skewer).

If you do not already have Conda installed, see the [Conda installation guide](https://docs.conda.io/projects/conda/en/latest/user-guide/install/index.html).

The other two installation methods install only the Python package, so you will need to install the required bioinformatics tools separately.

## Recommended: Conda (Bioconda)

```bash
conda install -c bioconda homerun-csrna
```

The Bioconda package is named `homerun-csrna`; the installed command remains
`homerun`. This pulls in every required tool automatically. Verify the install:

```bash
homerun --help
```

## PyPI (pip)

```bash
pip install homerun-csRNA
```

The PyPI distribution is named `homerun-csRNA`; Python package indexes treat
project names case-insensitively, so `homerun-csrna` is equivalent. The
installed command and import package are both named `homerun`. The unrelated
name `homerun` is not this project's PyPI distribution.

pip installs the Python package only. The external tools must already be on your `PATH`. The easiest way is a dedicated conda environment:

```bash
conda create -n homerun-tools -c bioconda homer star hisat2 samtools skewer
```
<!-- TODO: confirm exact tool list and any minimum versions -->

## From source (git clone)

```bash
git clone https://github.com/NguyenThomas986/homerun.git
cd homerun
pip install -e .
```
<!-- TODO: on Kamiak the pipeline is run via PYTHONPATH + `python -m` rather than `pip install -e .`. Confirm which method to document here, and the exact module name (homerun vs csrnaseq). -->

## Requirements

- Python >= 3.9
- A SLURM-based HPC cluster only when using `submit_array.sh`; direct Python
  execution does not require SLURM
- External tools: HOMER, STAR or HISAT2, and skewer for paired-end total RNA
<!-- TODO: confirm minimum tool versions -->
