"""Stage-aware validation for pipeline references."""
from __future__ import annotations

import os
import shutil
from pathlib import Path


STAR_REQUIRED_FILES = (
    "Genome", "SA", "SAindex", "chrLength.txt", "chrName.txt",
    "chrNameLength.txt", "chrStart.txt", "genomeParameters.txt",
)

HOMER_STEPS = frozenset({"tagdirs", "tss"})


def validate_aligner_index(cfg, *, allow_star_download: bool = False) -> None:
    """Validate the complete index shape expected by the selected aligner."""
    if cfg.aligner not in ("star", "hisat2"):
        raise ValueError(
            f"--aligner must be 'star' or 'hisat2', got '{cfg.aligner}'."
        )
    if not cfg.genome_index:
        kind = "STAR genome directory" if cfg.aligner == "star" else "HISAT2 index prefix"
        raise ValueError(
            f"--genome-index is required for the align step. Provide a {kind} "
            "built from the same assembly as --genome."
        )

    index = Path(cfg.genome_index).expanduser()
    if cfg.aligner == "star":
        if allow_star_download and cfg.starindex_url and not index.is_dir():
            return
        if not index.is_dir():
            raise ValueError(
                f"STAR genome index directory not found: '{index}'. Build it with "
                "`STAR --runMode genomeGenerate ... --genomeDir <directory>` and "
                "pass that directory to --genome-index."
            )
        missing = [name for name in STAR_REQUIRED_FILES if not (index / name).is_file()]
        if missing:
            raise ValueError(
                f"Incomplete STAR genome index at '{index}'; missing required "
                f"file(s): {', '.join(missing)}. Rebuild it with "
                "`STAR --runMode genomeGenerate`."
            )
        return

    if index.is_dir():
        raise ValueError(
            f"HISAT2 --genome-index must be an index prefix, not a directory: "
            f"'{index}'. For genome.1.ht2 through genome.8.ht2, pass the prefix "
            "ending in /genome."
        )
    regular = [index.parent / f"{index.name}.{number}.ht2" for number in range(1, 9)]
    large = [index.parent / f"{index.name}.{number}.ht2l" for number in range(1, 9)]
    if not all(path.is_file() for path in regular) and not all(path.is_file() for path in large):
        present = [path.name for path in (*regular, *large) if path.is_file()]
        detail = f" Found only: {', '.join(present)}." if present else ""
        raise ValueError(
            f"Complete HISAT2 index files were not found for prefix '{index}'. "
            "Expected .1.ht2 through .8.ht2 (or .ht2l). Build them with "
            f"`hisat2-build <genome.fa> {index}`.{detail}"
        )


def _validate_fasta(path: Path) -> None:
    if not path.is_file():
        raise ValueError(f"Genome FASTA does not exist or is not a file: '{path}'.")
    if path.stat().st_size == 0:
        raise ValueError(f"Genome FASTA is empty: '{path}'.")
    try:
        with path.open("rt", encoding="utf-8") as handle:
            first = next((line.strip() for line in handle if line.strip()), "")
    except (OSError, UnicodeError) as exc:
        raise ValueError(f"Genome FASTA is not readable: '{path}' ({exc}).") from exc
    if not first.startswith(">"):
        raise ValueError(
            f"Genome file '{path}' is not valid FASTA: the first non-empty "
            "line must start with '>'."
        )


def _homer_roots() -> list[Path]:
    roots: list[Path] = []
    homer_home = os.getenv("HOMER_HOME")
    conda_prefix = os.getenv("CONDA_PREFIX")
    if homer_home:
        roots.append(Path(homer_home))
    if conda_prefix:
        roots.append(Path(conda_prefix) / "share" / "homer")
    for command in ("homerTools", "configureHomer.pl"):
        executable = shutil.which(command)
        if executable:
            resolved = Path(executable).resolve()
            roots.extend((resolved.parent.parent, resolved.parent))
    unique = []
    for root in roots:
        if root not in unique:
            unique.append(root)
    return unique


def validate_homer_genome(cfg) -> None:
    """Accept a valid FASTA path or a named genome in the active HOMER tree."""
    if not cfg.genome:
        raise ValueError(
            "--genome is required for HOMER-dependent steps. Install a genome "
            "with `perl /path/to/homer/configureHomer.pl -install hg38` (replace "
            "hg38 as needed), or pass a readable genome FASTA path."
        )

    genome_path = Path(cfg.genome).expanduser()
    looks_like_path = genome_path.exists() or genome_path.is_absolute() or any(
        separator in cfg.genome for separator in (os.sep, os.altsep) if separator
    ) or genome_path.suffix.lower() in {".fa", ".fasta", ".fna"}
    if looks_like_path:
        _validate_fasta(genome_path)
        return

    checked = []
    for root in _homer_roots():
        genome_dir = root / "data" / "genomes" / cfg.genome
        checked.append(genome_dir)
        if genome_dir.is_dir() and any(genome_dir.iterdir()):
            return

    locations = ", ".join(str(path) for path in checked) or "no HOMER installation was found"
    raise ValueError(
        f"HOMER genome '{cfg.genome}' is not installed in the active HOMER "
        f"installation ({locations}). Install it with `perl /path/to/homer/"
        f"configureHomer.pl -install {cfg.genome}`, or pass a readable genome "
        "FASTA path to --genome."
    )


def validate_gtf(cfg) -> None:
    if not cfg.gtf:
        return
    path = Path(cfg.gtf).expanduser()
    if not path.is_file() or path.stat().st_size == 0:
        raise ValueError(
            f"--gtf is set to '{path}', but it is missing, empty, or not a "
            "file. Provide a readable GTF from the same assembly as --genome."
        )


def validate_references(cfg, steps, step_order, *, allow_star_download=False) -> None:
    """Validate only references consumed by the selected pipeline stages."""
    selected = set(step_order if not steps else steps)
    if "align" in selected:
        validate_aligner_index(cfg, allow_star_download=allow_star_download)
    if selected & HOMER_STEPS or ("ritrie" in selected and cfg.gtf):
        validate_homer_genome(cfg)
    if "ritrie" in selected:
        validate_gtf(cfg)
