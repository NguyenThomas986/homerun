"""Reference validation and pre-submission preflight tests."""
from __future__ import annotations

from pathlib import Path

import pytest

import homerun.references as references
from homerun.config import Config
from homerun.pipeline import STEP_ORDER, main
from homerun.references import (
    STAR_REQUIRED_FILES,
    validate_aligner_index,
    validate_homer_genome,
    validate_references,
)


def _star_index(path: Path) -> Path:
    path.mkdir()
    for name in STAR_REQUIRED_FILES:
        (path / name).write_text("index")
    return path


def _hisat2_index(prefix: Path, suffix: str = "ht2") -> Path:
    prefix.parent.mkdir(parents=True, exist_ok=True)
    for number in range(1, 9):
        (prefix.parent / f"{prefix.name}.{number}.{suffix}").write_text("index")
    return prefix


def test_missing_star_index_has_actionable_error(tmp_path):
    cfg = Config(
        project=tmp_path,
        aligner="star",
        genome_index=str(tmp_path / "missing-star"),
    )
    with pytest.raises(ValueError, match="STAR genome index directory not found"):
        validate_aligner_index(cfg)


def test_incomplete_star_index_lists_missing_files(tmp_path):
    index = tmp_path / "star"
    index.mkdir()
    (index / "SAindex").write_text("index")
    cfg = Config(project=tmp_path, aligner="star", genome_index=str(index))

    with pytest.raises(ValueError, match="Incomplete STAR genome index") as exc_info:
        validate_aligner_index(cfg)

    assert "Genome" in str(exc_info.value)
    assert "genomeParameters.txt" in str(exc_info.value)


def test_complete_star_index_is_valid(tmp_path):
    index = _star_index(tmp_path / "star")
    cfg = Config(project=tmp_path, aligner="star", genome_index=str(index))
    validate_aligner_index(cfg)


def test_hisat2_directory_is_rejected(tmp_path):
    index = tmp_path / "hisat2"
    index.mkdir()
    cfg = Config(project=tmp_path, aligner="hisat2", genome_index=str(index))
    with pytest.raises(ValueError, match="must be an index prefix"):
        validate_aligner_index(cfg)


def test_incomplete_hisat2_index_is_rejected(tmp_path):
    prefix = tmp_path / "hisat2" / "genome"
    prefix.parent.mkdir()
    (prefix.parent / "genome.1.ht2").write_text("index")
    cfg = Config(project=tmp_path, aligner="hisat2", genome_index=str(prefix))

    with pytest.raises(ValueError, match="Complete HISAT2 index files") as exc_info:
        validate_aligner_index(cfg)

    assert "genome.1.ht2" in str(exc_info.value)


@pytest.mark.parametrize("suffix", ["ht2", "ht2l"])
def test_complete_hisat2_index_is_valid(tmp_path, suffix):
    prefix = _hisat2_index(tmp_path / suffix / "genome", suffix)
    cfg = Config(project=tmp_path, aligner="hisat2", genome_index=str(prefix))
    validate_aligner_index(cfg)


def test_valid_genome_fasta_is_accepted(tmp_path):
    fasta = tmp_path / "genome.fa"
    fasta.write_text(">chr1\nACGT\n")
    validate_homer_genome(Config(project=tmp_path, genome=str(fasta)))


def test_invalid_genome_fasta_is_rejected(tmp_path):
    fasta = tmp_path / "genome.fa"
    fasta.write_text("chr1\nACGT\n")
    with pytest.raises(ValueError, match="not valid FASTA"):
        validate_homer_genome(Config(project=tmp_path, genome=str(fasta)))


def test_missing_genome_fasta_is_rejected_as_path(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    with pytest.raises(ValueError, match="Genome FASTA does not exist"):
        validate_homer_genome(Config(project=tmp_path, genome="missing.fa"))


def test_missing_named_homer_genome_has_install_command(tmp_path, monkeypatch):
    monkeypatch.setattr(references, "_homer_roots", lambda: [])
    with pytest.raises(ValueError, match="configureHomer.pl -install hg38"):
        validate_homer_genome(Config(project=tmp_path, genome="hg38"))


def test_installed_named_homer_genome_is_valid(tmp_path, monkeypatch):
    homer_root = tmp_path / "homer"
    genome_dir = homer_root / "data" / "genomes" / "hg38"
    genome_dir.mkdir(parents=True)
    (genome_dir / "genome.fa").write_text(">chr1\nACGT\n")
    monkeypatch.setattr(references, "_homer_roots", lambda: [homer_root])

    validate_homer_genome(Config(project=tmp_path, genome="hg38"))


def test_partial_trim_run_does_not_require_references(tmp_path):
    validate_references(Config(project=tmp_path), ["trim"], STEP_ORDER)


def test_qc_and_report_do_not_require_references(tmp_path):
    validate_references(Config(project=tmp_path), ["qc", "report"], STEP_ORDER)


def test_ritrie_without_gtf_does_not_require_homer_genome(tmp_path):
    validate_references(Config(project=tmp_path), ["ritrie"], STEP_ORDER)


def test_ritrie_rejects_missing_gtf_when_configured(tmp_path):
    fasta = tmp_path / "genome.fa"
    fasta.write_text(">chr1\nACGT\n")
    cfg = Config(
        project=tmp_path,
        genome=str(fasta),
        gtf=str(tmp_path / "missing.gtf"),
    )
    with pytest.raises(ValueError, match="missing, empty, or not a file"):
        validate_references(cfg, ["ritrie"], STEP_ORDER)


def test_cli_preflight_failure_does_not_run_pipeline(tmp_path, monkeypatch, capsys):
    called = False

    def unexpected_run(*args, **kwargs):
        nonlocal called
        called = True

    monkeypatch.setattr("homerun.pipeline.run_pipeline", unexpected_run)
    rc = main([
        "--project", str(tmp_path),
        "--steps", "align",
        "--genome-index", str(tmp_path / "missing"),
        "--validate-references",
    ])

    assert rc == 1
    assert called is False
    assert "Reference validation failed" in capsys.readouterr().err


def test_slurm_controller_validates_before_first_submission():
    script = (Path(__file__).resolve().parent.parent / "submit_array.sh").read_text(
        encoding="utf-8"
    )
    validation = script.index("--validate-references")
    first_submission = script.index("PREP=$(sbatch")
    assert validation < first_submission
