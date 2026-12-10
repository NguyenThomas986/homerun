# Changelog

All notable changes to HOMERun are documented in this file.

## [1.1.3] - Unreleased

### Added

- Stage-aware validation for STAR and HISAT2 indexes, HOMER genomes or genome
  FASTA files, and optional GTF annotations.
- A read-only `--validate-references` command used by the SLURM controller
  before it submits any jobs.
- Reference-setup and computational-resource documentation, including
  pilot-based runtime, memory, storage, and concurrency guidance.
- Automated tests for reference validation and report annotations.
- Nucleotide-frequency axis-scaling notes in HTML and PDF reports.
- `CITATION.cff` metadata for academic software citation.

### Changed

- Reference preparation now validates only the resources needed by the
  selected pipeline stages.
- STAR/HISAT2 index validation is centralized in the reference-validation
  module.
- Adapter documentation now makes the project-wide default and manual
  configuration requirements explicit.
- Installation documentation now uses the verified PyPI distribution name
  `homerun-csRNA` and Bioconda package name `homerun-csrna`.
- Documentation now consistently describes the existing default of four
  concurrent TSS array tasks.

### Fixed

- Invalid or incomplete genome references fail before pipeline execution or
  SLURM job submission with actionable error messages.
- Documentation no longer gives an incorrect Bioconda package name.

[1.1.3]: https://github.com/NguyenThomas986/homerun/compare/v1.1.2...v1.1.3
