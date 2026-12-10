# HOMERun v1.1.3 release notes

HOMERun v1.1.3 is a maintenance release focused on reference validation,
release documentation, and clearer reporting. It does not change the core
csRNA-seq analysis stages or their output formats.

## Highlights

- HOMERun now validates complete STAR/HISAT2 indexes and the HOMER genome or
  genome FASTA required by the selected stages.
- The SLURM controller runs the new read-only `--validate-references` preflight
  before submitting any job, preventing long runs from failing because of an
  invalid reference path or index layout.
- Optional GTF input is validated when RIT/RIE is selected; RIT/RIE remains
  optional and is skipped when no GTF is configured.
- New reference-setup documentation covers STAR, HISAT2, installed HOMER
  genomes, custom FASTA genomes, and assembly consistency.
- New resource guidance records the shipped SLURM requests and explains how to
  collect pilot measurements instead of presenting unmeasured performance
  claims.
- HTML and PDF reports now warn that nucleotide-frequency Y-axis ranges are
  automatically scaled and can differ between samples.
- Installation documentation uses the verified distribution names:
  `pip install homerun-csRNA` for PyPI and
  `conda install -c bioconda homerun-csrna` for Bioconda.
- Academic citation metadata is now provided in `CITATION.cff`.

## Validation added

- Tests cover missing and incomplete STAR/HISAT2 indexes, genome FASTA input,
  installed HOMER genomes, optional GTF validation, stage-aware validation,
  and submission-node preflight ordering.
- Report tests cover nucleotide-frequency axis-scaling notes.

## Compatibility

- Python requirement: 3.9 or newer.
- Supported packaged platform: POSIX/Linux.
- External tools remain HOMER, STAR or HISAT2, and skewer when paired-end total
  RNA libraries are processed.
- No BAM, bigWig, or database schema migration is introduced by this release.

## Package publication names

- PyPI distribution: `homerun-csRNA`
- Bioconda package: `homerun-csrna`
- Command and Python import package: `homerun`

Full comparison:
https://github.com/NguyenThomas986/homerun/compare/v1.1.2...v1.1.3
