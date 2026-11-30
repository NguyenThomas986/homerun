# Reference Setup

HOMERun uses two independent representations of the same genome assembly:

- `--genome-index` is the pre-built index used by the selected aligner. STAR
  expects a genome directory; HISAT2 expects an index prefix.
- `--genome` is the genome understood by HOMER. It may be an installed HOMER
  genome name such as `hg38` or `mm10`, or a readable genome FASTA path.

Every reference used in one run must describe the same assembly. Do not, for
example, combine a GRCh38/hg38 STAR index with a GRCh37/hg19 HOMER genome or
GTF. Chromosome names must also be compatible (`chr1` versus `1` mismatches can
break annotation and other downstream comparisons).

HOMERun validates the references required by the selected pipeline stages
before work begins. You can run the same preflight explicitly with
`homerun ... --validate-references`; the SLURM controller runs it before its
first `sbatch` call.

## Download FASTA and GTF files

Download a genome FASTA and gene annotation GTF from a single provider and
assembly release, such as UCSC, Ensembl, or GENCODE. Record the provider,
release, assembly, and checksums with the project. Decompress the files before
building indexes if the selected tool does not accept the compressed form.

The examples below use these placeholders:

```bash
FASTA=/references/hg38/hg38.fa
GTF=/references/hg38/hg38.annotation.gtf
```

Replace both paths with files for the same assembly. The GTF is used while
building a splice-aware STAR index and may also be passed to HOMERun with
`--gtf` to enable RIT/RIE analysis.

## Build a STAR index

Create an empty output directory, then run STAR's genome-generation mode:

```bash
STAR_INDEX=/references/hg38/STARIndex
mkdir -p "$STAR_INDEX"

STAR \
  --runMode genomeGenerate \
  --runThreadN 16 \
  --genomeDir "$STAR_INDEX" \
  --genomeFastaFiles "$FASTA" \
  --sjdbGTFfile "$GTF" \
  --sjdbOverhang 99
```

Set `--sjdbOverhang` to the maximum read length minus one (for example, `99`
for 100 nt reads). STAR can build an index without a GTF, but including the
matching annotation is recommended for splice-aware alignment. Pass the
directory—not the FASTA or an individual index file—to HOMERun:

```bash
--aligner star --genome-index /references/hg38/STARIndex
```

See the [STAR manual](https://github.com/alexdobin/STAR/blob/master/doc/STARmanual.pdf)
for memory, disk, and advanced index-generation options.

## Build a HISAT2 index

Choose an output prefix and build the index from the same FASTA:

```bash
mkdir -p /references/hg38/hisat2
hisat2-build -p 16 "$FASTA" /references/hg38/hisat2/hg38
```

This creates files such as `hg38.1.ht2` through `hg38.8.ht2` (or `.ht2l` for
a large index). Pass the shared prefix, without a numbered suffix, to HOMERun:

```bash
--aligner hisat2 --genome-index /references/hg38/hisat2/hg38
```

See the [HISAT2 manual](https://daehwankimlab.github.io/hisat2/manual/)
for index-building options.

## Install a standard HOMER genome

HOMER software packages do not necessarily include genome data. List the
available and installed packages, then install the required genome into the
same HOMER installation used by the pipeline:

```bash
perl /path/to/homer/configureHomer.pl -list
perl /path/to/homer/configureHomer.pl -install hg38
```

For mouse mm10, use:

```bash
perl /path/to/homer/configureHomer.pl -install mm10
```

If `configureHomer.pl` is on `PATH`, the `perl /path/to/homer/` prefix can be
omitted. On a cluster, install into the HOMER/Conda environment that compute
nodes activate, and ensure the location is writable during installation.
After installation, use the package name as `--genome hg38` or
`--genome mm10`. The name is passed to HOMER; it is not an aligner index.

## Prepare a custom HOMER genome

HOMERun also supports a readable FASTA path as `--genome`. This is useful for
basic sequence access, but a named custom HOMER genome is recommended when
annotation-aware HOMER commands are needed. Load the same FASTA and GTF used
for the aligner index:

```bash
loadGenome.pl \
  -name my_assembly \
  -org null \
  -fasta /references/my_assembly/genome.fa \
  -gtf /references/my_assembly/annotation.gtf
```

Use a supported HOMER organism instead of `null` when appropriate. The genome
name must be unique; HOMER will explain when `-force` is required to replace
an existing definition. Then pass `--genome my_assembly`. See the
[HOMER custom genome documentation](http://homer.ucsd.edu/homer/introduction/update.html)
for organism, identifier, and promoter-set options.

## Complete examples

Human hg38 with STAR and an installed HOMER hg38 package:

```bash
homerun \
  --project /data/my_human_project \
  --aligner star \
  --genome-index /references/hg38/STARIndex \
  --genome hg38 \
  --gtf /references/hg38/hg38.annotation.gtf
```

Mouse mm10 with HISAT2 and an installed HOMER mm10 package:

```bash
homerun \
  --project /data/my_mouse_project \
  --aligner hisat2 \
  --genome-index /references/mm10/hisat2/mm10 \
  --genome mm10 \
  --gtf /references/mm10/mm10.annotation.gtf
```

For SLURM, provide the same values to `submit_array.sh`; pass `--gtf` after
the `--` separator as shown in the [SLURM guide](slurm.md).

!!! warning
    Keep the aligner index, HOMER genome (or FASTA), and optional GTF on the
    same assembly. HOMERun validates paths and index structure, but it cannot
    prove that independently downloaded references are biologically compatible.
