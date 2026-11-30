# Computational Resources

Resource requirements vary with genome size, read length, sequencing depth,
sample count, aligner, shared-filesystem performance, and cluster policy. Start
with the shipped SLURM requests, run a representative pilot sample, and adjust
from scheduler accounting rather than treating these values as guarantees.

## Current SLURM requests

These are the requests in the repository's worker scripts:

| Stage | Array unit | CPUs | Memory | Wall time |
| --- | --- | ---: | ---: | ---: |
| Prepare | project | 1 | 1 GB | 2 hours |
| Trim + align | R1/leaf run | 8 | 32 GB | 8 hours |
| Tag directories | R1/leaf run | 4 | 5 GB | 4 hours |
| TSS/TSR calling | species/sample group | 8 | 64 GB | 4 hours |
| BedGraphs | species/sample group | 4 | 5 GB | 2 hours |
| Collect/QC/report | project | 4 | 15 GB | 1 hour |

These values are scheduler limits, not measured consumption. This repository
does not contain a controlled benchmark dataset or benchmark results, so
HOMERun does not claim a measured runtime, peak-memory value, or disk multiplier.

The Python configuration defaults to 20 threads for a direct run. In a SLURM
worker it instead uses `SLURM_CPUS_PER_TASK` unless `--threads` or
`CSRNA_THREADS` overrides it. The shipped workers therefore use the CPU counts
shown above.

## Starting recommendations

Use sequencing depth per leaf run and the number of leaf runs/groups as the
primary sizing signals:

| Dataset | Practical starting point |
| --- | --- |
| Small | Up to about 10 leaf runs at modest depth: begin with the shipped CPU, memory, wall-time, and concurrency settings. |
| Medium | Tens of leaf runs or deeper libraries: keep 8 alignment/TSS CPUs, watch peak memory and elapsed time from a pilot, and lower concurrency if aggregate memory or filesystem load is high. |
| Large | Many tens of leaf runs, very deep libraries, or a large/non-model genome: pilot first; request longer wall time and more memory only where accounting shows pressure, and coordinate array concurrency with cluster administrators. |

These categories are planning labels, not benchmark thresholds. A deeply
sequenced single sample can need more resources than many shallow samples, and
a larger genome can raise index, alignment, HOMER, and temporary-file costs.

## Estimate runtime from a pilot

Run one representative leaf and one representative species/sample group, then
record elapsed time with your cluster's accounting tool (for example,
`sacct -j JOB_ID --format=JobID,Elapsed,MaxRSS,AllocCPUS`). Estimate the array
waves on the critical path as:

```text
align waves   = ceil(number of leaf runs / throttle)
tagdir waves  = ceil(number of leaf runs / throttle)
tss waves     = ceil(number of groups / tss-throttle)
bedGraph waves = ceil(number of groups / throttle)
```

An initial wall-clock estimate is preparation plus alignment waves plus tag
directory waves plus the slower of the TSS and bedGraph branches, then collect.
Multiply each wave count by the measured pilot duration for that stage and add
queue wait separately. This is more reliable than a universal runtime claim.

## Estimate disk space

Plan for more than the compressed input FASTQ size. During a run, HOMERun can
retain all of the following at once:

- raw and trimmed reads;
- uncompressed SAM alignments;
- individual and combined HOMER TagDirs;
- bedGraphs, TSS/TSR output, QC figures, workbooks, and reports;
- the shared STAR or HISAT2 index and HOMER genome outside the project.

The expansion from compressed FASTQ to SAM depends strongly on read length,
mapping rate, multimapping, and aligner output, so no fixed multiplier is
documented. For a representative pilot, measure each category:

```bash
du -sh /path/to/project/*
du -sh /path/to/STARIndex
```

Use the pilot's disk per leaf/group, multiply by the planned sample count, and
add cluster-required safety headroom. `--cleanup-intermediates` can remove
per-species `Trimmed/` and `Aligned/` directories after QC has extracted their
summary data, but use it only when those intermediates are no longer needed.

## Concurrency and aggregate capacity

`submit_array.sh` allows up to 16 concurrent alignment, TagDir, and bedGraph
tasks by default, and up to 4 concurrent TSS tasks. At full concurrency, the
requested resources add together; for example, 16 alignment tasks request
128 CPU cores and 512 GB of memory across the cluster. These are distributed
array totals, not the requirements of one node.

Set concurrency with:

```bash
path/to/homerun/submit_array.sh \
  ... \
  --throttle 8 \
  --tss-throttle 2
```

Lower the throttles when the account, partition, or shared filesystem cannot
sustain the default aggregate load. Raising them can reduce wall-clock time
only when the scheduler and storage system have spare capacity.

## Configure CPU, memory, and time

- For direct runs, set worker threads with `--threads N` or
  `CSRNA_THREADS=N`.
- For SLURM runs, the worker scripts inherit their CPU count through
  `SLURM_CPUS_PER_TASK`. To change CPU, memory, or wall time, edit the relevant
  `#SBATCH --cpus-per-task`, `--mem`, and `--time` lines in the `.sbatch`
  scripts for your cluster, then keep any explicit `--threads` value at or
  below the requested CPUs.
- Pass Python options through the controller after `--`, for example
  `-- --threads 8`. The controller's `--throttle` and `--tss-throttle` options
  change concurrency, not per-task resources.

After a pilot, compare `MaxRSS` with requested memory and `Elapsed` with the
wall-time limit. Increase requests for jobs that approach a limit; reduce
substantially over-requested values where cluster policy rewards accurate
sizing.
