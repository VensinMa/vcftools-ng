# vcftools-ng

[Quick start](README.md) | [Detailed English](TECHNICAL_REFERENCE.md) | [详细中文](TECHNICAL_REFERENCE.zh-CN.md)

Experimental high-performance, output-compatible successor to VCFtools 0.1.17.

**[v1.0.2 — CPU Budgets and Parallel BGZF Scans](https://github.com/VensinMa/vcftools-ng/releases/tag/v1.0.2)**

Leave `--threads` unset to share CPUs automatically, or use `--threads N`
to cap CPU use for the command and its children. For a lone job with the
same available budget, both modes use the same rules to choose readers
and shards. Eligible whole-file BGZF VCF scans can run in parallel without
building an index.

[Release notes](docs/releases/v1.0.2.md) · [Technical record](docs/versions/v1.0.2.md) ·
[EPYC release report](benchmarks/results/v102-20261231/README.zh-CN.md) (Chinese)

The release report covers the 412-sample, 11,230,392-record recode across
four input scenarios. The [thread survey](benchmarks/results/threads-20261229/README.zh-CN.md)
and [count startup study](benchmarks/results/count-startup-20261231/README.zh-CN.md)
used separate `1.0.2-dev` builds. Their results are archived under the
original executable digests.

## Previous release · v1.0.1 full-data validation

The dual AMD EPYC 7A23 server has 96 cores and 192 logical CPUs. Seven filters
retained 5,425,725 of 11,230,392 records for 412 samples. All 144 uncompressed
VCF outputs, including INFO fields, matched VCFtools 0.1.17 byte for byte.
Each row covers the default and eleven explicit thread budgets. We measured
each Original format once and each v1.0.1 setting three times.

| Input | Original s | Default s | Speedup | Best explicit | Explicit s | Default gap | CPU | Peak MiB |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| BGZF + TBI | 3551.19 | 28.81 | 123.26× | 32 | 28.35 | +1.6% | 1440% | 948 |
| BGZF without a sidecar | 3551.19 | 142.04 | 25.00× | 48 | 136.33 | +4.2% | 478% | 945 |
| Plain VCF | 3295.74 | 33.31 | 98.94× | 32 | 32.78 | +1.6% | 744% | 867 |
| BCF | 3192.17 | 33.60 | 95.00× | 96 | 33.38 | +0.7% | 1726% | 131 |

Time and CPU use are medians. One logical CPU corresponds to 100%. Peak
memory is the largest observed RSS. The default gap compares elapsed time
without `--threads` to the fastest explicit setting. Times include writes to
tmpfs and any CSI construction. File verification and durable storage are
outside the timed interval.
[All settings](benchmarks/results/v101-20261227/qualification/summary.tsv) · [Interactive report](benchmarks/results/v101-20261227/report.html)

We also checked unfiltered `--counts` on all 83,955,466 records across two
157-sample files. Recoding and sample selection used 23,000 records per file.
All [12 header comparisons](benchmarks/results/v101-20261227/header-regression.tsv) passed.
Since v1.0.1, VCF recodes with `--keep` or `--remove` preserve `##FILTER`
declaration order from the text input.

> **[Development performance baseline](docs/server-baseline.zh-CN.md)** (in Chinese)
>
> Development comparisons use the same inputs and options on a dual-socket
> AMD EPYC 7A23 server. We record each build’s automatic budget and compare
> matching explicit requests. Historical timings and speedups below come
> from the Intel Core i9-14900KF workstation.

v0.14.2 retains v0.14.1's immutable capability planner and exact scientific
contract while fixing release-build I/O regressions. The portable archive now
uses private libdeflate 1.25 with HTSlib 1.24, BCF receives a format-aware
strict decode/compute budget, and Plain VCF maps only cacheable inputs up to
8 GiB; larger files use bounded aligned `pread` workers. A same-host portable
A/B completed 81/81 exact output gates across v0.13.0, v0.14.1, and v0.14.2.
Relative to v0.14.1, measured gains reached 1.67x for BGZF, 1.35x for Plain
VCF, and 1.99x for BCF on the locked complete-data workload.

v0.13.1 extends the exact direct-text engine to position inclusion/exclusion,
selected-sample counts and recode, window pi, Tajima's D, and site/window FST.
Plain VCF now uses adaptive read-only zero-copy ranges for multi-thread work
and for I/O-dominated one-thread selection. A locked 230,000-record matrix
passed 225/225 byte gates and measured 8.17x-29.21x speedup over Original at
32 threads across W03-W10; the complete 23,000-record gate passed 285/285,
including an independent GATK multiallelic FST workload.

v0.13.0 adds transactional scientific
outputs, hardened logging and resource limits, and disk-safe BGZF VCF output
by default. The ordered pipeline now compiles immutable per-run execution
decisions once, shares one DP/filter sample pass, commits VCF text in batch
blobs, reuses per-worker BGZF compression state, and keeps Plain VCF worker
descriptors open across aligned ranges. Text input receives an adaptive
input-heavy share of the strict total thread budget. The portable build is
locked to bcftools 1.24 and HTSlib 1.24. Its complete first-repeat full-data
release gate passed 108/108 configurations. The published v0.13.0 benchmark
uses this validated first repeat only; incomplete follow-up records are
excluded from all reported timings.

Scientific artifacts are now written beside their destination under private
staging names, checked through flush and close, and published only after every
requested output completes. A failed run removes staged files and preserves
pre-existing destination files. Log-mirror failures disable only the file
mirror, while stderr and scientific output continue. Floating-point options
reject NaN and infinity. Both automatic and explicit CPU budgets respect
scheduler, affinity, cgroup and hardware limits. Stage planning also respects
the file-descriptor ceiling.

v0.12.4 generates `PREFIX.log` by default and records the complete command,
inputs, outputs, filters, thread allocation, resources, CSI/TBI validation,
adaptive index decision and reason, timing, warnings, and final status.
`--log-file FILE` selects a custom path and `--no-log-file` disables only the
file. Scientific stdout remains byte-clean.

The comprehensive colored terminal manual introduced in v0.12.3 remains
available through `vcftools-ng --help`, including every supported option,
examples, output suffixes, combination rules, and adaptive backend behavior.

The full 11,230,392-record release matrix passed in four representative input
scenarios at 1/2/4/8/16/32 threads. All 120 vcftools-ng outputs (five repeats
per configuration) were byte-identical to the retained VCFtools 0.1.17
goldens. The hash-locked Original timings and goldens from v0.12.1 were reused;
Original was not rerun for v0.12.2. v0.12.4 does not change scientific
filtering, statistics, input scheduling, or output bytes, so it inherits this
hash-locked release matrix without relabeling it as a new benchmark. Its
logging-enabled 2.3-million-record development gate separately passed all 18
three-scenario/thread combinations byte-for-byte.

The current implementation uses adaptive ordered input shards and a bounded,
order-preserving pipeline. Plain VCF streams at 1–2 threads and uses aligned
byte ranges at 3+ threads. Full-file BGZF recode streams at one thread.
From two threads, eligible scans can reuse a validated index or split
a local BGZF file into block ranges. The general pipeline can still build
an index when needed. Full-file BCF recode streams even when CSI exists.
Selective BGZF/BCF queries can reuse or build an index.
The indexed text path uses index counts to estimate the amount of plain VCF
output. When available, the estimated record count and the number of samples
give a target of 262,144 genotype cells per window, with the row estimate
clamped to 256–8,192. The shard target also accounts for the thread count
and the number of contigs. When the size estimate adds windows, their
first allocation reserves up to 4 MiB. Otherwise each string grows on demand. The estimates do not determine which rows
are read. Each contig retains an open final interval.

With the automatic input backend, eligible whole-file VCF recodes to
plain VCF use at most 32 readers, preferably on one NUMA node. Both
automatic and explicit CPU limits follow this rule. It excludes selected
sites, subsets of samples and compressed output. Plain VCF counts size
their reader pool according to the input size. The log distinguishes `Effective threads` from
`Text CPUs on one NUMA node` and `Input threads`.

The general pipeline overlaps up to three batches. For a compressed BCF
stream with genotype filters and only plain VCF output, one CPU processes
records serially. With two or three CPUs the caller reads one batch, shares
filtering and formatting with the other workers and commits in order.
A batch of up to 16 records runs on the caller. At four to seven CPUs the
reader decompresses directly, leaving more workers for filtering. The
parallel decompression pool starts at eight CPUs. This workload reaches
its stage limit at 24 CPUs, including the reader, caller, five decompressors,
an HTSlib coordinator and 16 compute workers. A larger requested CPU
allowance remains visible in the log. On Linux, before HTSlib starts its
workers, a stream whose CPU mask spans multiple NUMA nodes can release
surplus CPUs and use 24 distinct physical cores on one node. The change is
limited to its existing allocation. An external placement policy, missing
topology, unavailable coordination or insufficient local cores leave the
startup allocation in effect. The process logs the narrower mask separately
from the startup budget. No memory policy is applied.

BCF-to-VCF conversion copies unchanged spans of formatted text in order.
The compatibility rules for generic string padding and missing alleles
still apply in that order. This avoids repeatedly shifting the same bytes
on wide records.

For eligible biallelic diploid site statistics with GT and DP first,
one or two decimal digits before a colon take the short depth parser.
All other depth tokens go through the strict parser. Checked integer
sums and sums of squares provide both full-width and low-32-bit results.
A sum of at most 2^22 nonnegative signed 32-bit depths is exact in
binary64. Larger cohorts use the original scalar accumulation order.
For eligible site-local work, an adaptive fused path avoids `bcf1_t`
construction. It covers `--freq`, `--freq2`, `--counts`, `--missing-site`,
`--site-depth`, `--site-mean-depth`, and `--site-quality`; v0.13.0 also
applies the same direct kernel to Plain/BGZF VCF recode with
the common seven-filter workload. v0.13.1 adds direct position and sample
selection plus compact ordered pi, Tajima, and FST reductions. Plain VCF
workers can use aligned read-only mapped ranges for inputs up to 8 GiB.
Larger inputs normally use bounded aligned reads. A lone Linux count job
on non-rotational storage can spread readers over physical cores in
different L3 caches. On this dual 48-core host, large single-job counts
use at most 64 readers. Readers claim aligned shards as they finish and
reuse a buffer that grows for long records. It starts at 256 KiB through
32 GiB with at least eight readers, and 1 MiB otherwise. Without this placement,
whole-file counts with at least eight readers can use a mapping through
32 GiB if the cache probes pass. Above 32 GiB they use bounded reads.
Indexed BGZF workers
query ordered tabix regions. Recode and statistics can share one
scan, and all worker output is bounded and committed in exact input order.
v0.13.2 adds the complete ten-filter production path, cached DeepVariant/GATK
FORMAT parsers, FILTER/INFO/FT, integer pi range accumulation, bounded
no-index BGZF record batches, bitset LD, exact PCA SoA, and indexed BCF diff.
Unsupported filters, formats, and analyses automatically use the general
compatibility pipeline.

GT parsing is not restricted to the common `0/0`, `0/1`, `1/1`, `./.` and
phased examples. The real fixtures include leading partial missingness,
haploid `.`, phased calls, and multiallelic allele indices through 4; the
Original-locked synthetic gate also covers reverse heterozygotes, trailing
and phased partial missingness, called haploids, and multi-digit indices.
Polyploid GT remains outside statistical compatibility: genotype-semantic
commands reject it, while site-only filtering plus raw VCF recode preserves
the sample text without interpreting GT.

Exact `--site-depth` and `--site-mean-depth` retain Original VCFtools 0.1.17's
unsigned-32-bit wrapping and degenerate `-nan` formatting (OVI-013). The
explicit vcftools-ng extension `--corrected-depth-arithmetic` uses checked
64-bit sums instead and must be combined with one or both site-depth outputs.
Window pi, Tajima's D, window FST, and LD reject decreasing positions or a
chromosome that reappears after another segment; site-local filters and
statistics continue to preserve physical input order.

### Performance claim scope

Speedups are workload-specific. v0.13.1 adds separate locked measurements for
position/sample selection, window pi, Tajima's D, and FST; those results must
not be extrapolated to every input format or storage system. v0.13.2 adds
separate LD, exact PCA, indexed BCF diff, no-index BGZF, and fused-filter A/B
records; PCA gains are explicitly modest rather than presented as a broad
speedup. v0.14.1 adds same-source PGO A/B and a single-repeat complete-data
exact-recode matrix; those values are not multi-run means. Strict-budget
low-thread BCF remains record-decode limited and is reported as a compatibility
path rather than generalized scaling evidence. See the
[representative workload benchmark matrix](docs/benchmark-workload-matrix.md)
for the fixed development, release-candidate, and full-data evidence policy.

## Install (recommended)

The portable Linux x86_64 archive is ready to run after extraction. `bin`
contains only `vcftools-ng`; private bcftools support for automatic CSI
construction is kept under `libexec`. The v1.0.2 archive bundles bcftools
1.24, HTSlib 1.24 and the required non-glibc runtime libraries.

```bash
curl -LO https://github.com/VensinMa/vcftools-ng/releases/download/v1.0.2/vcftools-ng-v1.0.2-linux-x86_64.tar.gz
curl -LO https://github.com/VensinMa/vcftools-ng/releases/download/v1.0.2/vcftools-ng-v1.0.2-linux-x86_64.tar.gz.sha256
sha256sum -c vcftools-ng-v1.0.2-linux-x86_64.tar.gz.sha256
tar -xzf vcftools-ng-v1.0.2-linux-x86_64.tar.gz
./vcftools-ng-v1.0.2-linux-x86_64/bin/vcftools-ng --version
```

Verify the archive against the [v1.0.2 SHA-256 file](https://github.com/VensinMa/vcftools-ng/releases/download/v1.0.2/vcftools-ng-v1.0.2-linux-x86_64.tar.gz.sha256)
before extracting it.

The archive requires Linux x86_64 with glibc 2.17 or newer. It is built on a
CentOS 7-compatible manylinux2014 baseline and is tested in clean CentOS 7
and Ubuntu 20.04 containers. It therefore also covers newer CentOS Stream,
Rocky Linux, AlmaLinux, Ubuntu, and Debian releases on x86_64. No CMake,
compiler, Conda environment, system HTSlib, or system bcftools is required.
Keep the extracted `bin`, `lib`, and `libexec` directories together.

## Release evolution and recommended use

The table lists formal GitHub releases. Development-only versions remain in
the technical archive and do not compete with the current usage guidance.

| Release | Problem addressed | Key parameters or behavior | Recommended use |
|---|---|---|---|
| [v0.9.0](docs/versions/v0.9.0.md) | Established the first shared high-performance scan | Core site filters and statistics | Historical milestone |
| [v0.11.2](docs/releases/v0.11.2.md) | Expanded compatibility and parallel input coverage | Individual/population statistics, LD/PCA, conversion, diff, automatic CSI | Historical compatibility milestone |
| [v0.11.3](docs/releases/v0.11.3.md) | Removed low-core `--counts` regressions | Direct text-to-count fusion and adaptive input | Behavior is inherited by v0.13.0 |
| [v0.12.1](docs/releases/v0.12.1.md) | Removed repeated site parsing and scaled exact recode | Fused site outputs, `--recode-vcf-gz` | Request multiple compatible site outputs in one run |
| [v0.12.2](docs/releases/v0.12.2.md) | Replaced format-wide indexing with workload decisions | Adaptive `auto`; advanced `--input-backend`; removed `--no-auto-index` | Keep the default automatic backend |
| [v0.12.3](docs/releases/v0.12.3.md) | Replaced the minimal terminal help | `--help`, `NO_COLOR`, `CLICOLOR_FORCE` | Check `--help` for combinations and suffixes |
| [v0.12.4](docs/releases/v0.12.4.md) | Closed the missing run-log gap | Default `PREFIX.log`, `--log-file`, `--no-log-file` | Keep the default log for reproducibility |
| [v0.13.0](docs/releases/v0.13.0.md) | Prevented large plain-VCF I/O pressure and partial publication | Transactional output; `--recode` defaults to BGZF; `--recode-vcf`; strict thread budget | Inherited by later releases |
| [v0.13.1](docs/releases/v0.13.1.md) | Removed generic-pipeline overhead from common selection and population workloads | Direct positions/sample projection; pi/Tajima/FST reductions; adaptive zero-copy Plain VCF | Historical performance milestone |
| [v0.14.1](docs/releases/v0.14.1.md) | Unified exact capability decisions and reduced unnecessary decode/post-scan work | Immutable QueryPlan; on-demand FORMAT fields; contiguous LD; sample-major PCA; hardened boundaries | Inherited by v0.14.2 |
| [v0.14.2](docs/releases/v0.14.2.md) | Recovered portable BGZF/BCF performance and oversized Plain VCF efficiency | libdeflate 1.25; BCF-aware budget; mmap ≤8 GiB, aligned pread above it | Historical performance record |
| [v0.14.3](docs/releases/v0.14.3.md) | Fixed CPU oversubscription across input and compression pools | Shared Linux process-tree CPU limit | Historical release |
| [v1.0.0](docs/releases/v1.0.0.md) | Automatic CPU sharing, faster VCF and BCF reads | Full EPYC grid at automatic and explicit budgets | Historical release |
| [v1.0.1](docs/releases/v1.0.1.md) | VCF header order when selecting samples | Full EPYC grid and SNP/INDEL checks | Historical release |
| [v1.0.2](docs/releases/v1.0.2.md) | Consistent reader planning and parallel BGZF scans | Automatic CPU sharing and explicit limits for the same workload | Recommended release |

### CPU budgets

> **v1.0.2.** A single job with the same available
> budget now uses the same reader and shard sizing in both modes. Eligible
> whole-file text recodes to plain VCF stop at 32 readers. Mapped VCF
> counts below 256 MiB aim for 2 MiB per reader, with a limit of 8–48
> before applying the CPU and shard limits. On dual-socket Linux hosts
> a lone count can select CPUs near cached pages or read two sections
> concurrently without binding memory. See `Count cache node`,
> `Count shard bands`, `Count readers redirected` and `Input threads` in the log. Larger scans can
> use all physical cores. A full BGZF VCF
> scan can split at block boundaries without
> creating a CSI. Eligible large BGZF counts can use all SMT pairs with or
> without an index. With enough ranges, each reader starts on a distinct
> logical CPU for the first three ranges, then uses the job's CPU set.
> See `BGZF count startup CPUs` and `Reader affinity skips`.
> When a parallel text scan writes only BGZF VCF and
> spans two NUMA nodes, a wide pool can place output workers in proportion
> to the cores reserved on each node. `BGZF text output CPU targets` logs
> the planned capacity. Actual worker counts depend on the output volume.
> [Scheduling details](docs/architecture/adaptive-input-backends.md#reader-budgets-and-placement)
> · [Prerelease thread measurements](benchmarks/results/threads-20261229/README.zh-CN.md)
> · [Prerelease BGZF startup measurements](benchmarks/results/count-startup-20261231/README.zh-CN.md)

`--threads N` or `-t N` sets a ceiling of N CPUs, subject to scheduler,
affinity, cgroup and hardware limits. Linux checks the process's cgroup and
its visible ancestors at conventional v2 and v1 CPU mounts. A fractional
allowance is rounded up to the next CPU. Explicit requests can exceed 128.
The main process, compression workers and automatic bcftools children share
the ceiling. Workers waiting on I/O may overlap.

For sequential BCF site statistics, budgets of one to seven CPUs fuse
calculation and formatting. Regular files can prefetch one batch at two,
five, six or seven CPUs. From eight CPUs the parallel computation pipeline
uses at most 20 CPUs for this sequential input stage. The process budget
and indexed reader policy stay intact. If the scheduler has reserved CPUs
on several NUMA nodes for a regular file, it can release surplus reservations
and use 20 distinct cores on one node before starting the parallel workers.
It stays within the inherited CPU mask. The log reports `compute fused` when
the caller or reader performs the calculation. Complex genotypes and
stateful operations retain the general processing path.

Without `--threads`, v1.0.2 prefers physical cores on Linux
and normally caps the budget at 128 logical CPUs.
At startup it coordinates independent commands with the same effective UID,
inherited CPU mask and available budget before `-t`. This includes commands
from different shells. No launcher or memory binding is involved.

- Explicit jobs register their effective request. Other jobs can influence
  placement without reducing this request. Prefer free physical cores and a
  single NUMA node, then unused siblings, then the least busy logical CPUs.
  CPUs can overlap under contention. Default commands share the available
  capacity and always receive at least one CPU.
- A lone job too large for one node uses the fewest nodes that can accommodate
  it and splits its physical cores evenly, subject to the visible capacity of
  each node. For instance, a lone 64-thread job on two 48-core nodes normally
  uses 32 cores on each. For eligible text recodes to plain VCF, the
  allocator tries to keep 32 readers together on one node. When other
  commands are present, it favors compact allocations.
- Default jobs divide the physical cores left after fixed reservations. When
  this leaves a default job at or below two thirds of an equal share across
  all jobs, idle SMT siblings can supplement its budget up to that share.
  If all CPUs are reserved, commands can still share CPU time.
- For fast indexed BGZF statistics and indexed BCF block statistics, a job
  spanning multiple NUMA nodes can distribute 32 or more readers across
  shared L3 caches. The main thread keeps the initial allocation. Each
  reader can run on any of the assigned CPUs sharing its cache. Cache
  groups are weighted by their available CPU counts. Missing topology,
  a single node or a request wider than the physical core count leaves
  the process-wide mask in place.
- With one default and one explicit request below the physical limit, both
  can use cache groups. When an eligible default indexed scan has at least
  32 CPUs and the remaining physical cores already span nodes, it fills out
  the allocation with equally available SMT siblings on the least represented
  of those nodes first. When a manual request spans at least two thirds
  but less than the full physical capacity, a default indexed scan starting
  alongside it or later can match its width. An elastic scan that started
  on its own can also narrow its reader allocation when the explicit job
  joins, then restore it after that job exits. This applies to two equal
  nodes with at least 64 physical cores in total and a full SMT2 allocation.
  On two 48-core nodes a manual 88-thread job can get 44 cores per node.
  A default scan can then use four free cores and 40 idle siblings per node.
  The processes share physical cores while using distinct logical CPUs.
- Otherwise a default job joining existing peers uses the common process
  mask. Explicit requests spanning nodes can still use cache groups until
  the sum of explicit budgets fills the physical allocation. Only default jobs park
  readers between shards. Long scans can replace the initial cache groups
  with a shared, narrower reservation as other jobs arrive. Readers can
  return to their original groups when the full reservation is restored.
  Late arrivals can keep room to grow within the initial CPU allocation.
  Output order and the memory policy stay unchanged.
- Default jobs normally allow 3 ms from the start of allocation to discover
  simultaneous commands, including file inspection. Mapped plain counts use
  2 ms and can skip the remaining wait when they need at most half the cores.
  A short unindexed BGZF count can use a 1 ms window and check again after
  planning block ranges. With peers, jobs poll about every 0.5 ms and allow
  8 ms after an arrival, or 4.5 ms if a job already held a reservation.
  The deadline is 18 ms from the start of allocation. A simultaneous group
  of default jobs can stop waiting once a peer has reserved its CPUs.
  Manual jobs skip this delay. Both modes use a
  12 ms retry deadline for the startup placement lock. Long indexed scans
  check reader limits at output boundaries at least 4 ms apart. These are
  retry intervals. Scheduling can add latency, particularly for short scans.
- Coordination is advisory. Linux open-file-description locks on a zero-byte
  per-user file in the private runtime directory or shared memory disappear
  when a process exits, including on SIGKILL. The file contains no sample
  names, paths or PIDs. Each group has 256 registration slots. If all slots
  are taken or coordination is unavailable, the job uses local planning.
  Existing `compact` or `balanced` overrides bypass the group. The program
  never rewrites another process's CPU affinity.
- `CPU group jobs` and `CPU group explicit` describe the startup snapshot.
  `Auto peers` counts default jobs including this one. `CPU allocation` is the
  initial mask. `Reader cache groups` reports the number of L3 groups when
  used. `Adaptive readers min` reports the lowest reader admission limit.
  `Reader CPU changes` counts revisions of advisory reservations.
  `Reader affinity skips` counts failed or skipped
  attempts to apply a change, including external restrictions.

v1.0.2 can automatically use all visible logical CPUs, up to
192, only when all of the following conditions hold.

- Linux startup coordination succeeds and this process is alone in its group.
- The allocation covers the entire visible mask of 64–192 logical CPUs.
  Each visible core exposes both hardware threads (SMT2). A single socket
  also qualifies.
- The input is a regular BGZF VCF on non-rotational storage, with or without an index.
  Its compressed size is at least 64 MiB per visible logical CPU.
- The automatic input backend can use its fused parser. The only analysis
  is `--counts` across all samples with no region restrictions or frequency,
  genotype or depth filters.

The log records `Automatic SMT: large BGZF counts` when this exception
applies. Check `Effective threads` when comparing runs. The fastest setting
depends on the host and workload.

### Recommended parameters

- Leave `--input-backend auto` unchanged. Eligible whole-chromosome `--chr`
  site statistics can use the fast BGZF parser. With an existing BCF index
  and at least four threads, independent site statistics can decode, compute
  and format ordered blocks in parallel. Streaming, coordinate filters and
  analyses with cross-site state retain their general paths when needed.
- Default `--recode` and `--recode-vcf-gz` use sample projection for
  eligible indexed text VCFs. Supported layouts copy retained columns verbatim
  for 50% to 80% retention. Other cases use strict projection or the full
  parser. Compression workers remain part of the overall CPU budget.
- Use `--recode` for the default deterministic `.vcf.gz` result. Use
  `--recode-vcf` only when an uncompressed VCF is genuinely required.
- Add `--recode-INFO-all` when all input INFO annotations must be retained.
  Keep the default `PREFIX.log` unless file logging is intentionally disabled.

> **Storage-aware output recommendation**
>
> - On a high-performance SSD/NVMe server with ample free space, use
>   `--recode-vcf` if downstream tools require plain VCF. It avoids output
>   compression but writes a larger file. Storage throughput and CPU
>   availability affect which format finishes first.
> - On a conventional or slower HDD server, use the default `--recode` (or the
>   equivalent explicit `--recode-vcf-gz`) to write BGZF `.vcf.gz`. Prefer a
>   BGZF-compressed input with a valid TBI/CSI index as well. Reducing both
>   input and output bytes prevents large Plain VCF reads/writes from becoming
>   the HDD bottleneck.
>
> In the release workload, the same scientific result occupied 59.43 GB as
> Plain VCF and 10.20 GB as BGZF VCF. These are hardware-aware recommendations,
> not universal guarantees; shared storage, filesystem caching, compression
> ratio, and downstream access patterns can change the crossover point.

Filter thresholds are biological project decisions, not universal defaults.
The following seven-filter command is the performance-tested release workload:

```bash
vcftools-ng --gzvcf input.vcf.gz --threads 24 \
  --min-alleles 2 --max-alleles 2 --minGQ 10 --minQ 30 \
  --min-meanDP 7 --max-missing 0.9 --maf 0.1 \
  --recode --recode-INFO-all --out filtered
```

The result is `filtered.recode.vcf.gz` and the reproducibility record is
`filtered.log`. Compatible statistics should be combined to share one scan:

```bash
vcftools-ng --gzvcf input.vcf.gz --threads 24 \
  --freq --missing-site --site-mean-depth --out cohort
```

## Version records

Every development version has a local record of supported parameters,
compatibility fixtures, retained-record counts, byte-comparison results,
original/8-thread/16-thread benchmarks, speedups, CPU, RSS, and reproduction
commands where those measurements were recorded:

- [Version history](docs/VERSION_HISTORY.md)
- [Per-version archive and update policy](docs/versions/README.md)
- [Machine-readable benchmark table](docs/versions/benchmarks.tsv)
- [New-version record template](docs/versions/TEMPLATE.md)

## Compatibility contract

VCFtools 0.1.17 is the compatibility oracle. Development correctness and
performance are evaluated on a real 2,300,000-record subset: 100,000 records
from each of 23 chromosomes. Every supported output must pass `cmp` against
the original program. The v0.11.2 final input-backend matrix additionally ran
the complete 11,230,392-record dataset in seven input/index scenarios, with
original plus 1/2/4/8/16/32-thread vcftools-ng runs repeated five times. All
245 outputs were byte-identical. v0.11.3 then ran its unfiltered `--counts`
fast path on the standard 2,300,000-record subset in the same seven scenarios
at 1/2/4/8/16/32 threads. All 42 candidate outputs were byte-identical and
every candidate was faster than its scenario's original run. The final
11,230,392-record gate then reused the hash-validated five-run Original
oracles from v0.11.2 and ran v0.11.3 five times at every thread count:
210/210 new outputs were byte-identical and faster than Original.

v0.12.1 generated the retained Original oracles for BGZF VCF, Plain VCF, and
BCF. v0.12.2 hash-validated and reused those oracles and locked timings, then
ran the same seven-filter exact-recode workload in four representative
scenarios. All 120 outputs across five repeats and 1/2/4/8/16/32 threads
passed complete-file `cmp` and SHA validation.

### Supported parameter status

The command-line surface is divided into three evidence classes:

1. Original 0.1.17 parameters with byte-identical real-data gates and measured
   optimization;
2. Original parameters with exact output gates but limited standalone
   performance evidence (three of the four two-file diff outputs);
3. vcftools-ng-only execution/output extensions.

`--recode-vcf-gz` belongs to the third group: Original VCFtools 0.1.17 does
**not** provide this option. Conversely, `--freq2` and `--stdout` are Original
parameters and are included in the compatibility surface.

`--log-file` and `--no-log-file` are also vcftools-ng extensions. Original
generates `PREFIX.log` by default but does not provide these two controls.
v0.13.0 also adds `--recode-vcf` for explicitly writing
an uncompressed VCF after file-based `--recode` changed to BGZF by default.

The complete parameter-by-parameter matrix, performance evidence, input
coverage, compatibility boundaries, and intentionally inherited Original bugs
are documented in
[Parameter compatibility and optimization status](docs/parameter-compatibility.md).

This is not yet a complete replacement for every VCFtools option. A parameter
or interaction must not be treated as compatible until it has a differential
test. Existing gates validate documented real workloads, not the full
Cartesian product of every parameter and every input encoding.

Known Original defects are not hidden by the compatibility claim:

- exact BCF-to-VCF mode reproduces Original's malformed structured-header,
  missing-GT, and Character/String FORMAT bytes;
- Original corrupts BCF output when BCF input is combined with genotype
  masking, so vcftools-ng rejects that `--recode-bcf` combination;
- Original PCA is undefined/misaligned with missing genotypes, so exact PCA
  requires complete genotypes (`--max-missing 1`).

These behaviors and the intentionally preserved `--non-ref-af-any` and
partially missing diff quirks are detailed in the parameter matrix. A future
standards-correct mode must be explicit and must not silently alter
`--compat exact`.

The separate [Original VCFtools 0.1.17 known-issues ledger](docs/original-vcftools-0.1.17-known-issues.md)
keeps the trigger, observed output, policy, and regression evidence for every
confirmed defect or surprising legacy behavior.

## Command-line help

Run `vcftools-ng -h` or `vcftools-ng --help` for the complete terminal
reference. It includes quick examples, descriptions for every supported
parameter, output suffixes, combination rules, and the adaptive input/index
policy.

Interactive terminals use colored section headings, options, examples, and
warnings. Pipes and redirected output remain plain text:

```bash
vcftools-ng --help
vcftools-ng --help > vcftools-ng-help.txt
NO_COLOR=1 vcftools-ng --help
CLICOLOR_FORCE=1 vcftools-ng --help
```

## Standard run log

Normal runs generate `PREFIX.log` by default, matching Original VCFtools'
output-prefix convention while adding reproducibility metadata:

| Invocation | Log behavior |
|---|---|
| `--out subset` | Overwrite `subset.log` |
| `--out results/sample` | Overwrite `results/sample.log` |
| no `--out` | Overwrite `out.log` |
| `--log-file FILE` | Overwrite the explicitly selected file |
| `--no-log-file` | Disable the file while retaining terminal diagnostics |

The terminal and log file receive the same diagnostics through one central
logger. With `--recode --stdout`, VCF bytes remain exclusively on stdout;
diagnostics continue to stderr and the log file.

The log records the complete command, working directory, timestamps, input
format/size/storage, detected sidecars and validation, adaptive index decision
and reason, index-build threads/time, selected backend, stage thread
allocation, execution kernel/components, high-level stage times, outputs,
filters, sample/site counts, output sizes, wall and CPU time, peak RSS,
warnings/errors, and final exit status. An existing valid
CSI/TBI is reported even when the adaptive policy deliberately leaves it
unused; it is never removed or overwritten.

```bash
vcftools-ng --gzvcf input.vcf.gz --threads 24 \
  --recode --out subset
# Data: subset.recode.vcf.gz
# Log:  subset.log

vcftools-ng --gzvcf input.vcf.gz --counts \
  --log-file logs/counts-run.log --out counts
```

## Run

```bash
./build/vcftools-ng \
  --bcf tests/fixtures/osmanthus412.23chr_100k.bcf \
  --threads 16 \
  --min-alleles 2 --max-alleles 2 --remove-indels \
  --minQ 40 --minGQ 20 --minDP 5 --maxDP 30 \
  --min-meanDP 10 --max-missing 0.9 --maf 0.1 \
  --recode --recode-INFO-all \
  --out results/subset
```

### VCF recode output

Starting with v0.13.0, `--recode` writes filtered records
directly as BGZF VCF. `--recode-vcf-gz` is an explicit alias for the same
output. Neither mode creates an uncompressed intermediate. Use the new
`--recode-vcf` extension only when a plain VCF file is required.

| Item | Behavior |
|---|---|
| Accepted input | `--vcf`, `--gzvcf`, `--bcf`, or auto-detected `--input` |
| Default compressed output | `--recode` or `--recode-vcf-gz` |
| Explicit plain output | `--recode-vcf` |
| Output name | `PREFIX.recode.vcf.gz`, where `PREFIX` comes from `--out` |
| INFO fields | Add `--recode-INFO-all` to retain all input INFO fields |
| Compression | Deterministic BGZF using the effective `--threads` budget |
| Output index | Not created automatically |
| Compatibility | Decompressed bytes are compared with Original `--recode` |

```bash
vcftools-ng \
  --gzvcf input.vcf.gz \
  --threads 24 \
  --min-alleles 2 --max-alleles 2 \
  --minQ 40 --minGQ 20 --minDP 5 --maxDP 30 \
  --min-meanDP 10 --max-missing 0.9 --maf 0.1 \
  --recode-vcf-gz --recode-INFO-all \
  --out subset
```

This command writes:

```text
subset.recode.vcf.gz
```

Request `--recode-vcf` together with `--recode-vcf-gz` only when both an
uncompressed and a BGZF copy are genuinely needed:

```bash
vcftools-ng \
  --gzvcf input.vcf.gz \
  --threads 24 \
  --recode-vcf --recode-vcf-gz --recode-INFO-all \
  --out subset
```

The second command performs one filter/decode/format scan and writes both:

```text
subset.recode.vcf
subset.recode.vcf.gz
```

Writing both formats adds output I/O and compression work. For compatibility,
`--recode --stdout` remains plain VCF stdout; it cannot be combined with a
file-based BGZF output.

Compression produces deterministic BGZF bytes across the tested thread
counts. The decompressed VCF has passed complete-file comparison with Original
VCFtools 0.1.17 `--recode`; Original itself has no `--recode-vcf-gz` option.
No strict `--recode` versus `--recode-vcf-gz` performance comparison has yet
been recorded.

Create a TBI after filtering when indexed downstream access is required:

```bash
bcftools index --tbi --threads 24 subset.recode.vcf.gz
```

The automatic backend chooses an access method for each workload.
Plain VCF uses no index. With two or more threads, eligible BGZF VCF
recodes and site statistics can split a local file at block boundaries
when it has no index. A full BCF recode streams even with a CSI.
Selective BGZF/BCF queries can reuse or build an index. Compact statistics
in the general pipeline can reuse a valid index from four threads.
Existing sidecars are never overwritten. The advanced options
`--input-backend stream` and `--input-backend indexed` override this policy.
Use `--bcftools FILE` to select the executable for automatic CSI construction.

**Historical benchmarks on the Intel Core i9-14900KF workstation**

## v0.14.2 unified portable A/B

The same-host, same-output comparison completed 81/81 initial exact gates
across real v0.13.0, v0.14.1, and v0.14.2 portable archives. The final
v0.14.2 application wall seconds are below; each row ran once and differences
within 5% are treated as tied. Post-`sync -f` durable times, CPU, RSS, and
hashes are retained in the [full record](benchmarks/results/full-unified-v0142-ab/README.md).

| Input | 1 | 2 | 4 | 8 | 12 | 16 | 24 | 28 | 32 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| BGZF + TBI | 214.43 | 151.02 | 77.44 | 40.72 | 34.21 | 31.68 | 26.07 | 28.84 | 28.25 |
| Plain VCF | 214.12 | 97.63 | 53.83 | 32.51 | 27.42 | 32.05 | 29.65 | 32.72 | 31.72 |
| BCF adaptive stream | 551.39 | 470.46 | 237.79 | 98.22 | 67.59 | 52.30 | 45.45 | 44.27 | 50.43 |

Relative to v0.14.1, measured gains reach 1.67x for BGZF, 1.35x for Plain
VCF, and 1.99x for BCF. v0.13.0 exceeded its requested BCF budget at one and
two threads; those low-thread rows are not strict-budget baselines.

## v0.14.1 complete-data release result

All 36 first-repeat configurations passed complete-file comparison on
11,230,392 records. Original 0.1.17 was not rerun; its unchanged v0.12.1
goldens and single-run timings were size/SHA-256 validated first. Times below
are wall seconds, not means.

| Input | Original | 1 | 2 | 4 | 8 | 12 | 16 | 24 | 28 | 32 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| BGZF + TBI | 2267.88 | 203.72 | 146.86 | 75.48 | 44.36 | 33.47 | 34.06 | 32.43 | 30.93 | 32.84 |
| BGZF + automatic CSI | 2267.88 | 206.13 | 248.91 | 132.26 | 98.61 | 89.97 | 89.53 | 89.16 | 87.79 | 86.22 |
| Plain VCF | 2092.91 | 204.35 | 97.04 | 58.69 | 44.39 | 42.13 | 43.62 | 41.89 | 42.52 | 41.69 |
| BCF adaptive stream | 1943.47 | 549.11 | 466.67 | 466.99 | 120.01 | 62.82 | 50.46 | 44.36 | 43.67 | 45.00 |

Speedup over VCFtools 0.1.17:

| Input | 1 | 2 | 4 | 8 | 12 | 16 | 24 | 28 | 32 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| BGZF + TBI | 11.13x | 15.44x | 30.05x | 51.12x | 67.76x | 66.58x | 69.93x | 73.32x | 69.06x |
| BGZF + automatic CSI | 11.00x | 9.11x | 17.15x | 23.00x | 25.21x | 25.33x | 25.44x | 25.83x | 26.30x |
| Plain VCF | 10.24x | 21.57x | 35.66x | 47.15x | 49.68x | 47.98x | 49.96x | 49.22x | 50.20x |
| BCF adaptive stream | 3.54x | 4.16x | 4.16x | 16.19x | 30.94x | 38.52x | 43.81x | 44.50x | 43.19x |

The automatic-CSI values include bcftools 1.24 index construction. CPU, RSS,
backend, hashes, and the fixed runner are in the
[complete-data record](benchmarks/results/final-full-v0141/README.md).

## v0.13.2 development evidence incorporated into v0.14.1

The unreleased v0.13.2 development cycle used the locked 23k fixtures for
exactness and the locked 230k SSD fixture for stable A/B performance against
v0.13.1. v0.14.1 retains that evidence and adds the later 2.3m and complete
11.23m release gates documented in its technical record.

| Workload | Threads | v0.13.1 | v0.13.2 | Gain |
|---|---:|---:|---:|---:|
| Production ten-filter counts | 1 | 6.73 s | 3.21 s | 2.10x |
| Production ten-filter counts | 8 | 1.22 s | 0.43 s | 2.84x |
| Production ten-filter counts | 16 | 0.92 s | 0.33 s | 2.79x |
| Production ten-filter counts | 32 | 0.57 s | 0.20 s | 2.85x |
| Site FILTER counts | 1 | 6.70 s | 1.13 s | 5.93x |
| Site FILTER counts | 32 | 0.54 s | 0.11 s | 4.91x |
| No-index BGZF ten-filter | 8 | 6.63 s | 0.72 s | 9.21x |
| No-index BGZF ten-filter | 32 | 6.66 s | 0.79 s | 8.43x |

Pair-dense 23k LD improves from 2.52 to 1.13 seconds at one thread and from
0.18 to 0.11 seconds at 32 threads. Indexed 100k BCF site discordance improves
from 30.12 to 15.83 seconds at two threads and from 8.94 to 2.00 seconds at
32 threads. Exact PCA improves only about 2%-4% on its useful low-missing
fixture and is effectively neutral at the highest tested thread counts.

The [fixed v0.13.2 gate and evidence](benchmarks/results/v0132-development-gate/README.md)
contains oracle hashes, environment, safety gates, PGO findings, and the exact
runner.

## v0.13.1 selection and population-statistics performance

The locked SSD/NVMe matrix uses 230,000 real records and 412 samples. Original
VCFtools 0.1.17 was measured once and its byte-identical oracles were retained;
vcftools-ng ran three times at 1/4/8/16/32 threads and the table reports median
wall seconds. All 225/225 outputs passed complete byte comparison.

| Workload | Original | 1 | 4 | 8 | 16 | 32 | 32-thread speedup |
|---|---:|---:|---:|---:|---:|---:|---:|
| W03 positions 1% sorted | 1.00 | 0.26 | 0.15 | 0.14 | 0.13 | 0.12 | 8.33x |
| W05 keep 50% samples + counts | 3.94 | 1.61 | 0.45 | 0.27 | 0.22 | 0.15 | 26.27x |
| W07 overlapping window pi | 4.16 | 2.68 | 0.66 | 0.38 | 0.32 | 0.20 | 20.80x |
| W09 large-pair site FST | 4.55 | 2.58 | 0.70 | 0.39 | 0.33 | 0.22 | 20.68x |
| W10 biallelic window FST | 4.55 | 2.60 | 0.71 | 0.41 | 0.33 | 0.21 | 21.67x |

The full 15-workload table, input/oracle hashes, CPU/RSS records, and exact
runner are in the [v0.13.1 230k report](benchmarks/results/workload-matrix-230k-v0130/RESULTS.md).
Mapped Plain VCF pages are file-backed and reclaimable, but Linux peak RSS can
approach the accessed input size; storage and memory pressure remain part of
the workload-specific interpretation.

## v0.13.0 full-data first-repeat performance

The release workload applies the seven real-project filters and preserves all
INFO fields. Values are application wall seconds from the validated first
repeat on the 32-CPU host; they are single measurements, not multi-run means.
Original values are the hash-locked v0.12.1 baselines and were not rerun.
Across four inputs, three output/storage modes, and nine thread counts, all
108/108 v0.13.0 outputs passed complete-content validation.

### SSD uncompressed VCF output (`--recode-vcf`)

| Input path | Original | 1 | 2 | 4 | 8 | 12 | 16 | 24 | 28 | 32 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| BGZF VCF + TBI | 2267.88 | 243.46 | 166.44 | 85.78 | 44.09 | 34.27 | 28.50 | 27.69 | 29.28 | 28.50 |
| BGZF VCF + automatic CSI | 2267.88 | 241.42 | 264.60 | 140.10 | 100.80 | 91.84 | 85.66 | 82.55 | 87.44 | 85.75 |
| Plain VCF | 2092.91 | 241.25 | 126.93 | 69.34 | 42.25 | 41.53 | 41.99 | 40.01 | 40.39 | 40.70 |
| BCF adaptive | 1943.47 | 317.31 | 159.73 | 160.44 | 82.43 | 48.10 | 43.13 | 35.91 | 35.65 | 37.02 |

Speedup over VCFtools 0.1.17 for equivalent uncompressed VCF output:

| Input path | 1 | 2 | 4 | 8 | 12 | 16 | 24 | 28 | 32 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| BGZF VCF + TBI | 9.32× | 13.63× | 26.44× | 51.44× | 66.18× | 79.57× | 81.90× | 77.45× | 79.57× |
| BGZF VCF + automatic CSI | 9.39× | 8.57× | 16.19× | 22.50× | 24.69× | 26.48× | 27.47× | 25.94× | 26.45× |
| Plain VCF | 8.68× | 16.49× | 30.18× | 49.54× | 50.39× | 49.84× | 52.30× | 51.81× | 51.42× |
| BCF adaptive | 6.12× | 12.17× | 12.11× | 23.58× | 40.40× | 45.06× | 54.12× | 54.52× | 52.50× |

### SSD BGZF VCF output (`--recode` or `--recode-vcf-gz`)

| Input path | 1 | 2 | 4 | 8 | 12 | 16 | 24 | 28 | 32 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| BGZF VCF + TBI | 1229.88 | 528.12 | 270.56 | 150.06 | 114.85 | 91.27 | 72.80 | 72.04 | 71.30 |
| BGZF VCF + automatic CSI | 1221.37 | 622.72 | 324.19 | 205.69 | 171.43 | 149.57 | 128.60 | 127.71 | 128.74 |
| Plain VCF | 1018.63 | 509.09 | 257.79 | 134.33 | 104.59 | 87.78 | 66.65 | 67.24 | 67.14 |
| BCF adaptive | 1019.48 | 511.56 | 265.43 | 160.21 | 123.11 | 98.45 | 83.54 | 80.16 | 81.39 |

End-to-end speedup over the Original VCFtools 0.1.17 plain-VCF workflow:

| Input path | 1 | 2 | 4 | 8 | 12 | 16 | 24 | 28 | 32 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| BGZF VCF + TBI | 1.84× | 4.29× | 8.38× | 15.11× | 19.75× | 24.85× | 31.15× | 31.48× | 31.81× |
| BGZF VCF + automatic CSI | 1.86× | 3.64× | 7.00× | 11.03× | 13.23× | 15.16× | 17.64× | 17.76× | 17.62× |
| Plain VCF | 2.05× | 4.11× | 8.12× | 15.58× | 20.01× | 23.84× | 31.40× | 31.13× | 31.17× |
| BCF adaptive | 1.91× | 3.80× | 7.32× | 12.13× | 15.79× | 19.74× | 23.26× | 24.24× | 23.88× |

### Same-HDD input and BGZF VCF output

| Input path | 1 | 2 | 4 | 8 | 12 | 16 | 24 | 28 | 32 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| BGZF VCF + TBI | 1322.12 | 524.01 | 270.81 | 152.87 | 115.65 | 95.05 | 73.03 | 72.35 | 71.47 |
| BGZF VCF + automatic CSI | 1225.84 | 626.17 | 326.51 | 209.94 | 174.60 | 150.75 | 129.77 | 130.50 | 128.87 |
| Plain VCF | 1076.97 | 823.98 | 826.74 | 869.95 | 883.69 | 909.75 | 997.62 | 1029.14 | 1059.79 |
| BCF adaptive | 1065.09 | 514.18 | 265.73 | 160.99 | 123.46 | 98.92 | 84.01 | 80.37 | 81.93 |

Reference speedup over the locked Original plain-VCF workflow:

| Input path | 1 | 2 | 4 | 8 | 12 | 16 | 24 | 28 | 32 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| BGZF VCF + TBI | 1.72× | 4.33× | 8.37× | 14.84× | 19.61× | 23.86× | 31.05× | 31.35× | 31.73× |
| BGZF VCF + automatic CSI | 1.85× | 3.62× | 6.95× | 10.80× | 12.99× | 15.04× | 17.48× | 17.38× | 17.60× |
| Plain VCF | 1.94× | 2.54× | 2.53× | 2.41× | 2.37× | 2.30× | 2.10× | 2.03× | 1.97× |
| BCF adaptive | 1.82× | 3.78× | 7.31× | 12.07× | 15.74× | 19.65× | 23.13× | 24.18× | 23.72× |

The SSD BGZF ratios compare completion of the same filtering task, while the
output encoding differs: Original writes plain VCF and vcftools-ng writes
BGZF. Decompressed scientific content is equivalent. The 59.43 GB plain VCF
is 10.20 GB as BGZF, an 82.8% reduction. Automatic-CSI rows include fresh
index construction. The HDD table uses the same SSD Original baseline as a
requested reference, so those ratios include both output encoding and storage
device differences; they are not a controlled same-device comparison.
Same-disk Plain VCF input shows an HDD I/O ceiling at higher concurrency, and
that result is retained rather than hidden.

Plain VCF cannot use CSI/TBI because those formats store BGZF virtual
offsets. It remains on the parallel aligned-byte-range adapter and never
invokes automatic indexing. Existing `.csi` and `.tbi` files are loaded and
validated independently. A valid sidecar is always preserved; if only
unusable or stale sidecars exist, automatic mode warns and falls back instead
of overwriting user files.

The [current release report](benchmarks/results/v102-20261231/README.zh-CN.md)
covers the EPYC host. The input architecture and earlier development
benchmarks have separate records.

- [Adaptive input backend design](docs/architecture/adaptive-input-backends.md)
- [Input backend benchmark driver](benchmarks/run-input-backend-matrix.sh)
- [Final full-dataset benchmark driver](benchmarks/run-final-full-matrix.sh)
- [Final full-dataset summary](benchmarks/results/final-full-v0112/summary.tsv)
- [v0.11.3 subset summary](benchmarks/results/adaptive-v0113-subset-final/summary.tsv)
- [v0.11.3 full-data summary](benchmarks/results/final-full-v0113/summary.tsv)
- [v0.12.2 full-data matrix](benchmarks/results/final-full-v0122/README.md)
- [v0.12.2 technical record](docs/versions/v0.12.2.md)
- [v0.12.3 technical record](docs/versions/v0.12.3.md)
- [v0.12.4 technical record](docs/versions/v0.12.4.md)
- [v0.12.4 logging-enabled development gate](benchmarks/results/development-v0124-logging-final/README.md)
- [v0.13.0 input/output/storage release gate](benchmarks/results/v0130-input-output-storage/README.md)
- [v0.13.1 technical record](docs/versions/v0.13.1.md)
- [v0.13.1 selection/population matrix](benchmarks/results/workload-matrix-230k-v0130/RESULTS.md)
- [v0.13.2 technical record](docs/versions/v0.13.2.md)
- [v0.13.2 fixed development gate](benchmarks/results/v0132-development-gate/README.md)
- [v0.14.1 technical record](docs/versions/v0.14.1.md)
- [v0.14.1 complete-data release driver](benchmarks/run-v0141-full-release-matrix.sh)
- [v0.14.2 technical record](docs/versions/v0.14.2.md)
- [v0.14.2 unified portable A/B](benchmarks/results/full-unified-v0142-ab/README.md)

## Build from source

Source builds are intended for developers or platforms not covered by the
portable archive. They require CMake, a C++20 compiler, HTSlib, LAPACK, zlib,
and POSIX threads.

```bash
cmake -S . -B build \
  -DCMAKE_BUILD_TYPE=Release \
  -DHTSLIB_ROOT=/path/to/htslib
cmake --build build -j
cmake --install build --prefix /path/to/install-prefix
```

## Verify

```bash
ctest --test-dir build --output-on-failure
```

The differential test performs unfiltered and combined-filter comparisons on
all 2.3 million subset records, then verifies single-thread and multithread
determinism.

Run the standard 8/16-thread statistics benchmark with:

```bash
./benchmarks/run-subset.sh
```

Run the filtered VCF recode benchmark with:

```bash
./benchmarks/run-recode-subset.sh
```

Run the sample-selection plus six-output benchmark with:

```bash
./benchmarks/run-sample-subset.sh
```

Run the MAC/HWE filtering benchmark with:

```bash
./benchmarks/run-genetics-filter-subset.sh
```

Run the BED interval-filter benchmark with:

```bash
./benchmarks/run-bed-subset.sh
```

Run the ordered thinning benchmark with:

```bash
./benchmarks/run-thin-subset.sh
```

Run the v0.10 individual statistics benchmark with:

```bash
./benchmarks/run-v010-statistics.sh
```

Run the v0.10 population/LD/PCA/conversion/diff benchmark with:

```bash
./benchmarks/run-v010-advanced.sh
```

Run the non-reference AF/AC benchmark with:

```bash
./benchmarks/run-non-ref-subset.sh
```

## Benchmark dataset

See [data/README.md](data/README.md) for provenance, formats, validation, and
conversion timings. The 2.3-million-record compatibility fixture is documented
in [tests/fixtures/README.md](tests/fixtures/README.md).
