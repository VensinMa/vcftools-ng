# Adaptive input backends and scalable ordered shards

Status: Plain-range and indexed-region adapters implemented in v0.11.0;
automatic CSI construction implemented in v0.11.1; protected explicit index
validation implemented in v0.11.2; direct text-to-count fusion implemented
in v0.11.3 for Plain VCF and indexed BGZF VCF; the same direct text kernel
extended to the seven-filter VCF-recode workload in v0.13.0. v0.14.1 shares
the strict stream-resource planner, failure propagation,
cancellation, reusable worker scratch, and parsed-record layout across the
eligible text paths. The v1.0.2 development build adds ordered BGZF block
ranges for eligible full scans and aligns automatic and explicit CPU budgets.

Reference reviewed: `VensinMa/vcf2phylip` commit
`3a1d3ab24af2334bfa6bb61d5c3faaf45d5c4625`.

## Decision

`vcftools-ng` will not use one reader implementation for every file encoding.
It will inspect the real container and available index, then select an input
backend that exposes the greatest safe parallelism:

| Input | Preferred backend | Parallel unit | Expected scaling |
|---|---|---|---|
| Plain VCF | aligned byte ranges | complete-line byte span | storage and parse limited |
| BGZF VCF + TBI/CSI | validated index | coordinate span or physical block range | parallel decompression and parsing |
| BCF full scan | ordered stream by default | bounded record batch | sequential BCF decode is usually fastest for full recode |
| Local BGZF VCF without index | fused full scan by block, stream, or CSI build | BGZF range, batch, or coordinate span | depends on output and query |
| Selective BGZF VCF/BCF query | reuse or build a validated index | ordered coordinate span | avoids decoding unrelated regions |
| Ordinary gzip VCF | streaming fallback | bounded record batch | decompressor limited |

The backend is an input concern. General filtering, shared GT/DP decoding,
analysis payloads, ordered thinning, statistics, and writers consume one
common ordered-record contract. This is deliberately a semantic contract,
not one compulsory in-memory representation. Plain mmap/pread spans, indexed
region chunks, and streamed BGZF batches retain their storage-native ownership
so that abstraction does not introduce a copy into a queue of owned strings.
Eligible site-local Plain/BGZF workloads may fuse text parsing, filtering,
statistics, and VCF reconstruction inside the ordered shard worker;
unsupported options fall back before any output is published.

## What the vcf2phylip implementation demonstrates

The strong 8-to-16-thread scaling in two scenarios comes from removing the
single input feeder:

- Plain VCF is divided into proportional raw byte ranges. Every range is
  aligned to the next newline and read independently with `pread` when
  available. Parsing therefore scales without routing all text through one
  reader process.
- Indexed BGZF VCF is divided into contigs or coordinate windows. Each worker
  performs its own indexed query, decompression, and parsing. Results are
  returned in region order, and records are accepted only when their `POS`
  belongs to the worker's assigned window, preventing overlap duplicates.
- BGZF without an index uses multithreaded `bgzip` decompression but still
  sends one stdout stream through the parent chunker. That serial feeder
  explains why its 8- and 16-thread measurements are nearly identical.

Other transferable details are:

- detection from file bytes rather than filename suffix;
- scheduler and CPU-affinity-aware default worker discovery;
- a shared input/compute/I/O worker budget split between decompression and
  parsing;
- several tasks per worker for load balancing;
- bounded in-flight work and ordered result publication;
- an automatic fallback when an index is stale or a direct backend fails.

The Python process pool, one `tabix` subprocess per region, and per-region
temporary matrix files are implementation choices, not designs to copy into
the C++ engine.

## Historical bottleneck motivating the adapters

v0.10 opened one HTSlib stream, gave HTSlib at most four I/O threads, and had
one thread repeatedly calling `bcf_read`. Compute slices could overlap that
reader, but VCF text parsing and record duplication still passed through the
single reader. Full-file BCF also used this path; only a single selected BCF
chromosome could use an index iterator.

The later direct text adapters removed this ceiling for eligible Plain and
indexed BGZF workloads. The same pattern remains relevant when profiling a
fallback that still uses the generic stream. Historically, the symptoms were:

- BGZF VCF remains dominated by serial text parsing;
- BCF and inexpensive statistics flatten when the reader or ordered committer
  becomes dominant;
- adding compute workers cannot repair either bottleneck;
- `std::thread::hardware_concurrency()` alone is not a sufficient default on
  a scheduler-managed server.

## Common ordered-shard contract

Every direct backend satisfies the following logical `RecordShard` contract:

```text
RecordShard
  ordinal              stable total order, starting at zero
  source span          byte range, BGZF block range, or genomic region
  owned interval       the exact record-start interval owned by this shard
  records              records in original order
  first/last key       contig rank, POS, and within-position ordinal
  boundary metadata    data needed by thin/window/LD reducers
```

The contract does not require every backend to materialize that illustrative
structure. Plain input can expose non-owning views into mmap/pread storage;
indexed input can incrementally publish bounded region chunks; streamed input
can transfer ownership of bounded batches. The coordinator may execute shards
out of order, but exposes them to ordered consumers by `ordinal`. Memory is
bounded by a byte budget, not only a fixed number of batches. A slow early
shard applies backpressure instead of allowing hundreds of later shards to
accumulate in RAM.

The shared seam is responsible for:

- stable shard and chunk ordinals;
- one total CPU budget for reader, HTSlib I/O, and compute workers;
- bounded admission/backpressure;
- cancellation that wakes every reader, worker, and ordered waiter;
- first-failure propagation after all owned threads are joined;
- common stage-concurrency and shard metrics.

Backend implementations remain responsible for storage-specific byte/record
ownership and lifetime. A future refactor must demonstrate that it preserves
the zero-copy Plain path and bounded indexed publication before replacing the
current implementations.

Field requirements, kernel eligibility, and fallback logging are compiled by
the shared capability plan described in
[`query-plan.md`](query-plan.md).

Exact mode must preserve:

1. header contig order and physical record order;
2. duplicate records and the order of records sharing one position;
3. exactly one owner for each record;
4. VCFtools 0.1.17 filtering and formatting;
5. original site order for floating-point accumulations whose printed bytes
   depend on addition order.

Full scans that can read local BGZF VCF blocks directly need no new index.
Other eligible queries retain the atomic CSI construction introduced in
v0.11.1. Automatic mode preserves existing unusable sidecars and falls back
without changing output semantics.

## Backend designs

### Plain VCF: aligned byte ranges

1. Read and parse the header once and record the first data byte.
2. Divide the remaining file into substantially more ranges than active
   reader workers.
3. Move every interior boundary to the first byte after the next newline.
4. Use `pread` or independent file descriptors so workers do not share a file
   offset.
5. Parse complete lines with a worker-local header clone and scratch state.
6. publish shards in range order.

The implementation must test CRLF, a final line without newline, a record
larger than the target shard, empty contigs, duplicate positions, and malformed
rows at a boundary.

### Indexed BGZF VCF and indexed BCF

Use HTSlib APIs directly rather than starting a `tabix` process for every
task. A bounded pool of reader contexts owns independent file handles,
indices, headers, iterators, and decode scratch.

Regions follow header contig order. Coordinate windows are density-aware:
contig length is an initial estimate, and index linear bins or a bounded
profile refine the split so a dense chromosome does not become a straggler.
Queries may return a spanning record in adjacent windows; a shard owns only
records whose start position is inside its half-open interval. Record-start
ownership removes duplicates without losing long alleles or `INFO/END`
records.

For full-file exact mode, indexed parallelism is enabled only after a
validation pass establishes that region concatenation reproduces physical
file order. Otherwise the ordered BGZF backend is used.

### Adaptive CSI/TBI policy

The current development build chooses an access method from the input
format, requested selection, outputs, available CPUs, and sidecar status.

| Input/workload | Default decision |
|---|---|
| Plain VCF | aligned ranges without CSI/TBI |
| BGZF VCF full-file recode, 1 thread | ordered stream |
| BGZF VCF full-file recode, 2+ threads, fused text | reuse a validated TBI/CSI or split a local file at BGZF blocks |
| BGZF VCF full-file recode, 2+ threads, general pipeline | reuse or build an index when parallel input is safe |
| BCF full-file recode | ordered stream, even if CSI exists |
| BGZF VCF/BCF selective `--chr`/coordinate query | reuse or build an index |
| full-scan BGZF VCF statistics, fused text | stream at one thread, reuse a valid index or split a local file at blocks from two threads |
| compact full-scan statistics, general pipeline | stream at 1–3 threads, reuse a valid index from four threads when available |

When building CSI, the planner accounts for the waiting caller, active
output workers, and the bcftools main and queue coordinator threads.
The serial tabix parser benefits from at most three inflate workers on the
test server. VCF indexing caps its background pool there. BCF retains its
original allocation. A process-unique temporary sidecar is atomically
published without replacing an existing `INPUT.csi`.

An advisory input-file lock serializes vcftools-ng builders. Adaptive mode
falls back to the stream if bcftools or the target directory is unavailable;
forced indexed mode fails. `--input-backend stream` and
`--input-backend indexed` remain explicit diagnostic overrides.

CSI/TBI cannot index Plain VCF because their chunks use BGZF virtual offsets.
Plain VCF therefore remains on aligned byte ranges and does not enter the
automatic-index stage.

When the adaptive decision could use an index, every conventional sidecar is
explicitly loaded and checked for format, age, header compatibility, index
statistics, and a random-access probe on each non-empty contig. CSI is
preferred, but every reader receives the exact selected path, so an invalid
CSI cannot hide a valid TBI. Existing invalid or stale sidecars are protected:
adaptive mode falls back and never overwrites them. If the selected fast path
is streaming, unrelated sidecars are left untouched and are not part of the
critical path.

### Full BGZF VCF scans

The fused reader for full-file recoding (plain or compressed output) and
site statistics can split a regular BGZF file without creating an index.
The first cut uses the virtual offset immediately after `#CHROM`. From
there each block header's `BSIZE + 1` gives the next compressed offset.
On a cold file, the planner reads sequentially with a 1 MiB buffer. On a
locally owned file resident in the page cache, it uses a read-only mapping.
For at least 64 MiB it checks up to 48 spans concurrently within the job
budget. The planner targets 8 MiB per span, up to 1,024 spans. It distributes
the remaining whole MiB across the first spans so no one worker inherits
the accumulated rounding error. Only the final span can end at a partial
MiB. This planning pool exits before record readers start. Each tentative
start must be reached exactly from the preceding span. A mismatch retries
the full chain from the known first offset. If the chain cannot be
established, HTSlib streams the file and reports input errors as usual.

Each cut after the first points to a block start. The preceding shard owns
a line that starts exactly at the cut or crosses it. The next reader drops
the first line or partial line, then consumes through its own end cut.
HTSlib checks the payloads. The existing ordered output queue and transaction
handle publishing and rollback. A shard normally covers 128 blocks.
Large layouts coalesce shards to stay within 65,536 completion slots.
Extra-long lines can span several cuts.

For full-file `--counts` with a validated TBI/CSI on at least 64 MiB of
BGZF text, the planner can obtain the physical cuts directly from index
chunks. It probes at most 65,536 intervals and skips cuts less than 512 KiB
apart. A gap over 8 MiB, unknown contig lengths, or too many probes sends
the job back to coordinate windows. The index supplies scheduling hints.
The scan still starts after the header and ends at physical EOF. Selective
queries keep their coordinate predicates and never take this shortcut.

The ordered compressed stream remains available for unsupported workloads,
small budgets, ordinary gzip and protected sidecars. Its serial feeder
limits compute to four workers for GT-only or simple recode tasks and six
for DP, GQ, FT, frequency, or mean-depth work, within the job's CPU budget.

### Reader budgets and placement

On Linux, both automatic and manual jobs register before inspecting a regular input.
Format, storage and topology probes overlap the startup window. For a single
index the job can also validate the sidecar during registration. It reuses
the successful check only for the same data and index paths, with unchanged
device, inode, size and change time, while the other sidecar is absent.
Any change, missing or invalid index, or pair of indexes follows the
normal inspection path. Index creation always performs its own locked checks.

Registration normally allows 3 ms for a lone job, including inspection.
For plain VCF counts eligible for automatic mapping the window is 2 ms.
A short plain VCF count job can skip the remaining wait if no other job
is visible and its reader limit fits on half the physical cores. Later
mapped default count jobs divide the remaining physical
cores among those still awaiting placement. The coordinator considers
both siblings when checking each core.

For an automatic full-sample count scan on unindexed BGZF VCF, a lone job
can use a 1 ms initial window. This applies to inputs of at least 64 MiB,
under 8 MiB per CPU of the initial budget, starting at 16 CPUs. It uses
the time spent locating block boundaries to discover late arrivals.
Before launching the readers it checks the group again, and can release
unused CPUs from its original mask. The log then shows the reduced
`Count reader allocation`. Jobs in this class only reserve their share
if they encounter an active group. They skip the extra headroom for
longer scans. This does not change the memory policy.

With peers already visible the coordinator allows up to 8 ms of quiet
time for a burst, bounded by an 18 ms deadline.
Manual CPU limits skip the wait. For concurrent jobs the log reports
`Physical cores shared at placement` using the reservations visible to
the allocator. Two jobs can use the same initial CPU list at different times.

An explicit CPU limit and the same automatically available budget use the
same reader and shard sizing rules in a single job. Whole-file fused text
recoding to plain VCF stops at 32 readers. The ordered writer saturates
before higher reader counts help on the server. Placement on a single
NUMA node is optional. The reader ceiling still applies when placement
is unavailable. A permanently narrowed manual job releases its spare CPU
reservation to concurrent jobs.

An even split of a 56-CPU job over two nodes leaves only 28 cores on
either node. The reader stage can shrink its affinity but cannot acquire
cores outside the startup set. When a lone job will recode a whole plain
or BGZF VCF to plain VCF, placement leaves room for 32 readers on one node if
possible. On this host, budgets of 49 through 62 therefore start with
32 cores on the first node and the remainder on the second. An inherited
mask with fewer than 32 cores on every node keeps the usual split. This
does not change the CPU budget or memory policy.

Plain VCF sharding checks the byte just before each nominal cut. Each
probe ends where the next one begins. When a long row crosses several
cuts, the earlier cuts inherit the next line start in a single reverse
pass. Starting at 512 cuts, up to 16 workers can share one file descriptor
for these position-independent reads. Known rotational devices use one
worker. This pool finishes before the record readers start.

For whole-file plain VCF counts on mapped inputs below 256 MiB, the limit
is one reader per 2 MiB, rounded up and clamped to 8–48 before applying
the CPU budget and the number of nonempty shards. A short manual count
reserves the smaller reader budget at placement. Its log still reports
the requested ceiling after external limits as `Effective threads`.
Compare `CPU allocation` and `Input threads` for the actual plan. Larger single-job scans
can use one hardware thread per physical core. Default counts check for
late arrivals once more after aligning the cuts, before assigning each
reader its round-robin sequence. The stride remains fixed from then on.
Whole-file counts balance the number of shards per reader with targets of 4 MiB
below 256 MiB, 8 MiB below 1 GiB and 16 MiB on large, wide jobs.

On Linux a lone whole-file count can also use cache locality. On
non-rotational storage the default CPU policy samples 16 evenly spaced
pages of an owned regular VCF from 32 MiB through 8 GiB. Each page must
pass a residency check before the kernel is queried for its current NUMA
node. A failed query, sparse cache or unavailable topology keeps the
ordinary placement. These queries do not set memory policy or move pages.

If 13 or more pages share a node, a host with two equally sized nodes
of at least 32 visible physical cores each can keep the readers on
that node. With exactly one transition between nodes, 11 pages suffice.
The log records `Count cache node`. With one transition and at least six
samples on each side, a mapped scan with 32 or more readers can instead
process four bands of shards concurrently. This requires more than one and at most four
shards per reader on average. The log records `Count shard bands`.
These scans keep at most four results per reader, indexed by the
original shard number. The consumer always writes in source order.
Longer queues and more finely mixed pages keep the usual round-robin
assignment. All rules respect the inherited CPU set and `--threads`.

For mapped counts using at least 32 physical cores across two nodes,
the first eight readers check which CPUs they actually started on.
If all eight start on the same node, later readers can move themselves
to otherwise unused slots in the other part of the reservation. The
target distribution follows the number of cores assigned to each
node. The log records successful adjustments as `Count readers redirected`
and failed requests separately. No change is made to a peer or to the
process-wide CPU budget.

For eligible whole-file counts on plain VCF above 8 GiB, a lone Linux
job on non-rotational storage can spread readers across NUMA nodes and
L3 caches. It selects physical cores from distinct caches in each node
before reusing a cache. This requires a valid cache topology with
multiple caches in at least one node and a successful CPU reservation.
On two equally sized nodes with more than 64 physical cores in total,
this scan stops adding readers at the larger of 64 and two thirds of
the physical core count, rounded up. On the dual 48-core test server
that means 32 readers per node. The program narrows the reservation
before planning shards only if it still owns its initial mask and no
peer has arrived. The requested CPU budget stays unchanged.
When the number of readers matches the reservation, each reader targets
one core within its inherited CPU set. The log shows `Count reader CPU
targets` and reports skipped affinity requests. Neither the parent mask
nor the memory policy is expanded by the readers.

This placement uses bounded reads. Without it, counts above 8 GiB
through 32 GiB with at least eight readers can reuse a Linux mapping
when the current user owns the file. All 32 sampled spans of 256 pages
must be resident.
After a reader finishes its counts it can release full pages inside its
own range with MADV_DONTNEED. Adjacent readers keep shared edge pages.
This does not evict the file from the shared page cache.

A failed cache check or an input larger than 32 GiB selects bounded
`pread` for whole-file counts. On the test server, a resident mapping
still varied widely from run to run on a 114 GiB VCF. Each reader
reuses a buffer within a record-aligned shard, retaining partial
lines across reads and growing the window for an oversized record.
Only the end of an aligned range can finish a row without a newline.
For inputs up to 32 GiB with at least eight readers, each window
starts at 256 KiB to limit the working set per core. Other count scans
start at 1 MiB. The window never needs to exceed the shard size.
For buffered full counts with more shards than readers, each free reader
claims the next shard. Results enter an ordered queue with space for
three times the reader count. Committing a result wakes the reader
holding the next eligible shard. Recoding keeps fixed ownership and one
turn for output buffer reuse.
The separate cache probe for small sample subsets remains available.

For BGZF input and plain VCF output, a committed shard can supply its
formatting buffer to another reader. Reuse only starts when there are more
than two shards per worker. The spare list holds at most one buffer per
worker and rejects capacities over 16 MiB. The compressed output path
retains separate ownership of its text until compression completes.

For whole-file plain VCF recoding at eight or more threads,
inputs of at least 256 MiB use private read buffers to reduce variation in
page faults. Sample and position filters retain their existing access rules.
When writing only BGZF from parallel plain or BGZF readers, the writer
grows its pool on demand above four CPUs. At budgets of 34 or more CPUs
the pool can use up to N − 2 compressors, capped at 94. The two remaining
slots accommodate the producer and the ordered writer.
CPU placement precedes writer creation. In automatic backend mode on
Linux, the reader pool retains its entire physical CPU mask. When this
allocation spans both nodes of a two-node topology and the compression
budget is at least 40, the job can assign a distinct physical core to
each compressor and to the optional writer. A short burst may finish
before the scheduler moves threads away from the producer's node. To
spread even the first few workers, the next target comes from the node
with the smaller fraction of its allocated cores already assigned.
The log reports the planned capacity under `BGZF text output CPU targets`.
Each worker checks its inherited mask before applying its target.
Incomplete topology data, a changed affinity or failed placement leave the
inherited affinity in effect. Memory policy is unchanged.

For BGZF input and one BGZF sink, a wide job leaves room for compression
at startup, keeping at least 32 readers. The ordered consumer measures
uncompressed output every eight shards. At a full wave of 64 KiB blocks
some readers can pause before acquiring another shard. Below half a wave
all readers can resume. A paused worker never owns the next uncommitted
ordinal. Shutdown and errors wake all waiters.

The BGZF writer reuses input and compressed buffers in a bounded ring.
An adaptive pool with a limit of at least 32 compressors groups up to four
independent blocks in a job to reduce wakeups. Each block still gets its
own deflate reset, CRC and size field. Queue pressure controls initial
growth. Once demand has justified eight workers, every 64 blocks submitted
can support another worker even if the queue happens to be empty at the
next submission. The configured ceiling still applies.

For wide compressed VCF output from fused text input, complete jobs can
read an immutable shard string directly. A slot holds a reference until
compression finishes. The producer copies only the partial jobs at shard
boundaries through the usual accumulator. Short shards and strings with
more than four times their useful size reserved use the copy path. The
reader gate measures the output size before handing off the string.

Only one producer publishes jobs and recycles slots. Worker completion
records the compressed length and number of blocks. On adaptive output pools
with a budget of at least 40, a dedicated writer starts when a full ring needs
space. For shorter outputs and smaller pools the caller writes the blocks.
A slot can be reused only after the ordered write succeeds. The last empty
BGZF block follows the same rule, including when no rows pass the filters.
Write failures wake blocked producers and compressors and abort publication.

For automatic full-file BCF conversion to BGZF VCF alone, the input and
filter pipeline retains at least one quarter of the CPU budget. The other
slots go to the output stage, up to 72 workers including its writer.
Above four CPUs workers start on demand. Mixed outputs continue to use
the shared generic output planner.

- At intermediate widths, keep at least 18 output slots once the allocation
  reaches 24 CPUs. Additional pipeline capacity covers the reader, committer
  and HTSlib coordinator, plus one fifth of the budget rounded up for
  decompression and filtering. A 26-CPU job still reads synchronously on the
  reader thread. At 27 CPUs the pipeline can use two decompressors while
  retaining four compute workers. This avoids routing all input through a
  single queued decompressor while the output pool is busy. Uncompressed VCF
  output keeps its earlier single-inflater transition at eight CPUs.
- At 2–12 CPUs the calling thread alternates input and computation with
  output. The ring holds about 128 uncompressed blocks, allowing background
  compression during the next batch. When the next block is still pending,
  the caller may claim one unclaimed job under the same mutex as the
  workers, then deflate it outside the lock. This uses no additional thread.
  Output order, error propagation and transactional publication are unchanged.
- Stream decoding and formatting use at most 24 CPU slots. On Linux, when
  a multi-node physical allocation provides at least 12 pipeline slots
  and 32 output slots, the pipeline can occupy one NUMA node. Its HTSlib
  threads inherit that mask. Each BGZF worker takes one distinct physical
  core from the remaining reservation using its creation order. A separate
  writer uses the slot after the full compressor budget, even if the pool
  is still growing. On the dual 48-core host the
  first cross-node allocation of 49 CPUs splits into 13 and 36. A 96-core
  allocation splits into 24 and 72. The whole allocation stays reserved for the
  job. This changes no NUMA memory policy. A missing topology, an altered
  mask or an incomplete physical allocation leaves the ordinary placement
  in effect. A worker that cannot change its affinity retains its inherited
  CPUs and is counted in the log.
- With a wide output pool the committer sends each retained row directly
  to the BGZF accumulator, avoiding a second copy of the formatted text.

For indexed BCF statistics with at least three independent output files,
the planner may reserve up to two of the reader CPUs above 64 for ordered
writing. Each writer receives two files and a bounded FIFO of eight text
blocks. The caller handles the remaining files. Only nonempty output starts
a writer. The queue holds formatted strings and readers can immediately
reuse their record and decode buffers. Each stream has one owner. The
caller joins all writers and checks for errors before publishing any file.

Large plain VCF counts using explicit reads, BGZF counts and independent
BCF statistics can still use more readers. On a wide Linux host an isolated
scan normally avoids partial SMT, including independent statistics on
selected chromosomes. A large BGZF count on fast storage can
use full SMT pairs when all visible CPUs are available. The initial CPU
allowance, actual stage concurrency and planned shards are logged separately.
Default jobs can share CPUs with peers. Manual jobs retain their requested
ceiling within inherited affinity, scheduler and cgroup limits.

Large local BGZF counts have a short startup phase on Linux. When a job
starts alone, uses all 64–192 visible logical CPUs in complete SMT pairs
and has at least four block ranges per reader, each reader initially uses
a separate logical CPU. It opens its decoder and processes up to three
ranges there. Before claiming a fourth range it returns to the job's CPU
set. An updated reservation takes precedence, and a reader skips a change
if the inherited mask or its own last placement no longer matches. This
does not bind memory. Jobs already split by shared cache keep that policy.
The log reports `BGZF count startup CPUs` and `Reader affinity skips`.

### Ordinary gzip

Use the fastest available streaming decompressor and overlap it with parsing,
but report that decompression is a serial ceiling. Recommend BGZF plus TBI/CSI
or BCF for repeat high-throughput work. Exact automatic detection must not
mistake a `.vcf.gz` suffix for BGZF.

## Ordered analyses across shards

| Consumer | Safe parallel work | Ordered/boundary rule |
|---|---|---|
| Frequency, missingness, depth, HWE, quality | site-local decode and formatting | concatenate by shard ordinal |
| Individual depth/missingness | integer shard totals | merge in ordinal order |
| Heterozygosity | site contributions | retain original floating addition order |
| `--thin` | independent filters | boundary state carries the last accepted position per chromosome |
| π, Tajima's D, FST windows | site contributions and window membership | ordered span reducer handles overlapping windows |
| LD | shard-local pairs plus right halo | left site owns output; concatenate left-site order |
| PCA | cell/site contributions | fixed site order per cell in exact mode |
| Recode | worker formatting/compression | publish record or compressed-block ordinal |
| Diff | two independently sharded ordered streams | deterministic sorted merge join |

v0.11.0 first enabled the adapters for site-local statistics and recode, then
enabled them for `--thin`, windows, LD, and PCA after the complete
2.3-million-record differential gate preserved every output byte. Diff keeps
its independent two-stream implementation.

## Scaling to hundreds of CPUs

`--threads` supplies the process-tree CPU budget. On Linux the process affinity
is reduced to at most that many CPUs before worker pools or automatic index
children are created. Automatic
selection intersects every applicable limit rather than trusting only the
first one found:

1. scheduler allocation such as `SLURM_CPUS_PER_TASK`, `PBS_NP`, `NSLOTS`,
   or `LSB_DJOB_NUMPROC`;
2. process CPU affinity;
3. cgroup v1/v2 CPU quota;
4. online logical CPUs.

When `--threads` is omitted, the normal automatic ceiling is 128. An isolated
Linux job can use all 64–192 visible logical CPUs for a large, fused BGZF
`--counts` scan when startup coordination succeeds, all cores expose two
threads and the scheduler grants the entire visible set. This requires a
regular file on non-rotational storage with at least 64 MiB per logical CPU,
all samples, no coordinate selection and no additional genotype, frequency
or depth work. An index is optional. An explicit value can exceed 128 within
the detected allocation limit.

The planner shares that CPU capacity between input/decompression and
parse/compute lanes, then applies file-descriptor and storage constraints.
I/O and ordered-output pools may contain more waitable pthread objects than N
so a blocked stage does not leave CPUs idle, but the complete process tree can
execute on at most N allowed CPUs. `--threads` is therefore not a promise about
the exact instantaneous pthread count. Concurrency is also bounded by storage
throughput, shard count, memory budget, and output bandwidth. Reporting both
requested and effective stage concurrency makes such limits visible.

Guidelines:

- create at least 4-8 ready shards per active worker, subject to a minimum
  useful byte/record span;
- allow more than 4,096 shards for very large files, but derive the cap from
  file size and memory rather than worker count alone;
- reuse persistent HTSlib reader contexts instead of opening a file per task;
- keep one persistent read-only descriptor per Plain VCF range worker and use
  `pread` for every assigned aligned range;
- compile immutable FORMAT/output requirements once per run and keep them out
  of the per-record hot path;
- batch accepted VCF lines at the ordered-commit seam and reuse worker-local
  BGZF compression contexts without changing compressed bytes;
- use worker-local scratch and mostly lock-free or sharded queues;
- keep completed payloads compact and spill large ordered text/BCF segments
  when the memory budget is reached;
- make NUMA placement and reader count tunable on multi-socket machines;
- distinguish compute scaling from page-cache or storage scaling in reports.

Hundreds of requested threads are not evidence of hundreds of useful reader
threads. The benchmark must record CPU utilisation and storage behaviour, and
the planner should stop increasing reader concurrency when profiling shows no
throughput gain.

## Implementation sequence and gates

1. **Complete in v0.11.0:** format/index inspection,
   scheduler/affinity CPU discovery, backend reporting, and a force-backend
   test option.
2. **Complete in v0.11.0:** plain VCF byte-range shards.
3. **Complete in v0.11.0:** TBI/CSI region shards for BGZF VCF and BCF.
4. **Complete in v0.11.1:** atomic, concurrency-safe automatic CSI
   construction using the effective thread budget.
5. **Complete in v0.11.2:** explicit CSI/TBI validation, protected invalid
   sidecars, and Plain VCF no-index policy.
6. **Complete in v0.11.3 for unfiltered `--counts`:** direct aligned-range
   VCF parsing and direct ordered-tabix GT counting without intermediate
   `bcf1_t` records; CPU-affinity and file-descriptor constrained workers.
7. **Complete in the v0.13.0 candidate:** compiled execution plans, fused
   DP/filter sample scans, batch VCF ordered commit, persistent Plain VCF
   descriptors, reusable deterministic BGZF compression contexts, an
   input-heavy text-parser allocation within the strict total CPU budget,
   and the seven high-frequency filters in the direct Plain/BGZF
   site-statistics and VCF-recode kernel.
8. **Complete in the v0.13.0 candidate:** replace complete in-memory indexed
   `RecordShard` payloads with bounded incremental
   `(shard_ordinal, chunk_ordinal)` publication.
9. **Complete in v0.14.1:** one strict stream CPU planner that
   accounts for the reader and HTSlib workers; a true serial one-thread path;
   common cancellation/failure gates; one parsed fixed-column/sample layout;
   worker-local reusable scratch; and precompiled small-population roles.
10. **Design decision locked in v0.14.1:** unify the semantic
    ordered-shard seam without forcing storage-native zero-copy adapters into
    one owned-string queue.
11. **Complete in v0.14.3:** enforce `--threads N` as a dynamic Linux CPU
    affinity budget inherited by bcftools children, explicitly account for
    hidden HTSlib/bcftools queue coordinators, force vendor BLAS runtimes to
    one thread, and allow I/O-waiting input/output pools to overlap without
    restoring the v0.14.2 CPU oversubscription bug.
12. Build one immutable capability/query plan for field requirements, fused
    eligibility, fallback reason, and logging.
13. **Implemented in v1.0.2 development:** ordered BGZF block ranges for
    fused scans, with shared reader sizing for equivalent CPU budgets.
14. Profile adaptive batches, analysis lanes, LD cache blocking, SIMD, and
    further ordered-commit work before implementation.

For every scientific-output step, VCFtools 0.1.17 remains the oracle. Routine
development starts with generated fixtures and the two real 23k fixtures.
The 230k input is used for stabilized performance A/B; the 2.3-million-record
subset is an 8/16-thread late exact gate. Local scaling stops at the machine's
32 available CPUs. The complete 11.23-million-record benchmark is reserved
for a later final-stage gate after explicit approval.

## Benchmark matrix

Primary performance input cases:

- BGZF VCF with TBI;
- the same BGZF bytes through a path with no index;
- uncompressed VCF;

BCF remains in compatibility and release gates, but is not the primary target
for text-parser optimization.

Each report contains original VCFtools 0.1.17, vcftools-ng at every requested
thread count, wall/user/system time, CPU percentage, maximum RSS, speedup,
record count, byte-comparison status, selected backend, effective stage
concurrency, storage type, cold/warm cache state, and repetitions.

Early performance A/B uses `1,8,16,32`; stabilized planner scaling uses
`1,2,4,8,12,16,24,28,32`, bounded by process CPU affinity. Original and its
golden artifacts are reused during development rather than rerun for every
candidate.
