# Release workflow

This workflow keeps vcftools-ng releases reproducible without forcing every
release to have identical prose or benchmarks. Expensive release qualification
is separate from the permanent three-scenario development gate.

## 1. Freeze a candidate

- Choose the release version and a short highlight subtitle.
- Finish the three-scenario 1/2/4/8/16/32-thread development gate.
- Update the binary/CMake version and build the exact candidate that will be
  benchmarked and packaged.
- Record the source commit or candidate tree identity. Do not change runtime
  code after the final matrix without rerunning affected gates.

## 2. Correctness and safety

- Run the full CTest suite.
- Run the full ASan/UBSan suite.
- Run any new real-data golden gates introduced by the release.
- Exercise SNPs, indels, multiallelic records and sample subsetting in the
  regular compatibility suite. The archived 205-sample caller-specific data
  no longer has a separate test or affects release eligibility.
- Preserve new Original goldens locally and commit their SHA-256 identities,
  commands, timings, and compact evidence.
- Document intentionally inherited Original defects and combinations rejected
  because Original output is corrupt or undefined.

## 3. Full four-scenario qualification

Run only after explicit release authorization:

1. BGZF VCF + valid TBI;
2. BGZF VCF + automatic CSI;
3. Plain VCF;
4. BCF using the default adaptive policy.

The [v1.0.2 driver](../benchmarks/run-release-v102.py) checks the new
archive and the previous input locks. For the BGZF automatic-CSI scenario,
start with no input sidecar on each trial. The automatic backend can split
BGZF blocks directly, so record whether an index was built. The portable
smoke test exercises both an independent scan and a selective query that
builds CSI.

The [v1.0.1 driver](../benchmarks/run-release-v101.py) uses the same four
scenarios with independent locks for the new archive. Use
[the original v1 driver](../benchmarks/run-release-v1.py) to verify v1.0.0. The historical v0.14.1
and v0.14.2 drivers have different thread sets or reuse rules. They do not
implement the EPYC release gate. The new development runner covers three
scenarios on 230k records and does not qualify a release.

Starting with v1.0.0, add an invocation with no thread option to the EPYC matrix of
explicit 1/2/4/8/16/32/48/64/96/128/192 threads. Record the effective CPU
budget independently of the request. Compare each default to the fastest
measured explicit setting for that build, and compare explicit results at
matching allocations. Keep strict serial execution and at most three
vcftools-ng repeats per release row. Reuse a retained Original oracle when its version, input hashes, workload
and compatibility contract are unchanged. Timing comparisons require a
matching [server baseline](server-baseline.zh-CN.md) on the same host.
When no compatible timing exists, report absolute time and omit speedup. The driver must validate every locked
artifact first and stop rather than regenerate or overwrite it. If any of
those identities intentionally changes, Original is measured once per
distinct input format. The two BGZF scenarios share the same Original oracle
and timing. The automatic-CSI row starts from an independent path without a
sidecar on every run, so its time includes CSI construction only when the
adaptive policy selects construction. The BCF row does not encode index state
in its scenario name: the default policy chooses the fastest known backend
for the workload and the log records that choice.

For [v1.0.1](versions/v1.0.1.md) the complete requalification included
three fresh Original runs and all 144 candidates. The additional
[variant checks](../benchmarks/check-v101-cultivar.py) cover both whole
files for counts and use fixed subsets for recoding.

The first candidate repeat for every scenario/thread must pass byte comparison
before later repeats begin. A row whose first application wall time exceeds
1,800 seconds runs once. Otherwise every row runs twice; when either of the
first two runs exceeds 600 seconds and their symmetric difference is below
10%, repeat three is skipped. Faster or more variable rows run three times.
Every skip is machine-readable and summaries expose the actual run count. The
release driver compares every completed repeat. Inputs, original indexes,
actual golden outputs, and output hashes must
remain available after the run. Large artifacts stay local; compact TSV,
manifest, environment, and reproduction scripts are committed.

A release that changes only help, logging, packaging, or another
non-scientific surface may inherit the most recent hash-locked full matrix
when the release owner explicitly authorizes it. Such a release must still
pass the complete Release and ASan/UBSan suites, its affected feature
regressions, the permanent three-scenario development gate, and portable
package verification. README, technical records, and Release notes must label
the full-data values as inherited and must not present them as new
measurements.

For v1.0.2 the final published matrix uses the first pass only. Run
`GATE_ONLY=1` to reproduce its 48 comparisons. Report individual wall
times and avoid claims about repeatability. The release tag captures
the initial publication. The current report closes qualification at
one measurement per setting.

Use `GATE_ONLY=1` for staged qualification. Publication may proceed only after all first-repeat
candidate gates pass (48 on EPYC, with four scenarios, eleven explicit budgets and one default per scenario).
Documentation and Release notes must then label every
value as single-run, state that follow-up repeats are pending, and avoid
multi-run mean or monotonic-scaling claims. Resume later with `GATE_ONLY=0`; completed
Original and first-repeat records are hash-validated and skipped. Commit the
final adaptive-repeat summary to master when it completes.

The v0.14.2 unified portable implementation is
`benchmarks/run-v0142-unified-full-ab.sh`. It hard-validates complete inputs,
runs versions serially with rotating order, records both application and
post-`sync -f` durable time, and removes each large output only after its
size/SHA-256/site-count gate passes. One run is retained per row; performance
differences within 5% are treated as effectively tied. This 5% band never
applies to scientific output, which remains an exact byte contract.

## 4. User-facing records

- Update `README.md` and `README.zh-CN.md` together.
- Keep visible language-switch links at the top of both files.
- Update the parameter compatibility matrix, version history, technical
  version record, release notes, benchmark summary, and known limitations.
- Include commands, test workload, Original policy, CPU/RSS, speedups,
  exactness, host environment, and links to machine-readable results.

## 5. Portable package

- Build the Linux x86_64 archive on the CentOS 7/manylinux2014 baseline.
- Verify its SHA-256.
- Test extraction, `--version`, bundled bcftools, runtime dependencies, a
  real-data compatibility smoke test, and automatic CSI in clean CentOS 7 and
  Ubuntu 20.04 containers.
- Use `packaging/linux-x86_64/test-portable.sh` so both clean-container checks
  stay identical across releases.
- Keep the archive layout (`bin`, `lib`, `libexec`) intact.

## 6. Publish

1. Commit all code, bilingual documentation, scripts, and compact evidence to
   direct `master`.
2. Push and verify `origin/master`.
3. Create the annotated release tag.
4. Create a GitHub Release named
   `vX.Y.Z — Highlight subtitle`.
5. Upload the portable archive and checksum.
6. Verify the public release body, assets, download links, source commit,
   README language links, and displayed version.

For a staged qualification release, the tag records the fully gated runtime
candidate while the later repeat-only evidence is a documentation update on
master. Runtime code must not change during the continuation; otherwise the
affected release matrix must restart from a newly frozen candidate.

If any validation or public verification fails, fix it and repeat the affected
stage. A release is complete only when source, documentation, benchmark
evidence, package, tag, and GitHub Release all describe the same version.
