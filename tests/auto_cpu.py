"""Exercise same-user automatic CPU sharing with independent Linux processes."""
import errno
import os
from pathlib import Path
import signal
import subprocess
import sys
import tempfile
import time


def skip(reason):
    print("SKIP:", reason)
    raise SystemExit(77)


def sparse_mask():
    if not sys.platform.startswith("linux") or not hasattr(os, "sched_setaffinity"):
        skip("Linux CPU affinity required")
    for key in ("SLURM_CPUS_PER_TASK", "PBS_NP", "NSLOTS", "LSB_DJOB_NUMPROC"):
        if os.getenv(key, "").isdigit() and 0 < int(os.environ[key]) < 8:
            skip(f"{key} limits the job to fewer than 8 CPUs")
    cgroup = Path("/sys/fs/cgroup")
    paths = {cgroup}
    for line in Path("/proc/self/cgroup").read_text().splitlines():
        if line.startswith("0::/") and ".." not in Path(line[3:]).parts:
            node = cgroup / line[3:].lstrip("/")
            while node != cgroup:
                paths.add(node)
                node = node.parent
    for node in paths:
        if (node / "cpu.max").exists():
            quota, period = (node / "cpu.max").read_text().split()
            if quota != "max" and int(quota) < 8 * int(period):
                skip("cgroup CPU quota below 8")
    if (cgroup / "cpu/cpu.cfs_quota_us").exists():
        quota = int((cgroup / "cpu/cpu.cfs_quota_us").read_text())
        if 0 < quota < 8 * int((cgroup / "cpu/cpu.cfs_period_us").read_text()):
            skip("cgroup CPU quota below 8")
    cores = {}
    for cpu in sorted(os.sched_getaffinity(0)):
        path = Path(f"/sys/devices/system/cpu/cpu{cpu}/topology/thread_siblings_list")
        cores.setdefault(path.read_text().strip(), cpu)
    if len(cores) < 8:
        skip("need eight visible physical cores")
    cpus = list(cores.values())
    return {cpus[i * (len(cpus) - 1) // 7] for i in range(8)}


def allocation(value):
    cpus = []
    for item in value.split(","):
        lo, _, hi = item.partition("-")
        cpus.extend(range(int(lo), int(hi or lo) + 1))
    if len(set(cpus)) != len(cpus):
        raise AssertionError(f"overlapping CPU allocation: {value}")
    return set(cpus)


def wait_for_keep(proc, fifo, log):
    # --vcf is probed before affinity setup. The sample list opens after
    # setup, so a successful FIFO connection is a deterministic ready signal.
    deadline = time.monotonic() + 5
    while proc.poll() is None and time.monotonic() < deadline:
        try:
            fd = os.open(fifo, os.O_WRONLY | os.O_NONBLOCK)
            return os.fdopen(fd, "wb")
        except OSError as exc:
            if exc.errno != errno.ENXIO:
                raise
            time.sleep(0.01)
    raise AssertionError(f"{fifo.name}: not waiting for --keep\n{log.read_text()}")


def run(binary, work, mask):
    source = work / "tiny.vcf"
    source.write_text(
        '##fileformat=VCFv4.2\n##contig=<ID=chr1,length=10>\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n'
        'chr1\t1\t.\tA\tG\t60\tPASS\t.\tGT\t0/1\t0/0\n')
    env = {k: v for k, v in os.environ.items()
           if not k.startswith("VCFTOOLS_NG_TEST_") and k != "VCFTOOLS_NG_CPU_PLACEMENT"}
    live = []

    def start(name, threads, peers=None, *, fixed=None, requested=None, extra=None,
              placement=None, short=False):
        fifo = work / (name + ".keep")
        log = work / (name + ".stderr")
        os.mkfifo(fifo)
        cmd = [binary, "--vcf", source, "--counts", "--keep", fifo, "--out", work / name]
        if peers is None:
            cmd.extend(["-t" if short else "--threads", str(requested or threads)])
        child_env = env | (extra or {})
        if placement:
            child_env["VCFTOOLS_NG_CPU_PLACEMENT"] = placement
        with log.open("wb") as err:
            proc = subprocess.Popen(cmd, env=child_env, stderr=err, stdout=subprocess.DEVNULL)
        live.append((proc, None))
        writer = wait_for_keep(proc, fifo, log)
        live[-1] = (proc, writer)

        text = log.read_text()
        info = dict(line.split(": ", 1) for line in text.splitlines() if ": " in line)
        actual = os.sched_getaffinity(proc.pid)
        if (info.get("Effective threads") != str(threads) or len(actual) != threads
                or not actual <= mask):
            raise AssertionError(f"{name}: expected {threads} CPUs in {mask}, got {actual}\n{text}")
        if placement:
            if "CPU group jobs" in info or "CPU allocation" in info:
                raise AssertionError(f"{name}: override should skip coordination\n{text}")
            if placement == "compact" and set(sorted(mask)[:threads]) != actual:
                raise AssertionError(f"compact placement changed: {actual}")
        else:
            if "CPU coordination unavailable" in text:
                skip("OFD coordination not supported on this system")
            if allocation(info.get("CPU allocation", "")) != actual:
                raise AssertionError(f"{name}: logged and live masks disagree\n{text}")
            if info.get("Auto peers") != (str(peers) if peers is not None else None):
                raise AssertionError(f"{name}: wrong automatic peer count\n{text}")
            if fixed is not None and (
                    info.get("CPU group explicit") != str(fixed)
                    or info.get("CPU group jobs") != str((peers or 0) + fixed)):
                raise AssertionError(f"{name}: wrong group membership\n{text}")
        return proc, writer

    def kill(proc, writer):
        proc.kill()
        if proc.wait(timeout=5) != -signal.SIGKILL:
            raise AssertionError("worker exited before SIGKILL")
        writer.close()

    def finish(name, threads, peers=None, **options):
        proc, writer = start(name, threads, peers, **options)
        with writer:
            writer.write(b"S1\n")
        if proc.wait(timeout=5) != 0:
            raise AssertionError((work / (name + ".stderr")).read_text())
        return (work / (name + ".frq.count")).read_bytes()

    def partition(*jobs):
        sets = [os.sched_getaffinity(p.pid) for p, _ in jobs]
        cpus = set.union(*sets)
        if cpus != mask or len(cpus) != sum(map(len, sets)):
            raise AssertionError(f"jobs did not partition {mask}: {sets}")

    try:
        first = start("first", 8, 1)
        second = start("second", 4, 2)
        kill(*second)
        replacement = finish("replacement", 4, 2)
        # A request above the automatic half-share must keep its own budget.
        explicit = finish("explicit", 6)
        survivor = start("survivor", 4, 2)
        kill(*first)
        arrived = start("arrived", 4, 2)
        placement = [os.sched_getaffinity(p.pid) for p, _ in (survivor, arrived)]
        if set.union(*placement) != mask or set.intersection(*placement):
            raise AssertionError(f"freed CPUs were not reused: {placement}")
        kill(*survivor)
        kill(*arrived)
        alone = finish("alone", 8, 1)
        if not alone or not alone == explicit == replacement:
            raise AssertionError("counts changed between automatic and explicit budgets")

        a = start("a", 3, fixed=1)
        b = start("b", 2, fixed=2, short=True)
        c = start("c", 3, fixed=3)
        partition(a, b, c)
        # A further large request can overlap, but never lose its budget.
        if finish("over", 8, fixed=4, requested=99) != alone:
            raise AssertionError("oversubscribed result changed")
        kill(*b)
        d = start("d", 2, fixed=3)
        partition(a, c, d)
        for job in (d, a, c):
            kill(*job)

        left = start("left", 3, fixed=1)
        right = start("right", 2, fixed=2)
        mixed = start("mixed", 3, 1, fixed=2)
        partition(left, right, mixed)
        # Different inherited budgets must not discover this group.
        limited = {"SLURM_CPUS_PER_TASK": "4"}
        if finish("quota", 4, 1, fixed=0, extra=limited) != alone:
            raise AssertionError("limited automatic result changed")
        if finish("cap", 4, fixed=1, requested=12, extra=limited) != alone:
            raise AssertionError("limited explicit result changed")
        for mode in ("compact", "balanced"):
            if finish(mode, 3, placement=mode) != alone:
                raise AssertionError("external placement result changed")
        for job in (left, right, mixed):
            kill(*job)
        singles = [start(f"one-{i}", 1, fixed=i + 1) for i in range(8)]
        partition(*singles)
        for job in singles:
            kill(*job)
        if finish("recovered", 8, 1, fixed=0) != alone:
            raise AssertionError("coordination slots not recovered")
    finally:
        for proc, writer in live:
            if proc.poll() is None:
                proc.kill()
                proc.wait(timeout=5)
            if writer is not None:
                writer.close()


if __name__ == "__main__":
    try:
        selected = sparse_mask()
        os.sched_setaffinity(0, selected)
    except OSError as exc:
        skip(f"cannot select physical CPUs: {exc}")
    if sys.argv[1] == "--gate":
        for key in list(os.environ):
            if key.startswith("VCFTOOLS_NG_TEST_") or key == "VCFTOOLS_NG_CPU_PLACEMENT":
                del os.environ[key]
        raise SystemExit(subprocess.run([sys.argv[2]], timeout=20).returncode)
    with tempfile.TemporaryDirectory(prefix="vcftools-ng-auto-cpu-") as tmp:
        run(Path(sys.argv[1]).resolve(), Path(tmp), selected)
    print("AUTO_CPU_PASS")
