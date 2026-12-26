"""Run a Linux thread-budget test and sample the entire process tree."""

import argparse
import os
import re
import subprocess
import time


def live_tasks(root):
    pending = [root]
    seen = set()
    while pending:
        pid = pending.pop()
        if pid in seen:
            continue
        seen.add(pid)
        task_dir = "/proc/{}/task".format(pid)
        try:
            tids = os.listdir(task_dir)
        except (FileNotFoundError, ProcessLookupError):
            continue  # The process exited after reading its parent's children.
        for tid in tids:
            path = task_dir + "/" + tid
            try:
                # A child is listed under the particular thread that forked it.
                with open(path + "/children") as children:
                    pending.extend(map(int, children.read().split()))
                with open(path + "/status") as status:
                    fields = dict(
                        line.split(":", 1) for line in status
                        if line.startswith(("State:", "Cpus_allowed:",
                                            "Cpus_allowed_list:"))
                    )
            except (FileNotFoundError, ProcessLookupError):
                continue  # The thread exited during this sample.
            if fields["State"].split()[0] in ("Z", "X", "x"):
                continue
            mask = int(fields["Cpus_allowed"].replace(",", ""), 16)
            yield pid, tid, mask, fields["Cpus_allowed_list"].strip()


def sample(args):
    # Start the sampler before the executable, but ignore startup and initial
    # affinity until vcftools-ng confirms that it has applied the budget.
    marker = re.compile(b"^Effective threads: %d\n" % args.budget, re.MULTILINE)
    startup = b""
    ready = sampled = sampled_child = False
    with open(args.prefix + ".stdout", "wb") as out, \
            open(args.prefix + ".stderr", "wb") as err, \
            open(err.name, "rb") as log, \
            subprocess.Popen(args.command, stdout=out, stderr=err) as proc:
        while proc.poll() is None:
            if not ready:
                startup += log.read()
                ready = marker.search(startup) is not None
            if ready:
                # Count the union per snapshot. Disjoint one-CPU masks also
                # violate a budget of one, even though each mask alone fits.
                union = 0
                for pid, tid, mask, allowed in live_tasks(proc.pid):
                    sampled = True
                    sampled_child |= pid != proc.pid
                    union |= mask
                    count = bin(union).count("1")
                    if count > args.budget:
                        raise SystemExit(
                            "CPU budget exceeded: effective={} union={} "
                            "pid={} tid={} allowed={}".format(
                                args.budget, count, pid, tid, allowed))
            time.sleep(0.001)
    if proc.returncode:
        raise SystemExit("vcftools-ng failed: exit {}".format(proc.returncode))
    if not sampled:
        raise SystemExit("No live CPU affinity samples after Effective threads")
    if args.expect_child and not sampled_child:
        raise SystemExit("No live auto-index child sampled")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--expect-child", action="store_true")
    parser.add_argument("budget", type=int)
    parser.add_argument("prefix")
    parser.add_argument("command", nargs=argparse.REMAINDER)
    sample(parser.parse_args())
