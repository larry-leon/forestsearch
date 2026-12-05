"""Run/resume both fixed GBSG analyses. Linux, from the forestsearch checkout.

    python3 development_experimental/learner_ci_2026-12-03/gbsg_application_2026-12-04/run_precision.py

Each learner owns its checkpoints. Durable logs and the resource samples from
each invocation are kept separately. The monitor reads only process accounting.
"""
import csv
from datetime import datetime, timezone
import fcntl
import os
from pathlib import Path
import resource
import subprocess
import time

study = Path(__file__).resolve().parent
root = study.parents[2]
scratch = root / "dev/scratch/gbsg_application_20261204"
results = study / "results"
ids = ("DINA", "GRF")
workers_per_fit = 16
sample_seconds = 3
env = os.environ.copy()
lib = root / "dev/scratch/package_api_20261204/lib"
if lib.is_dir():
    env["R_LIBS"] = os.pathsep.join(filter(None, [str(lib), env.get("R_LIBS")]))
for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
                 "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    env[variable] = "1"

def available_kib():
    for line in Path("/proc/meminfo").read_text().splitlines():
        if line.startswith("MemAvailable:"):
            return int(line.split()[1])

def process_tree(pid):
    """Read the driver's descendants without reading command lines or working directories."""
    seen = set()
    pending = [pid]
    rss = []
    while pending:
        current = pending.pop()
        if current in seen:
            continue
        seen.add(current)
        proc = Path("/proc") / str(current)
        try:
            status = (proc / "status").read_text().splitlines()
            kb = next((int(line.split()[1]) for line in status if line.startswith("VmRSS:")), 0)
            rss.append(kb)
            for f in (proc / "task").glob("*/children"):
                try:
                    pending.extend(int(i) for i in f.read_text().split())
                except FileNotFoundError:
                    pass
        except (FileNotFoundError, ProcessLookupError):
            pass
    return len(rss), sum(rss), max(rss, default=0)

def checkpoints(learner):
    path = scratch / "checkpoints" / learner / "analysis"
    return {rung: len(list((path / rung).glob("[0-9][0-9]-*.rds"))) for rung in "ABC"}

def atomic_rows(path, rows):
    partial = path.with_suffix(".tmp")
    with partial.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    partial.replace(path)

def run():
    if Path.cwd().resolve() != root:
        raise SystemExit("Start from the forestsearch checkout.")
    scratch.mkdir(parents=True, exist_ok=True)
    results.mkdir(exist_ok=True)
    lock = (scratch / "active.lock").open("a")
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    subprocess.run(["Rscript", "--vanilla", str(study / "application.R"), "preflight"],
                   env=env, check=True)
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    directory = scratch / "runs" / stamp
    directory.mkdir(parents=True)
    start = time.monotonic()
    initial_load = os.getloadavg()[0]
    initial_available = available_kib()
    before = {i: sum(checkpoints(i).values()) for i in ids}
    first = {}
    procs = {}
    for i in ids:
        with (directory / f"{i}.log").open("wb") as log:
            procs[i] = subprocess.Popen(["nice", "-n", "10", "Rscript", "--vanilla",
                str(study / "application.R"), "run-one", i, str(workers_per_fit)],
                stdout=log, stderr=subprocess.STDOUT, env=env)
    stats = {i: dict(peak_tree_rss_kib=0, peak_single_rss_kib=0, max_processes=0) for i in ids}
    ended = {}
    peak_combined = 0
    min_available = initial_available
    with (directory / "samples.csv").open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["seconds", "learner", "processes", "tree_rss_kib",
                         "max_single_rss_kib", "available_kib", "A", "B", "C"])
        while len(ended) < len(ids):
            elapsed = time.monotonic() - start
            available = available_kib()
            min_available = min(min_available, available)
            combined = 0
            for i, proc in procs.items():
                count, total, largest = process_tree(proc.pid)
                combined += total
                metrics = stats[i]
                metrics["peak_tree_rss_kib"] = max(metrics["peak_tree_rss_kib"], total)
                metrics["peak_single_rss_kib"] = max(metrics["peak_single_rss_kib"], largest)
                metrics["max_processes"] = max(metrics["max_processes"], count)
                c = checkpoints(i)
                if i not in first and sum(c.values()) > before[i]:
                    first[i] = (round(elapsed, 2), total)
                writer.writerow([round(elapsed, 2), i, count, total, largest, available, *c.values()])
                if i not in ended and proc.poll() is not None:
                    ended[i] = round(elapsed, 2)
            peak_combined = max(peak_combined, combined)
            f.flush()
            if len(ended) < len(ids):
                time.sleep(sample_seconds)
    rows = []
    usage = resource.getrusage(resource.RUSAGE_CHILDREN)
    for i in ids:
        detected, first_rss = first.get(i, ("", ""))
        rows.append(dict(launch_utc=stamp, learner=i, max_workers=workers_per_fit,
            threads_per_worker=1, sample_seconds=sample_seconds, initial_checkpoints=before[i],
            final_checkpoints=sum(checkpoints(i).values()), elapsed_seconds=ended[i],
            first_new_checkpoint_detected_seconds=detected, first_checkpoint_tree_rss_kib=first_rss,
            **stats[i], combined_peak_tree_rss_kib=peak_combined, initial_load_1min=initial_load,
            initial_available_kib=initial_available, min_available_kib=min_available,
            combined_driver_cpu_user_seconds=round(usage.ru_utime, 2),
            combined_driver_cpu_system_seconds=round(usage.ru_stime, 2), exit_code=procs[i].returncode))
    atomic_rows(directory / "resources.csv", rows)
    target = results / "resource_runs.csv"
    previous = []
    if target.exists():
        with target.open() as f:
            previous = list(csv.DictReader(f))
    atomic_rows(target, previous + rows)
    print(f"Resources and exit codes saved to {target}. Logs in {directory}", flush=True)
    if any(p.returncode for p in procs.values()):
        raise SystemExit("A learner command failed. Inspect its saved log before resuming.")

if __name__ == "__main__":
    run()
