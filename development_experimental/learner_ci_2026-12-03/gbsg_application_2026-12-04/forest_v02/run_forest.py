"""Run (or resume) the forest chains and record their time, memory and progress."""
import csv
import fcntl
import importlib.util
import os
from pathlib import Path
import resource
import subprocess
import time
from datetime import datetime, timezone

here = Path(__file__).resolve().parent
study = here.parent
root = study.parents[2]
if Path.cwd().resolve() != root:
    raise SystemExit("Start in the forestsearch repository root.")
# Reuse the read-only Linux process accounting functions from the v01 driver.
# Avoid writing Python cache files in the original application directory.
import sys
sys.dont_write_bytecode = True
spec = importlib.util.spec_from_file_location("gbsg_accounting", study / "run_precision.py")
account = importlib.util.module_from_spec(spec)
spec.loader.exec_module(account)
scratch = root / "dev/scratch/gbsg_three_methods_20261204"
scratch.mkdir(exist_ok=True, parents=True)
stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
lock = (scratch / "precision.lock").open("a")
fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
directory = scratch / "runs" / stamp
directory.mkdir(parents=True)
env = dict(account.env)
env["R_LIBS"] = str(root / "dev/scratch/package_api_20261204/lib") + os.pathsep + env.get("R_LIBS","")
base = scratch / "checkpoints"
def counts():
    return [sum(1 for _ in base.glob(f"*/{rung}/[0-9][0-9]-*.rds")) for rung in "ABC"]
initial = counts()
peak = single = procs = 0
available = account.available_kib()
initial_load = os.getloadavg()[0]
minimum = available
first = None
start = time.monotonic()
with (directory / "precision.log").open("wb") as log, (directory / "samples.csv").open("w") as samples:
    proc = subprocess.Popen(["nice","-n","10","Rscript","--vanilla",here / "run_forest.R","run"],
                            env=env, stdout=log, stderr=subprocess.STDOUT)
    writer = csv.writer(samples, lineterminator="\n")
    writer.writerow(["seconds","processes","rss_kib","max_process_rss_kib","host_available_kib","A","B","C"])
    while True:
        n, rss, individual = account.process_tree(proc.pid)
        now = time.monotonic() - start
        avail = account.available_kib()
        c = counts()
        writer.writerow([round(now,2), n, rss, individual, avail, *c])
        samples.flush()
        if first is None and sum(c)>sum(initial):
            first = round(now,2)
        procs, peak, single, minimum = max(procs,n), max(peak,rss), max(single,individual), min(minimum,avail)
        if proc.poll() is not None:
            break
        time.sleep(3)
usage = resource.getrusage(resource.RUSAGE_CHILDREN)
row = dict(start_utc=stamp, wall_seconds=round(now,2), cpu_seconds=round(usage.ru_utime+usage.ru_stime,2),
           workers=16, numeric_threads=1, max_processes=procs, peak_tree_rss_kib=peak,
           peak_single_rss_kib=single, initial_available_kib=available, min_available_kib=minimum,
           initial_load_1min=initial_load, first_checkpoint_seconds=first, initial_checkpoints=sum(initial),
           final_checkpoints=sum(c), exit_code=proc.returncode)
target = here / "results" / "resource_runs.csv"
prev = []
if target.exists():
    with target.open() as f: prev = list(csv.DictReader(f))
tmp = target.with_suffix(".tmp")
with tmp.open("w") as f:
    writer = csv.DictWriter(f, fieldnames=list(row), lineterminator="\n")
    writer.writeheader()
    writer.writerows(prev+[row])
tmp.replace(target)
print(row, flush=True)
if proc.returncode:
    raise SystemExit(f"Forest run failed: {directory / 'precision.log'}")
