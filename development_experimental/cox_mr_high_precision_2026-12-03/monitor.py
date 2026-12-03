"""Measure the R process tree under Linux. Run from the forestsearch root."""
import csv, json, os, resource, subprocess, sys, time
from pathlib import Path
import psutil
script, out, mode = sys.argv[1:]
out = Path(out)
out.mkdir(parents=True,exist_ok=True)
env = {**os.environ, **dict.fromkeys(["OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS","VECLIB_MAXIMUM_THREADS","OMP_THREAD_LIMIT"],"1")}
limits = {}
cg = Path("/sys/fs/cgroup" + Path("/proc/self/cgroup").read_text().strip().split("::")[-1])
while cg.is_relative_to("/sys/fs/cgroup"):
    limits[str(cg)] = {n:(cg/n).read_text().strip() for n in ("cpu.max","memory.max","memory.high","pids.max","pids.current","cpuset.cpus.effective") if (cg/n).exists()}
    cg = cg.parent
resources = dict(physical=psutil.cpu_count(logical=False),logical=psutil.cpu_count(),affinity=sorted(os.sched_getaffinity(0)),mem_available=psutil.virtual_memory().available,mem_total=psutil.virtual_memory().total,limits=limits,nofile=resource.getrlimit(resource.RLIMIT_NOFILE),nproc=resource.getrlimit(resource.RLIMIT_NPROC),address_space=resource.getrlimit(resource.RLIMIT_AS),load=os.getloadavg())
(out/"resources.json").write_text(json.dumps(resources,indent=2))
start=time.monotonic()
job=subprocess.Popen(["Rscript","--vanilla",script,str(out),mode],env=env)
parent=psutil.Process(job.pid)
with (out/"resource_samples.csv").open("w") as f:
    w=csv.writer(f); w.writerow(["elapsed","processes","sum_rss","sum_pss","max_threads","live_cpu_seconds","host_available","host_cpu_percent"])
    psutil.cpu_percent()
    while job.poll() is None:
        rss=pss=threads=cpu=count=0
        for p in [parent,*parent.children(recursive=True)]:
            try:
                mem=p.memory_full_info(); ct=p.cpu_times()
                rss+=mem.rss; pss+=mem.pss; cpu+=ct.user+ct.system
                threads=max(threads,p.num_threads()); count+=1
            except (psutil.NoSuchProcess,ProcessLookupError): pass
        w.writerow([time.monotonic()-start,count,rss,pss,threads,cpu,psutil.virtual_memory().available,psutil.cpu_percent()]); f.flush()
        time.sleep(1)
r=resource.getrusage(resource.RUSAGE_CHILDREN)
(out/"process_totals.json").write_text(json.dumps(dict(wall=time.monotonic()-start,cpu_user=r.ru_utime,cpu_system=r.ru_stime,exit=job.returncode),indent=2))
sys.exit(job.returncode)
