"""Summarize the production monitor records available through a milestone."""
from pathlib import Path
import argparse,json
import pandas as pd

def collect(run,folder,n):
    rows=[]
    for s in sorted(run.glob("stage-*-*")):
        if int(s.name.split("-")[1])>n or not (s/"process_totals.json").exists():continue
        cpu=json.loads((s/"process_totals.json").read_text());limits=json.loads((s/"resources.json").read_text())
        samples=pd.read_csv(s/"resource_samples.csv")
        rows.append(dict(session=s.name,stage_per_gap=int(s.name.split("-")[1]),exit_status=cpu["exit"],
            wall_seconds=cpu["wall"],user_cpu_seconds=cpu["cpu_user"],system_cpu_seconds=cpu["cpu_system"],
            mean_cpu_cores=(cpu["cpu_user"]+cpu["cpu_system"])/cpu["wall"],peak_sum_pss_gib=samples.sum_pss.max()/2**30,
            peak_sum_rss_gib=samples.sum_rss.max()/2**30,peak_processes=samples.processes.max(),
            initial_memory_available_gib=limits["mem_available"]/2**30,
            physical_cores=limits["physical"],affinity_cpus=len(limits["affinity"])))
    pd.DataFrame(rows).to_csv(folder/"runtime.csv",index=False)
    tr=pd.read_csv(folder/"trials.csv.gz")
    tr.groupby(["source","k"]).elapsed.agg(["count","mean","median","max"]).reset_index().to_csv(folder/"dataset_timing.csv",index=False)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("run",type=Path);p.add_argument("folder",type=Path);p.add_argument("n",type=int)
    a=p.parse_args();collect(a.run,a.folder,a.n)
