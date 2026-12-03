"""Summarize the individually monitored, nonoverlapping dataset maps."""
import json,sys
from pathlib import Path
import pandas as pd
base,out=map(Path,sys.argv[1:])
rows=[]
for mode in ("original","blocked","ordinary"):
    loc=base/mode
    t=pd.read_csv(loc/"timing.csv")
    s=pd.read_csv(loc/"resource_samples.csv")
    c=pd.read_csv(loc/"configuration.csv").iloc[0]
    p=json.loads((loc/"process_totals.json").read_text())
    cpu=t.cpu.sum(); wall=c.map_seconds
    rows.append(dict(mode=mode,attempts=len(t),workers=c.workers,wall=p["wall"],map_seconds=wall,
      cpu_seconds=cpu,busy_cpus=cpu/wall,worker_utilization=cpu/wall/c.workers,
      peak_pss_gib=s.sum_pss.max()/2**30,peak_rss_gib=s.sum_rss.max()/2**30,
      max_sample_gap=s.elapsed.diff().max(),min_available_gib=s.host_available.min()/2**30,
      mean_elapsed=t.elapsed.mean(),median_elapsed=t.elapsed.median(),max_elapsed=t.elapsed.max(),
      prep=t.prep.mean(),fit=t.fit.mean(),observed=t.observed.mean(),calibration=t.calibration.mean(),
      ordinary_increment=t.ordinary_increment.mean(),endpoints=t.endpoints.mean(),
      max_scale_difference=t.scale_error.max(),warnings=t.warnings.notna().sum()))
    target=out/mode;target.mkdir(exist_ok=True)
    import shutil
    for f in ["status.csv","timing.csv","configuration.csv","resources.json","resource_samples.csv","process_totals.json"]:
        shutil.copy2(loc/f,target/f)
pd.DataFrame(rows).to_csv(out/"performance.csv",index=False)
