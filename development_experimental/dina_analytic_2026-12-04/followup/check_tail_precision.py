"""Check paired numerical resolutions on explicitly selected case/gap cells."""
import argparse
import hashlib
import json
import os
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
import tempfile
import time

# Import the validated driver first so its one-thread settings precede numpy/BLAS.
import run_calibrated_oc as driver
import numpy as np
import pandas as pd


HERE = Path(__file__).resolve().parent
REFINEMENTS = {"cal14": (13,14,8), "outer16": (16,13,8)}
COMPARISONS = {"audit": (("fine","tail"), ("tail","final")),
               "calibration": (("tail","cal14"),), "outer": (("final","outer16"),)}
METRICS = {"covered", "mr_bias", "distance", "q95", "lower"}
PAIRED_METRICS = {"difference_covered", "difference_mr", "difference_distance",
                  "difference_q95", "difference_lower"}
KEY = ["case","k","procedure","target","condition","metric"]


def signatures():
    # Match the main driver's checkpoint signature exactly. The refinement
    # checker has its own signature so it cannot replace a campaign checkpoint.
    sources = [Path(driver.__file__), HERE/"ordinary_calibration.py", HERE/"grf_ledger.csv",
               *sorted(HERE.glob("*.cpp")), *[HERE.parent/name for name in
               ("operating_characteristics.py","region_moments.cpp","gaussian_moments.py")],
               *sorted((HERE.parent/"inputs").glob("*.csv"))]
    hashes = {f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in sources}
    main_sig = hashlib.sha256(json.dumps(hashes,sort_keys=True).encode()).hexdigest()[:16]
    extension = {**hashes, Path(__file__).name:hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    ext_sig = hashlib.sha256(json.dumps(extension,sort_keys=True).encode()).hexdigest()[:16]
    return main_sig, ext_sig, extension


def atomic_csv(data, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=path.parent, prefix=path.name+".", suffix=".partial",
                                     mode="w", delete=False) as part:
        tmp = Path(part.name)
    try:
        data.to_csv(tmp, index=False, float_format="%.17g")
        os.replace(tmp, path)
    finally:
        tmp.unlink(missing_ok=True)


def refinement(job):
    case,k,level,s,path = job
    # The added mapping lives only in this worker's memory. The calculation
    # and all seed conventions come directly from run_calibrated_oc.integrate.
    driver.LEVELS.update(REFINEMENTS)
    start = time.monotonic()
    data = driver.integrate(case,k,level,s)
    data["seconds"] = time.monotonic()-start
    atomic_csv(data,path)
    return path, data.seconds.iloc[0]


def baseline_archive(directory, signature):
    settings = directory/"settings.json"
    raw = directory/"scrambles.csv"
    if settings.is_file() and raw.is_file() and json.loads(settings.read_text())["cache_signature"] == signature:
        return pd.read_csv(raw, float_precision="round_trip")
    return None


def read_checkpoint(path, archive, case, k, level, s):
    if path.is_file():
        rows = pd.read_csv(path, float_precision="round_trip")
    elif archive is not None:
        rows = archive[(archive.case==case)&(archive.k==k)&(archive.level==level)&(archive.scramble==s)]
    else:
        rows = pd.DataFrame()
    if rows.empty:
        raise FileNotFoundError(f"Missing signed baseline {path}; complete that main-driver cell first.")
    if any(not (rows[key] == val).all() for key,val in
           [("case",case),("k",k),("level",level),("scramble",s)]):
        raise ValueError(f"Checkpoint identity mismatch in {path}")
    return rows[rows.metric.isin(METRICS | PAIRED_METRICS)]


def ratio_and_residuals(numerator, denominator):
    if denominator.sum() <= 0:
        return np.nan, numerator*np.nan
    value = numerator.sum()/denominator.sum()
    return value, (numerator-value*denominator)/denominator.mean()


def compare(low, high, scrambles):
    raw = low.merge(high,on=KEY+["scramble"],how="outer",suffixes=("_low","_high"),
                    validate="one_to_one",indicator=True)
    if not (raw["_merge"] == "both").all():
        raise ValueError("The resolutions did not return the same summary rows.")
    raw = raw.drop(columns="_merge")
    rows = []
    for key, g in raw.groupby(KEY, sort=False):
        g = g.sort_values("scramble")
        if list(g.scramble) != scrambles:
            raise ValueError(f"Incomplete scramble pairing for {key}")
        row = dict(zip(KEY,key))
        estimates, residuals = {}, {}
        for side in ("low","high"):
            v,res = ratio_and_residuals(g[f"numerator_{side}"],g[f"denominator_{side}"])
            estimates[side] = v
            residuals[side] = res
            row[f"level_{side}"] = g[f"level_{side}"].iloc[0]
            row[f"estimate_{side}"] = v
            row[f"scramble_se_{side}"] = res.sem()
            for field in ("numerator","denominator","n_valid","total_mass","total_nodes"):
                row[f"{field}_{side}"] = g[f"{field}_{side}"].sum()
        row.update(scrambles=len(g), shift=estimates["high"]-estimates["low"],
                   paired_se=(residuals["high"]-residuals["low"]).sem())
        rows.append(row)
    return raw, pd.DataFrame(rows)


def cell(value):
    try:
        case, gap = value.split(":")
        k = int(gap)
    except ValueError:
        raise argparse.ArgumentTypeError("A cell must be case:gap, for example dina:-1")
    if case not in driver.CASES or k not in (-1,0,1) or (case=="threshold" and k!=0):
        raise argparse.ArgumentTypeError("Use dina or grf at -1, 0, +1, or threshold:0")
    return case,k


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cells", type=cell, nargs="+",required=True,metavar="CASE:GAP")
    p.add_argument("--mode",choices=COMPARISONS,nargs="+",required=True)
    p.add_argument("--scramble-ids",type=int,nargs="+",default=list(range(8)))
    p.add_argument("--workers",type=int,default=1)
    p.add_argument("--cache",type=Path,required=True,help="Root supplied to the signed main driver.")
    p.add_argument("--base-results",type=Path,default=HERE/"results",
                   help="Fallback signed main-driver settings.json and scrambles.csv.")
    p.add_argument("--output",type=Path,default=HERE/"results"/"precision")
    p.add_argument("--dry-run",action="store_true",help="Verify baselines and list outstanding jobs only.")
    opt = p.parse_args()
    ids = sorted(set(opt.scramble_ids))
    if len(ids)<2 or ids[0]<0 or opt.workers<1:
        p.error("Use at least two distinct nonnegative scramble IDs and a positive worker count.")
    cells = list(dict.fromkeys(opt.cells))
    pairs = list(dict.fromkeys(pair for mode in opt.mode for pair in COMPARISONS[mode]))
    levels = list(dict.fromkeys(level for pair in pairs for level in pair))
    main_sig, ext_sig, hashes = signatures()
    base_dir = opt.cache/main_sig
    refine_dir = opt.cache/"precision"/ext_sig
    archive = None
    jobs, saved = [], {}
    for c,k in cells:
        for l in levels:
            for s in ids:
                name = f"{c}_{k}_{l}_{s}.csv"
                key = (c,k,l,s)
                if l in REFINEMENTS:
                    path = refine_dir/name
                    if not path.is_file():
                        jobs.append((*key,path))
                else:
                    path = base_dir/name
                    if not path.is_file() and archive is None:
                        archive = baseline_archive(opt.base_results,main_sig)
                    saved[key] = read_checkpoint(path,archive,*key)
    print(f"Checked {len(saved)} signed baselines. {len(jobs)} new jobs at up to {opt.workers} workers.",
          flush=True)
    if opt.dry_run:
        for job in jobs:
            print(job[-1])
        return
    if jobs:
        with ProcessPoolExecutor(max_workers=min(opt.workers,len(jobs))) as pool:
            for future in as_completed([pool.submit(refinement,j) for j in jobs]):
                path,seconds = future.result()
                print(f"{path.name} {seconds:.1f}s",flush=True)
    output_levels = {**driver.LEVELS,**REFINEMENTS}
    for c,k in cells:
        for low,high in pairs:
            frames = []
            for l in (low,high):
                draws = []
                for s in ids:
                    key = c,k,l,s
                    if key not in saved:
                        saved[key] = read_checkpoint(refine_dir/f"{c}_{k}_{l}_{s}.csv",None,*key)
                    draws.append(saved[key])
                frames.append(pd.concat(draws,ignore_index=True))
            raw,summary = compare(*frames,scrambles=ids)
            prefix = f"{c}_{k}_{low}_{high}_s{'-'.join(map(str,ids))}"
            atomic_csv(raw,opt.output/(prefix+"_scrambles.csv"))
            atomic_csv(summary,opt.output/(prefix+"_paired.csv"))
            # Repeat signatures and numerical powers alongside every comparison
            # so that selectively generated files can travel independently.
            settings = dict(case=c,k=k,levels={l:output_levels[l] for l in (low,high)},
                            scramble_ids=ids,workers=opt.workers,base_signature=main_sig,
                            refinement_signature=ext_sig,source_sha256=hashes)
            (opt.output/(prefix+"_settings.json")).write_text(json.dumps(settings,indent=2)+"\n")


if __name__ == "__main__":
    main()
