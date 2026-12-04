"""Check the integrated denominators and paired threshold accounting in saved checkpoints."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent

def audit(directory):
    raw = pd.read_csv(directory/"scrambles.csv")
    settings = json.loads((directory/"settings.json").read_text())
    for filename, expected in settings["source_sha256"].items():
        matches = [p/filename for p in (HERE,HERE.parent,HERE.parent/"inputs") if (p/filename).is_file()]
        if len(matches) != 1 or hashlib.sha256(matches[0].read_bytes()).hexdigest() != expected:
            raise ValueError(f"Input signature mismatch for {filename}")
    records = []
    def check(key, name, error, tolerance=1e-9):
        records.append(dict(zip(("case","k","level","scramble"),key),check=name,
                            absolute_error=abs(error),absolute_tolerance=tolerance))
        if not np.isfinite(error) or abs(error)>tolerance:
            raise AssertionError((key,name,error))
    for key,g in raw.groupby(["case","k","level","scramble"],sort=False):
        case,k,level,s = key
        r = g.set_index(["procedure","target","condition","metric"])
        if r.index.has_duplicates:
            raise ValueError(f"Duplicate integration entries at {key}")
        def value(proc,t,c,m):
            cell = r.loc[(proc,t,c,m)]
            return cell.numerator/cell.denominator
        expected = 2**settings["levels"][level][0]
        check(key,"nominal plus tilted sampling nodes",np.max(abs(g.total_nodes-(expected+expected//4))),0)
        procs = {"dina":["DINA"],"grf":["GRF clinical"],"threshold":["DINA","Full clinical"]}[case]
        for proc in procs:
            get = lambda t,c,m: value(proc,t,c,m)
            selection = 100-get("selected","all","pct_none")
            total = sum(get("selected","all","pct_"+x) for x in ("g1","g2","other","none"))
            check(key,proc+" selection categories total one",total-100)
            for t in ("selected","complement"):
                available=get(t,"all","available_pct")
                own_target=1-get(t,"returned","no_observed_target_pct")/100
                check(key,f"{proc} {t} observable target MR availability",
                      get(t,"all","observed_mr_pct")-selection*own_target)
                fail=get(t,"has_target","root_numerical_failure_pct")
                check(key,f"{proc} {t} root integration misses a reportable target",fail)
                check(key,f"{proc} {t} calibrated availability",available-selection*own_target)
                mass=r.loc[(proc,t,"target-specific","covered")].denominator/g.total_mass.iloc[0]
                check(key,f"{proc} {t} own coverage denominator",mass*100-available)
        if case=="threshold":
            def pair(c,m,t="selected"):
                return value("Native vs full",t,c,m)
            pn=100-value("DINA","selected","all","pct_none")
            pf=100-value("Full clinical","selected","all","pct_none")
            check(key,"native selections are included in full selections",pf-pn-pair("all","full_only_pct"))
            check(key,"account for every changed winner or nonreturn",pair("all","changed_winner_or_return_pct")
                  -pair("all","full_only_pct")-pn*pair("both_selected","changed_membership_pct")/100)
            for t in ("selected","complement"):
                check(key,t+" own truth agrees on same winners",pair("same_membership","difference_truth",t))
                check(key,t+" same-winner paired center and correction",
                      pair("same_membership","difference_mr",t)+pair("same_membership","difference_correction",t))
                check(key,t+" same-winner paired distance and endpoint",
                      pair("same_membership","difference_distance",t)+pair("same_membership","difference_lower",t))
    checks=pd.DataFrame(records).groupby("check").agg(comparisons=("absolute_error","count"),
        largest_absolute_error=("absolute_error","max"),absolute_tolerance=("absolute_tolerance","first"))
    checks.to_csv(directory/"summary_checks.csv")
    print(f"{len(records)} accounting checks passed on {len(raw)} scramble-level records.")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input",type=Path,default=HERE/"results")
    audit(p.parse_args().input)
