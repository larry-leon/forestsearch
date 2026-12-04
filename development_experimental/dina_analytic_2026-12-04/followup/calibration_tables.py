"""Summarize the existing ordinary-calibration integrals and archived Table 1 records."""
import argparse
import io
import json
import os
from pathlib import Path
import subprocess

for thread_var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[thread_var] = "1"
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parent / "results"
PRODUCTION = HERE.parent.parent / "learner_table1_2026-12-03/results"
KEYS = ["case","k","procedure","target","condition","metric"]
TARGETS = ("selected","complement")
GOALS = {"covered":.05,"distance":.03,"mr_bias":.01}


def number(x, digits=3):
    return f"{x:.{digits}g}" if np.isfinite(x) else "—"


def effect(x):
    if not np.isfinite(x):
        return "—"
    if x == 0:
        return "0.0"
    places = 1-int(np.floor(np.log10(abs(x))))
    return f"{round(x, places):.{max(0,places)}f}"


def percentage(x):
    return f"{x:.1f}"


def gap(k):
    return {-1:"-1",0:"0",1:"+1"}[k]


def table(headers, rows):
    # Pandoc uses the delimiter lengths to size paragraph columns in wide tables.
    # Reserve space for the full native count and multiword row labels.
    widths = [max(3, len(str(h)), *(len(str(row[j])) for row in rows)) for j,h in enumerate(headers)]
    widths = [min(w, 34) for w in widths]
    align = ["-"*w if j==0 else "-"*(w-1)+":" for j,w in enumerate(widths)]
    lines = ["| "+" | ".join(map(str,headers))+" |", "|"+"|".join(align)+"|"]
    for row in rows:
        if len(row)!=len(headers):
            raise ValueError((row,headers))
        lines.append("| "+" | ".join(map(str,row))+" |")
    return "\n".join(lines)+"\n"


def native_data():
    # Truth conditioned on the same eligible cases as the reference truth row.
    code = """
    d <- readRDS(commandArgs(TRUE)[1])
    d <- subset(d, method == "Calibrated ordinary")
    answer <- do.call(rbind, lapply(split(d, list(d$learner,d$k,d$target)), function(x) {
      use <- is.finite(x$lower_95) & is.finite(x$truth)
      data.frame(learner=x$learner[1L], k=x$k[1L], target=x$target[1L],
        truth_mean=mean(x$truth[use]),truth_se=sd(x$truth[use])/sqrt(sum(use)),truth_count=sum(use))
    }))
    for (nm in c("truth_mean","truth_se")) answer[[nm]] <- sprintf("%.17g",answer[[nm]])
    write.csv(answer, row.names=FALSE)
    """
    val = subprocess.run(["Rscript","--vanilla","-e",code,str(PRODUCTION/"production_records.rds")],
                         capture_output=True,text=True,check=True).stdout
    truth = pd.read_csv(io.StringIO(val),float_precision="round_trip")
    av = pd.read_csv(PRODUCTION/"availability.csv").query('method=="Calibrated ordinary"')
    native = truth.merge(av, on=["learner","k","target"],validate="one_to_one")
    assert (native.truth_count==native.n_coverage).all()
    summary = pd.read_csv(PRODUCTION/"summary.csv")
    for metric,method,cols in [("lower_coverage","Calibrated ordinary","coverage"),
                               ("lower_distance","Calibrated ordinary","distance"),("bias","MR","bias")]:
        q = summary[(summary.metric==metric)&(summary.method==method)]
        q = q[["learner","k","target","estimate","mcse","n_valid"]]
        native = native.merge(q.rename(columns={"estimate":cols,"mcse":cols+"_se","n_valid":cols+"_n"}),
                              on=["learner","k","target"],validate="one_to_one")
    assert (native.coverage_n==native.n_coverage).all()
    return native


def ratio(g):
    den = g.denominator
    if den.sum() <= 0:
        return np.nan, den*np.nan
    value = g.numerator.sum()/den.sum()
    return value,(g.numerator-value*den)/den.mean()


def paired_sensitivity(raw, order):
    parts=[]
    for key,group in raw.groupby(KEYS,sort=False):
        levels = [lev for lev in order if lev in set(group.level)]
        for lo,hi in zip(levels,levels[1:]):
            a = group[group.level==lo].set_index("scramble").sort_index()
            b = group[group.level==hi].set_index("scramble").sort_index()
            idx = a.index.intersection(b.index)
            a,b = a.loc[idx],b.loc[idx]
            estlo,x = ratio(a)
            esthi,y = ratio(b)
            values = dict(zip(KEYS,key),low=lo,high=hi,low_estimate=estlo,high_estimate=esthi,
                          change=esthi-estlo,paired_se=(y-x).sem(),high_se=y.sem(),
                          scrambles=len(idx),low_nodes=a.total_nodes.sum(), high_nodes=b.total_nodes.sum())
            parts.append(values)
    return pd.DataFrame(parts)


def mr_comparison(current,raw,level):
    prior_dina = pd.read_csv(PREVIOUS/"integration_scrambles.csv",float_precision="round_trip").query(
        'resolution=="fine" and condition=="all" and metric=="bias" and method=="MR"')
    grf = pd.read_csv(HERE/"grf_reference.csv").query(
        'resolution=="fine" and condition=="all" and metric=="bias" and method=="MR"')
    rows=[]
    for (case,k,t),group in raw.query('metric=="mr_bias" and case!="threshold" and level==@level').groupby(["case","k","target"]):
        cur = current.query('metric=="mr_bias" and case==@case and k==@k and target==@t').iloc[0]
        if case=="dina":
            other = prior_dina.query('k==@k and target==@t').set_index("scramble").sort_index()
            old, old_resid = ratio(other)
            old_se = old_resid.sem()
            # Current and prior drivers share outer scramble seeds and mixture.
            group = group.set_index("scramble").sort_index()
            common = group.index.intersection(other.index)
            est, res = ratio(group.loc[common])
            paired_old, paired_res = ratio(other.loc[common])
            change = est - paired_old
            check_se = (res-paired_res).sem()
            scheme = "shared outer scrambles"
        else:
            other = grf.query('k==@k and target==@t').iloc[0]
            old,old_se = other.estimate,other.qmc_se
            change = cur.estimate-old
            check_se = np.hypot(cur.scramble_se,old_se)
            scheme = "independent scrambles"
        rows.append(dict(case=case,k=k,target=t,prior=old,prior_se=old_se,current=cur.estimate,
                         current_se=cur.scramble_se,current_minus_prior=cur.estimate-old,
                         sensitivity_change=change,sensitivity_se=check_se,comparison=scheme))
    return pd.DataFrame(rows)


def ordinary_section(ref, native, out):
    main = ref[ref.case.isin(["dina","grf"])].copy()
    main["learner"] = main.case.str.upper()
    extract = {"covered":"coverage","distance":"distance","truth":"truth","mr_bias":"bias"}
    main = main[main.metric.isin(extract)].copy()
    main["metric"]=main.metric.map(extract)
    main=main.merge(native,on=["learner","k","target"],validate="many_to_one")
    native_columns={"coverage":("coverage","coverage_se","coverage_n"),"distance":("distance","distance_se","distance_n"),
                    "truth":("truth_mean","truth_se","truth_count"),"bias":("bias","bias_se","bias_n")}
    for metric,(est,se,n) in native_columns.items():
        use=main.metric.eq(metric)
        main.loc[use,"native_estimate"]=main.loc[use,est]
        main.loc[use,"native_mcse"]=main.loc[use,se]
        main.loc[use,"native_n_valid"]=main.loc[use,n]
    main["reference_minus_native"]=main.estimate-main.native_estimate
    main["target_order"]=main.target.map({"selected":0,"complement":1})
    main=main.sort_values(["learner","k","target_order","metric"]).drop(columns="target_order")
    rows=[]; detail=[]
    for (learner,k,t),g in main.groupby(["learner","k","target"],sort=False):
        g=g.set_index("metric"); cv=g.loc["coverage"]; di=g.loc["distance"]; tr=g.loc["truth"]; bi=g.loc["bias"]
        rows.append([learner,gap(k),t,percentage(cv.estimate),percentage(cv.coverage),effect(di.estimate),
                     effect(di.distance),f"{int(cv.n_covered)}/{int(cv.n_coverage)}"])
        detail.append([learner,gap(k),t,f"{effect(tr.estimate)} / {effect(tr.truth_mean)}",
                       f"{effect(bi.estimate)} / {effect(bi.bias)}",f"{cv.valid_mass:.6f}",bi.bias_n])
    coverage=main[main.metric.eq("coverage")]
    largest=coverage.loc[coverage.reference_minus_native.abs().idxmax()]
    contrast=(f"The largest absolute reference–trial coverage difference was "
              f"{percentage(abs(largest.reference_minus_native))} percentage points for the "
              f"{largest.learner} {largest.target} at gap {gap(largest.k)}. "
              f"The individual coverage SEs there were {number(largest.scramble_se)} percentage points "
              f"for numerical integration and {number(largest.native_mcse)} for trial sampling.")
    main.to_csv(out/"calibration_native_comparison.csv",index=False)
    return ["## Calibrated ordinary one-sided lower bounds",
            "R denotes the specified-covariance Gaussian reference and T the saved 10,000 fitted trials at each gap. The GRF reference uses clinical ranking and its floor alone. Native GRF also applies the global discovery gate. DINA reference estimates condition on the realized assignment and folds from trial 1 at each gap, while the fitted trial series varies the allocation and refits the learner. Both trial analyses estimate subject influences and use finite banks. Coverage is conditional on an available lower limit. Distance is the unadjusted estimate minus that limit in mean-difference units (MD). The count gives covered trials over trials with a valid bound.",
            table(["Learner","Gap","Target","R (%)","T (%)","R dist.","T dist.","Covered/valid"],rows),
            "Mean selected-target truth uses cases with a valid lower bound. Two-term MR bias uses a finite point estimate and target truth. The reference mass is the fraction available for coverage. The final column counts fitted trials contributing to MR bias. The numerical tables also give quadrature evaluation counts, scramble SEs and empirical MCSEs.",
            table(["Learner","Gap","Target","Truth R / T","MR bias R / T","Valid mass","Bias N"],detail),contrast]


def dina_selection():
    ref=pd.read_csv(PREVIOUS/"reported_reference.csv")
    sim=pd.read_csv(PRODUCTION/"selection.csv").query('learner=="DINA"').set_index("k")
    rows=[]; masses=[]
    for k in (-1,0,1):
        q=ref[ref.k==k].set_index(["metric","method"])
        values=[]
        for name in ("g1","g2","other","none"):
            a=q.loc["selection_probability",name]
            b=100*sim.loc[k,"n_"+name]/sim.loc[k,"n_attempted"]
            values.append(percentage(a.analytic)+" / "+percentage(b))
        size=q.loc["mean_selected_size","selected"]
        rows.append([gap(k),*values,f"{size.analytic:.1f} / {sim.loc[k,'mean_selected_size']:.1f}"])
        masses.append(q.loc["selection_probability","none"].analytic/100)
    return ["### DINA selection at a zero floor",
            "The cells give the earlier high-resolution conditional Gaussian slice / fitted native DINA estimate. Selection uses every trial, and mean size uses returned subgroups.",
            table(["Gap","$g_1$ (%)","$g_2$ (%)","Other (%)","None (%)","Mean size"],rows),
            "In gap order -1, 0 and +1, the reference no-selection probability masses are "
            +", ".join(number(p,4) for p in masses)
            +". The native series recorded 0, 14 and 1 nonreturns out of 10,000 per gap."]


def grf_section():
    base = pd.read_csv(HERE/"grf_reference_vs_native.csv")
    sel = pd.read_csv(HERE/"grf_boundary.csv").query('power==18 and metric=="selection"').set_index(["k","label"])
    simulation = pd.read_csv(PRODUCTION/"selection.csv").query('learner=="GRF"').set_index("k")
    rows=[]
    for k in (-1,0,1):
        v=simulation.loc[k]
        values = [percentage(100*sel.loc[k,lab]["mean"])+" / "+percentage(100*v["n_"+lab]/v.n_attempted) for lab in ("g1","g2","other","none")]
        size=base.query('k==@k and metric=="mean_selected_size"').iloc[0]
        rows.append([gap(k),*values,f"{size.estimate:.1f} / {size.native:.1f}"])
    md = ["## GRF clinical-only lower bounds",
          "Each cell gives reference / fitted native trial. Selection includes all trials. The clinical-only probabilities integrate the common normal shift exactly at each residual quadrature node. The native trial estimators include the global DR gate.",
          table(["Gap","$g_1$ (%)","$g_2$ (%)","Other (%)","None (%)","Mean size"],rows),
          "In gap order -1, 0 and +1, the GRF clinical-only no-return probability masses are "
          +", ".join(number(sel.loc[k,"none"]["mean"],4) for k in (-1,0,1))
          +". The native series recorded 0, 6 and 0 nonreturns out of 10,000 per gap."]
    for method,bias in (("Unadjusted","Unadjusted"),("MR-IJ normal","MR")):
        tab=[]
        for (k,t),g in base.groupby(["k","target"],sort=False):
            v=g.set_index(["metric","method"])
            r=[v.loc["bias",bias],v.loc["lower_coverage",method],v.loc["lower_distance",method]]
            tab.append([gap(k),t,effect(r[0].estimate)+" / "+effect(r[0].native),
                percentage(r[1].estimate)+" / "+percentage(r[1].native),effect(r[2].estimate)+" / "+effect(r[2].native),
                str(int(r[1].n_success))+"/"+str(int(r[1].native_n_valid))])
        md.extend(["### "+method,table(["Gap","Target","Bias (MD)","Coverage (%)","Distance (MD)","T covered/valid"],tab)])
    return md


def stress_section(ref):
    case = ref.query('case=="threshold"').set_index(["procedure","target","condition","metric"])
    def val(p,t,c,m): return case.loc[p,t,c,m].estimate
    procedures=["DINA","Full clinical"]
    def outcomes(m,condition="target-specific",fmt=number):
        return [fmt(val(p,t,condition,m)) for p in procedures for t in TARGETS]
    select_table=[]
    for p in procedures:
        select_table.append([p,*[percentage(val(p,"selected","all","pct_"+m)) for m in ("g1","g2","other","none")],
                             f'{val(p,"selected","returned","mean_size"):.1f}'])
    metrics=[("Valid lower bound (%)","available_pct","all",percentage),("Truth (MD)","truth","target-specific",effect),
             ("Unadjusted bias (MD)","unadjusted_bias","target-specific",effect),("MR bias (MD)","mr_bias","target-specific",effect),
             ("Selection correction (MD)","selection_bias","target-specific",effect),("Fixed correction (MD)","fixed_bias","target-specific",effect),
             ("Mean usable child probability","p_usable","target-specific",number),
             ("Mean valid-root probability","root_mass","target-specific",number),
             ("Mean signed 95th root quantile","q95","target-specific",number),
             ("Mean lower limit (MD)","lower","target-specific",effect),
             ("Coverage (%)","covered","target-specific",percentage),("Distance (MD)","distance","target-specific",effect)]
    base_table=[[label,*outcomes(m,c,fmt)] for label,m,c,fmt in metrics]
    pair="Native vs full"
    def pv(m,cond="all"): return val(pair,"selected",cond,m)
    exclusions=[("Whole cohort","whole"),("$g_1$","g1"),("$g_2$","g2"),("340","other_340"),("300","other_300"),("260","other_260"),("80","other_80")]
    excltable=table(["Membership",*[lab for lab,_ in exclusions]],
                    [["Excluded (%)",*[percentage(pv("excluded_pct_"+m)) for _,m in exclusions]]])
    paired=[]
    for title,metric in [("True target (MD)","truth"),("Selection correction (MD)","selection_bias"),("Fixed correction (MD)","fixed_bias"),
                         ("Total correction (MD)","correction"),("MR estimate (MD)","mr"),("Signed 95th root quantile","q95"),
                         ("Lower endpoint (MD)","lower"),("Coverage (percentage points)","covered"),("Distance (MD)","distance")]:
        fmt = percentage if metric=="covered" else number if metric=="q95" else effect
        paired.append([title,*[fmt(val(pair,t,c,"difference_"+metric)) for c in ("both_selected","same_membership") for t in TARGETS]])
    for label,m in [("Mean absolute correction gap (MD)","correction"),("Mean absolute lower-limit gap (MD)","lower")]:
        paired.append([label,*[effect(val(pair,t,c,"abs_difference_"+m)) for c in ("both_selected","same_membership") for t in TARGETS]])
    p = pv("excluded_perturb_winner_pct"); success=pv("full_perturb_success_pct")
    mass = [[c.replace("_"," ").capitalize(),*[f"{case.loc[pair,t,c,'difference_covered'].valid_mass:.5f}" for t in TARGETS]] for c in ("both_selected","same_membership")]
    return ["## One threshold stress at zero gap",
            "Both the DINA discovery and clinical floors are +3 MD. Full clinical uses the same ordered 22-row ledger and +3 MD clinical floor. The baseline design, means and covariance are shared. Selection probabilities include nonreturns.",
            table(["Procedure","$g_1$ (%)","$g_2$ (%)","Other (%)","None (%)","Mean size"],select_table),
            "Target-specific means use available readings. Each complement follows its procedure’s winner. The root quantile uses signed ordinary-studentized parent roots.",
            table(["Quantity","DINA sub.","DINA comp.","Full sub.","Full comp."],base_table),
            f"Discovery excluded at least one membership in {percentage(pv('any_membership_excluded_pct'))}% of states. The mean number excluded was {number(pv('mean_excluded_memberships'))} of seven memberships. The clinical perturbation winner belonged to an excluded membership on {percentage(p)}% of all state–draw pairs, or {percentage(100*p/success)}% conditional on a clinical return (return rate {percentage(success)}%).",
            excltable,
            f"The procedures differed in membership or return status in {percentage(pv('changed_winner_or_return_pct'))}% of all states. Full clinical alone returned a subgroup in {percentage(pv('full_only_pct'))}%. Among states where both selected, the winning memberships differed in {percentage(pv('changed_membership_pct','both_selected'))}%.",
            "The paired differences below are DINA minus full clinical. The first two columns condition on both procedures selecting, and the last two additionally require an identical winning membership. Each reading also requires the target-specific quantity under both procedures.",
            table(["Paired contrast","Both sub.","Both comp.","Same sub.","Same comp."],paired),
            table(["Paired coverage subset","Subgroup valid mass","Complement valid mass"],mass),
            f"With the same observed membership, discovery qualification changed the subgroup selection correction by "
            f"{effect(val(pair,'selected','same_membership','difference_selection_bias'))} MD on average and the fixed correction by "
            f"{effect(val(pair,'selected','same_membership','difference_fixed_bias'))} MD. "
            f"The mean absolute change in the lower limit was {effect(val(pair,'selected','same_membership','abs_difference_lower'))} MD for the subgroup "
            f"and {effect(val(pair,'complement','same_membership','abs_difference_lower'))} MD for its complement. "
            "The two procedures retained different sets of candidates that could win in the perturbations."]


def stress_precision(diffs, settings):
    order=list(settings)
    last=order[-1]
    transitions=list(zip(order,order[1:]))
    axis=lambda a,b:[j for j,(x,y) in enumerate(zip(settings[a],settings[b])) if x!=y]
    cal=[(a,b) for a,b in transitions if axis(a,b)==[1]]
    if not cal:
        return []
    a,b=cal[-1]
    latest=diffs.query('case=="threshold" and high==@last').set_index(["procedure","condition","target","metric"])
    calibration=diffs.query('case=="threshold" and low==@a and high==@b').set_index(["procedure","condition","target","metric"])
    rows=[]; counts=[]
    for proc,cond,name,prefix in (("DINA","target-specific","DINA",""),("Full clinical","target-specific","Full",""),
                                  ("Native vs full","both_selected","Both selected","difference_"),
                                  ("Native vs full","same_membership","Same winner","difference_")):
        for t in TARGETS:
            tag=(proc,cond,t)
            cv=latest.loc[(*tag,prefix+"covered")]
            ca=calibration.loc[(*tag,prefix+"covered")]
            cx=calibration.loc[(*tag,prefix+"lower")]
            point="difference_mr" if prefix else "mr_bias"
            pm=calibration.loc[(*tag,point)]
            meets=abs(cv.change)<=.05 and cv.high_se<=.05
            if not prefix:
                checks=[]
                for m,goal in GOALS.items():
                    x=latest.loc[(*tag,m)]
                    checks.append("yes" if abs(x.change)<=goal and x.high_se<=goal else "no")
                counts.append([name,t,*checks])
            rows.append([name,t,number(cv.change),number(cv.high_se),number(ca.change),number(pm.change),
                         number(cx.change),"yes" if meets else "no"])
    return ["### Precision of the threshold stress",
            f"The last refinement ({order[-2]} to {last}) supplies the signed coverage shift and final scramble SE in percentage points. "
            f"The calibration-only comparison ({a} to {b}) holds outer states and inner integration fixed. Its columns give signed changes "
            "in coverage (pp), mean MR bias and mean lower limit (MD). For the paired subsets, the last two quantities refer to the "
            "DINA-minus-full MR estimate and lower limit. The last column requires both the final absolute shift and final SE to meet 0.05 pp.",
            table(["Procedure or pair","Target","Last pp","SE pp","Cal. pp","Cal. MR","Cal. lower","Pass"],rows),
            "For each procedure, the following checks require both the final absolute shift and its final-estimate scramble SE to meet the corresponding precision target.",
            table(["Procedure","Target","Coverage, 0.05 pp","Distance, 0.03 MD","MR bias, 0.01 MD"],counts)]


def precision_section(ref, diffs, prior, settings, out):
    order=list(settings)
    current=order[-1]
    cols=["case","k","target","metric","estimate","scramble_se"]
    main=ref.query('case!="threshold" and condition=="target-specific"')[cols]
    main=main[main.metric.isin(GOALS)].copy()
    shifts=diffs.query('case!="threshold" and high==@current and condition=="target-specific"')
    main=main.merge(shifts[["case","k","target","metric","low","change","paired_se"]],
                    on=["case","k","target","metric"],validate="one_to_one")
    main["goal"]=main.metric.map(GOALS)
    main["shift_meets_goal"]=abs(main.change)<=main.goal
    main["se_meets_goal"]=main.scramble_se<=main.goal
    main.to_csv(out/"calibration_precision.csv",index=False)
    precision=[]
    for metric,label in (("covered","Coverage (pp)"),("distance","Distance (MD)"),("mr_bias","MR bias (MD)")):
        q=main[main.metric==metric]
        worst=q.loc[q.change.abs().idxmax()]
        stdev=q.scramble_se.dropna()
        precision.append([label,number(GOALS[metric]),number(abs(worst.change)),
                          f"{worst['case'].upper()}, {gap(worst.k)}, {worst.target}",
                          number(stdev.max()) if len(stdev) else "—",
                          f"{q.shift_meets_goal.sum()}/{len(q)}",
                          f"{q.se_meets_goal.sum()}/{len(q)}" if len(stdev) else "—"])
    # Identify under-resolved cells in each refinement axis. Main table reports latest
    # overall resolution, while these paired comparisons can expose different errors.
    axes=[]
    for (lo,hi),g in diffs.query('case!="threshold" and condition=="target-specific"').groupby(["low","high"],sort=False):
        cells=[]
        for metric in [*GOALS,"q95","lower"]:
            m=g[g.metric==metric]
            j=m.loc[m.change.abs().idxmax()]
            cells.append(number(abs(j.change))+" ("+number(j.paired_se)+")")
        axes.append([lo+" to "+hi,*cells])
    earlier=pd.read_csv(PREVIOUS/"comparison.csv").query('condition=="all" and target=="selected" and metric=="bias" and method=="MR" and k==1').iloc[0]
    comp=prior.query('case=="dina" and target=="selected" and k==1').iloc[0]
    inner=diffs.query('case=="dina" and k==1 and target=="selected" and metric=="mr_bias" and low=="base" and high=="inner"')
    inner_message=("" if inner.empty else f" In the present base-to-inner check, the change was {number(inner.iloc[0].change)} MD (paired SE {number(inner.iloc[0].paired_se)}).")
    bias_rows=[]
    for (case,t),g in prior.groupby(["case","target"],sort=False):
        g=g.set_index("k")
        bias_rows.append([case.upper(),t,*[effect(g.loc[k].prior)+" / "+effect(g.loc[k].current) for k in (-1,0,1)]])
    seq2=main.query('metric=="covered"')
    unresolved=seq2[(~seq2.shift_meets_goal)|(~seq2.se_meets_goal)]
    if unresolved.empty:
        coverage_note="All 12 primary coverage entries met both diagnostic targets at the last resolution."
    elif seq2.scramble_se.notna().all():
        summary = " and ".join(c.upper()+" "+", ".join(g.apply(lambda r:gap(r.k)+" "+r.target,axis=1)) for c,g in unresolved.groupby("case"))
        coverage_note=f"The coverage shift or scramble SE exceeded 0.05 percentage points for {len(unresolved)} of the 12 primary entries"+("." if len(unresolved)==12 else f" ({summary}).")
    else:
        coverage_note="A single preview scramble provides no replicate-based uncertainty estimate."
    primary=diffs.query('case!="threshold" and condition=="target-specific" and metric=="covered"')
    final_ok=set(map(tuple,seq2[seq2.shift_meets_goal][["case","k","target"]].to_numpy()))
    notes=[]
    for axis,label in ((1,"calibration"),(2,"inner")):
        transitions=[(lo,hi) for lo,hi in zip(order,order[1:]) if
                     [j for j,(x,y) in enumerate(zip(settings[lo],settings[hi])) if x!=y]==[axis]]
        if transitions:
            lo,hi=transitions[-1]
            contrast=primary[(primary.low==lo)&(primary.high==hi)]
            failed=contrast[contrast.change.abs()>.05]
            overlap=len(final_ok.intersection(map(tuple,failed[["case","k","target"]].to_numpy())))
            notes.append(f"The last {label}-only refinement ({lo} to {hi}) exceeded 0.05 pp in {len(failed)} of 12 cells. "
                         f"Of these, {overlap} met the absolute-shift goal on the final outer refinement.")
    return ["## Numerical resolution of the calibrated ordinary reference",
            "The table uses all three gaps and both targets for each learner. The absolute final resolution change and the standard error across independent final scrambles address separate aspects of numerical precision. Neither supplies a bound on quadrature error. The goal counts are entries meeting the indicated absolute criterion.",
            table(["Metric","Goal","Max shift","Cell of max shift","Max SE","Shift pass","SE pass"],precision),
            " ".join([coverage_note,*notes]),
            "For each successive pair of resolutions, the following entries give the largest absolute shift across primary cells, with its paired scramble SE in parentheses. The signed quantile and lower-limit columns compare their target-specific means. Each comparison pools the ratio of sums over the common scramble IDs. The paired SE is calculated from the difference of the two ratio-linearized scramble contributions. Full-precision cell and stress comparisons are in `calibration_sensitivity.csv`.",
            table(["Resolution pair","Coverage (pp)","Distance (MD)","MR bias (MD)","Signed $q_{.95}$","Lower (MD)"],axes),
            "MR bias in the earlier / current Gaussian calculations is shown in MD. The earlier DINA calculation shares outer scramble streams with the current one. The earlier GRF clinical-only calculation used separate streams.",
            table(["Learner","Target","Gap -1","Gap 0","Gap +1"],bias_rows),
            f"For the DINA subgroup at gap +1 the earlier estimate was {number(earlier.estimate,5)} MD, including an inner-resolution change of {number(earlier.inner_change)} MD (paired SE {number(earlier.inner_paired_se)}). The present estimate is {number(comp.current,5)} MD. The current-minus-earlier difference on common scrambles is {number(comp.sensitivity_change)} MD (paired SE {number(comp.sensitivity_se)})."+inner_message]+stress_precision(diffs,settings)


def main():
    arg=argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--input",type=Path,default=HERE/"results")
    arg.add_argument("--output",type=Path)
    opts=arg.parse_args()
    out=opts.output or opts.input
    out.mkdir(parents=True,exist_ok=True)
    pooled=pd.read_csv(opts.input/"reference.csv",float_precision="round_trip")
    raw=pd.read_csv(opts.input/"scrambles.csv",float_precision="round_trip")
    settings=json.loads((opts.input/"settings.json").read_text())
    order=list(settings["levels"])
    if len(order)<2:
        raise ValueError("Need at least two resolutions for the precision assessment")
    level=order[-1]
    if pooled.duplicated(["level",*KEYS]).any() or raw.duplicated(["level","scramble",*KEYS]).any():
        raise ValueError("Duplicate integration keys")
    diffs=paired_sensitivity(raw,order)
    diffs.to_csv(out/"calibration_sensitivity.csv",index=False)
    current=pooled[pooled.level==level]
    prior=mr_comparison(current,raw,level)
    prior.to_csv(out/"calibration_prior_bias.csv",index=False)
    md=ordinary_section(current,native_data(),out)+dina_selection()+stress_section(current)+precision_section(current,diffs,prior,settings["levels"],out)+grf_section()
    (out/"calibration_tables.md").write_text("\n\n".join(md).rstrip()+"\n")


if __name__=="__main__":
    main()
