"""Render-ready Quarto summaries using only saved milestone tables."""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd

METHOD=["Unadjusted","Simultaneous","MR-shifted simultaneous","Original IJ","Calibrated IJ","Calibrated ordinary"]
GAPS=(-1,0,1)
COVER=["lower_coverage","upper_coverage","two_coverage","lower_two_error","upper_two_error"]

def fmt(value):
    return f"{value:.3g}".replace("-","−") if np.isfinite(value) else "—"

def table(header,rows):
    return "\n".join(["| "+" | ".join(header)+" |",
        "|:---|"+"---:|"*(len(header)-1),*["| "+" | ".join(map(str,row))+" |" for row in rows]])

def supplementary_table(rows):
    def tex(row):
        return " & ".join(str(value).replace("%",r"\%") for value in row)+r" \\"
    lines=["```{=latex}",r"\begin{center}\small",r"\renewcommand{\arraystretch}{1.12}",
           r"\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}lrrrrrr@{}}",r"\toprule",
           tex(["Quantity","Unadj.","Sim.","Shifted","IJ","Cal. IJ","Cal. ord."]),r"\midrule"]
    for i,row in enumerate(rows):
        if i in (4,9,14,22):lines.append(r"\midrule")
        lines.append(tex(row))
    return "\n".join(lines+[r"\bottomrule\end{tabular*}\end{center}","```"])

def front(title,subtitle):
    return f'''---
title: "{title}"
subtitle: "{subtitle}"
date: "2026-12-03"
date-format: long
format:
  pdf:
    pdf-engine: xelatex
    latex-auto-install: false
    header-includes:
      - \\usepackage{{booktabs}}
    fontsize: 10pt
    geometry: margin=0.78in
---

'''

def generate(folder,n,baseline=None):
    raw=pd.read_csv(folder/"metrics.csv")
    m=raw.set_index(["study","target","method","quantity","k"])
    se=pd.read_csv(folder/"selection.csv").set_index(["study","quantity","k"])
    av=pd.read_csv(folder/"availability.csv").set_index(["k","target","method"])
    var=pd.read_csv(folder/"variance_sources.csv").set_index(["k","target"])
    paired=pd.read_csv(folder/"paired.csv").set_index(["study","target","quantity","k"])
    gap_header=["Quantity","$k=-1$","$k=0$","$k=+1$"]
    def met(q,k,method=METHOD[5],target="selected",study="Cox",field="mean"):
        return m.loc[(study,target,method,q,k),field]
    def metric_series(q,method,target="selected",percent=False,field="mean"):
        return ", ".join(fmt(met(q,k,method,target,field=field)*(100 if percent else 1)) for k in GAPS)
    def pair_series(q,target="selected",field="mean",scale=100):
        return ", ".join(fmt(paired.loc[("Cox",target,q,k),field]*scale) for k in GAPS)
    def series(v):
        return ", ".join(str(c) for c in v)

    groups=[("Selection probability (%)",[
        ("Biomarker positive ($g_1$, $n=60$)","g1",None),("Age $\\leq 65$ ($g_2$, $n=100$)","g2",None),
        ("Biomarker negative, age $\\leq 65$ ($g_5$, $n=80$)","g5",None),("Mean selected size","size",None)]),
        ("Bias",[("Unadjusted","bias_raw",METHOD[0]),("MR","bias_mr",METHOD[0])]),
        ("Lower-bound coverage (%)",[(x,"lower_coverage",x) for x in (METHOD[0],METHOD[3],METHOD[5])]),
        ("Mean distance below unadjusted estimate",[(x,"L1_from_raw",x) for x in (METHOD[0],METHOD[3],METHOD[5])])]
    rows=[]; records=[]
    for group,items in groups:
        rows.append([f"*{group}*","","",""])
        for label,q,method in items:
            cells=[]
            for k in GAPS:
                v=[m.loc[(s,"selected",method,q,k)] if method else se.loc[(s,q,k)] for s in ("primary","Cox")]
                scale=100 if q in COVER or q in ("g1","g2","g5") else 1
                cells.append(" / ".join(fmt(a["mean"]*scale) for a in v))
                records.append([group,label,k,*[x for a in v for x in [a["mean"]*scale,a.se*scale,int(a.available),a["sum"]]]])
            rows.append([label,*cells])
    pd.DataFrame(records,columns=["section","row","k","Gaussian","Gaussian_SE","Gaussian_n","Gaussian_unscaled_sum",
        "Cox","Cox_SE","Cox_n","Cox_unscaled_sum"]).to_csv(folder/"main_table.csv",index=False)
    main=table(gap_header,rows)
    foot="Entries give Gaussian reference / fitted Cox. Selection probabilities use all attempted trials. Size and bias average over the identity selected, conditional on identification and point availability. Coverage and distance additionally require the relevant bound. Bias and distance are log hazard ratios. Lower bounds are nominally 95%."
    (folder/"main_table.qmd").write_text(main+"\n\n"+foot+"\n")
    ids=[int(av.loc[(k,"selected",METHOD[0]),"identified"]) for k in GAPS]
    non=[100*se.loc[("Cox","none",k),"mean"] for k in GAPS]
    covered=[f"{int(met('lower_coverage',k,field='sum')):,}/{int(met('lower_coverage',k,field='available')):,}" for k in GAPS]
    loss=[met("L1_from_raw",k,METHOD[3])-met("L1_from_raw",k) for k in GAPS]
    doc=front("Lower confidence bounds after screening six Cox subgroups",f"Precision extension · {n:,} attempted fitted datasets per gap")
    doc+="## Selected-subgroup results\n\n"
    doc+=f"The fitted trials returned no subgroup in {series(map(fmt,non))}% at $k=-1,0,+1$, respectively. Conditional on reporting, the calibrated ordinary lower bound covered in {series(covered)} cases. Its Monte Carlo SEs were {metric_series('lower_coverage',METHOD[5],percent=True,field='se')} percentage points.\n\n"
    doc+="**Table 1.** Maximal effect with screening in 400 subjects.\n\n"+main+"\n\n"+foot
    doc+="\n\n\\newpage\n\n## Coverage, direction of error and precision\n\n"
    doc+="**Table 2.** Fitted-Cox lower-bound coverage (%), conditional on the reporting target being available. Both targets follow the same winning subgroup.\n\n"
    rows=[]
    for target in ("selected","complement"):
        rows.append(["*"+target.capitalize()+"*","","",""])
        rows.extend([[method,*[fmt(100*met("lower_coverage",k,method,target)) for k in GAPS]] for method in METHOD])
    doc+=table(["Method",*gap_header[1:]],rows)
    doc+=f"\n\nThe ordinary-calibrated lower bounds moved closer to the unadjusted estimate than the original IJ by {series(map(fmt,loss))} log-hazard-ratio units on average. The unshifted simultaneous bounds had mean deductions of {metric_series('L1_from_raw',METHOD[1])}, compared with {metric_series('L1_from_raw',METHOD[5])} for calibrated ordinary. Translating the simultaneous bound to the MR center gave deductions of {metric_series('L1_from_raw',METHOD[2])}. These comparisons keep the reporting scale fixed.\n\n"
    doc+=f"On the same reported trials, ordinary minus IJ calibrated lower coverage was {pair_series('lower_coverage')} percentage points (paired SEs {pair_series('lower_coverage',field='se')}). At the true tie, calibrated IJ covered {fmt(100*met('lower_coverage',0,METHOD[4]))}% and original IJ covered {fmt(100*met('lower_coverage',0,METHOD[3]))}%. The original IJ and calibrated IJ use different critical values.\n\n"
    doc+=f"Selected-subgroup two-sided coverage with ordinary calibration was {metric_series('two_coverage',METHOD[5],percent=True)}%. The lower endpoint exceeded its target in {metric_series('lower_two_error',METHOD[5],percent=True)}%, and the upper endpoint fell below it in {metric_series('upper_two_error',METHOD[5],percent=True)}%. For the induced complement, ordinary two-sided coverage was {metric_series('two_coverage',METHOD[5],'complement',True)}% and the corresponding calibrated IJ figures were {metric_series('two_coverage',METHOD[4],'complement',True)}%. The supplements give each method’s upper-bound coverage, both tail errors, and endpoint distances.\n\n"
    doc+="\\newpage\n\n## What was held fixed\n\n"
    doc+="The three gaps index the original fixed survival designs. The four biomarker-by-age strata contain 20, 40, 80 and 260 subjects, with exactly balanced treatment allocation. The event baseline is 0.035 and independent censoring has rate 0.025, with follow-up to the earlier time. Population treatment-only Cox partial-likelihood roots score the selected subgroup and its induced complement. Larger coefficients indicate greater treatment hazard. At the tie the biomarker-positive and younger subgroups have the same population hazard ratio of 1.48.\n\n"
    doc+="Each clinical analysis receives observed data and its three supplied banks. The six eligible subgroups have 60, 100, 340, 300, 80 and 260 subjects. The winner has the largest fitted treatment coefficient among those at or above $\\Phi^{-1}(0.95)s_g$. The native Cox DFBETAs are centered within the eight stratum-by-treatment types and multiplied by $\\sqrt{n_a/(n_a-1)}$. Their joint cross-product gives the trial-specific covariance. Thresholds use the resulting ordinary SEs and stay fixed throughout that trial’s resampling. All six candidates can re-enter at each layer.\n\n"
    doc+="The two MR terms, for the reselected and fixed identities, use the same target-specific successful draws. The original centered IJ residual includes both terms. The observed bank has 5,000 subject-Gaussian columns. A separate 5,000-draw inner bank is shared across 1,000 first-layer states. Both calibrated procedures use the same corrected numerator centered at the immediate parent’s coefficient for the child-selected reporting coordinate. Signed type-1 quantiles use either the child IJ scale or the corresponding fitted influence norm. Successful positive finite-bank corrected IJ has priority, followed by positive raw IJ and the ordinary fitted scale. Simultaneous critical values use separate six-coordinate subgroup and complement families.\n\n"
    doc+="### Attempts, streams and availability\n\n"
    rows=[]
    for name,key in [("Attempted","attempted"),("Successfully analyzed","analyzed"),("Analysis failure","analysis_failed"),
                     ("Identified","identified"),("All six intervals, subgroup","all_methods_complete"),("All six intervals, complement","all_methods_complete")]:
        target="complement" if name.endswith("complement") else "selected"
        rows.append([name,*[f"{int(av.loc[(k,target,METHOD[0]),key]):,}" for k in GAPS]])
    doc+=table(gap_header,rows)
    if baseline is not None:
        old=pd.read_csv(baseline/"results"/"metrics.csv")
        old=old[(old.study=="Cox")&(old.target=="selected")&(old.method==METHOD[5])&(old.quantity=="lower_coverage")].set_index("k")
        doc+="\n\nOriginal 1,000-trial Monte Carlo SEs for calibrated ordinary lower coverage were "+series(fmt(100*old.at[k,"se"]) for k in GAPS)+" percentage points. At this milestone they are "+metric_series("lower_coverage",METHOD[5],percent=True,field="se")+". The milestones share trials, so their point estimates are correlated. "
        shortfall=[k for k in GAPS if met("lower_coverage",k)<.95]
        if len(shortfall)==3:
            doc+="Observed calibrated ordinary lower coverage remained below 95% at all three gaps."
        elif shortfall:
            doc+="Observed calibrated ordinary lower coverage fell below 95% at design gaps "+series(shortfall)+"."
    doc+="\n\nThe historical 3,000 production streams were retained. The six reserved preflight streams correspond to labels 1001 and 1002 at each gap. Production resumes at label 1003. New stream indices start at 3007 and end at "+f"{3*n+6:,} for this milestone. Every estimate gives equal weight to individual reportable trials. The reference column uses the archived ideal Gaussian integration. These fitted trials quantify the joint effect of fitting, estimating covariance and finite-bank calibration. They cannot apportion discrepancies among those components.\n"
    if n==1000:doc=doc.replace("New stream indices start at 3007 and end at 3,006 for this milestone.","This scoring check contains only the original production streams.")
    doc+="\n\\newpage\n\n## Variance sources and numerical checks\n\n"
    rows=[]
    for target in ("selected","complement"):
        rows.append(["*"+target.capitalize()+"*","","",""])
        for q,label in [("obs_usable","Usable observed inner draws"),("star_success","Successful first-layer states"),
                        ("star_switch","States changing the winner"),("ij_root_usable","Usable IJ roots"),("ord_root_usable","Usable ordinary roots"),
                        ("obs_raw","Observed raw IJ fallback"),("obs_wald","Observed ordinary fallback"),
                        ("child_raw","Child raw IJ fallback"),("child_wald","Child ordinary fallback")]:
            rows.append([label,*[f"{int(var.loc[(k,target),q]):,}" for k in GAPS]])
    doc+=table(gap_header,rows)
    doc+="\n\nAll original analysis sources were checked against their frozen hashes. Generation and inference for historical stream 1 reproduced its saved fields. Scoring the original 3,000 records recovered their full-precision point, coverage, paired, and selection summaries. Every reported trial has a unique stream index and gap/replicate pair. Statistical failures stay in the attempted denominator. Two-sided cover counts were also checked directly from interval endpoints. Individual operating-characteristic SEs use the empirical standard deviation divided by the square root of the available trial count. Paired SEs use within-trial differences on common records.\n\n"
    doc+="The full-precision CSVs distinguish absence of a winner from unavailability following identification. Coverage numerators are in the sum column of metrics.csv. Source-specific counts, transition frequencies, retained MR terms and common-availability results accompany both milestones. The loader records warnings propagated by the clinical interface. Warnings suppressed inside the native Cox fit cannot be enumerated retrospectively.\n"
    runtime_path=folder/"runtime.csv"
    if runtime_path.exists() and runtime_path.stat().st_size>2:
        timing=pd.read_csv(runtime_path)
        doc+="\nAcross completed extension stages through this milestone, monitored production took "+f"{timing.wall_seconds.sum()/60:.1f} minutes. The peak sampled aggregate proportional memory was {timing.peak_sum_pss_gib.max():.1f} GiB; the configured maximum was 76 dataset workers, one BLAS/OpenMP thread each. This excludes the original 3,000-trial campaign and subsequent scoring and rendering.\n"
    stem=f"REPORT_cox_six_precision_{n}_per_gap_2026-12-03_v01"
    (folder/(stem+".qmd")).write_text(doc)
    quantities=[("raw","Unadjusted estimate"),("mr","MR estimate"),("bias_raw","Unadjusted bias"),("bias_mr","MR bias"),
        *zip(COVER,["Lower coverage (%)","Upper coverage (%)","Two-sided coverage (%)","Lower endpoint above truth (%)","Upper endpoint below truth (%)"]),
        ("L1","One-sided lower"),("U1","One-sided upper"),("L2","Two-sided lower"),("U2","Two-sided upper"),("width","Two-sided width")]
    for center,label in [("raw","raw"),("mr","MR")]:
        for e in ["L1","U1","L2","U2"]:quantities.append((e+"_from_"+center,f"{e} distance from {label}"))
    for target in ("selected","complement"):
        s=front("Fitted-Cox interval comparisons",f"{target.capitalize()} target · {n:,} attempts per gap")
        for j,k in enumerate(GAPS):
            if j:s+="\n\\newpage\n\n"
            s+=f"## Design $k={k}$\n\n"
            s+="Columns denote unadjusted, simultaneous, MR-shifted simultaneous, original IJ, calibrated IJ and calibrated ordinary. L1 and U1 are separate one-sided 95% bounds. L2 and U2 are endpoints of a two-sided 95% interval. Signed distances are center minus lower endpoint or upper endpoint minus center, calculated within trial. Effect quantities use the log-hazard-ratio scale.\n\n"
            rows=[]
            for q,label in quantities:
                rows.append([label,*[fmt(met(q,k,method,target)*(100 if q in COVER else 1)) for method in METHOD]])
            rows.append(["Two-sided intervals available",*[f"{int(met('two_coverage',k,method,target,field='available')):,}" for method in METHOD]])
            rows.append(["Two-sided intervals covering",*[f"{int(met('two_coverage',k,method,target,field='sum')):,}" for method in METHOD]])
            s+=supplementary_table(rows)
            s+="\n\nThe available count and Monte Carlo SE for every cell, and the corresponding Gaussian reference, are in metrics.csv.\n"
        (folder/f"SUPPLEMENT_{target}_{n}_per_gap.qmd").write_text(s)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("folder",type=Path);p.add_argument("per_gap",type=int)
    p.add_argument("--baseline",type=Path)
    a=p.parse_args();generate(a.folder,a.per_gap,a.baseline)
