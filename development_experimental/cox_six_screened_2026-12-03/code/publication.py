"""Build the printable tables and figure from saved summary records."""
from pathlib import Path
import sys
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from summarize import METHOD, MEAS, COV

def display(x):
    if x == 0: return '0'
    return f'{x:.3g}'.replace('-','−')

def md(rows):
    return '\n'.join(["| Quantity | $k=-1$ | $k=0$ | $k=+1$ |","|:---|---:|---:|---:|"]+['| '+' | '.join(map(str,row))+' |' for row in rows])

def build(root):
    out=root/'results';fig=root/'figures';fig.mkdir(exist_ok=True)
    m=pd.read_csv(out/'metrics.csv').set_index(['study','target','method','quantity','k'])
    sel=pd.read_csv(out/'selection.csv').set_index(['study','quantity','k'])
    gaps=(-1,0,1)
    methods=[METHOD[i] for i in (0,3,5)]
    rows=[];records=[]
    def line(section,label,q,method=None):
        cells=[]
        for k in gaps:
            def get(s):
                return m.loc[s,'selected',method,q,k] if method else sel.loc[s,q,k]
            a,b=get('primary'),get('Cox'); unit=100 if q in COV or (method is None and q!='size') else 1
            cells.append(' / '.join(display(x*unit) for x in [a['mean'],b['mean']]))
            records.append([section,label,k,a['mean']*unit,a.se*unit,int(a.available),b['mean']*unit,b.se*unit,int(b.available)])
        rows.append([label,*cells])
    for title,items in [('Selection probability (%)',[
        ('Biomarker positive ($g_1$, $n=60$)','g1',None),('Age $\\leq65$ ($g_2$, $n=100$)','g2',None),
        ('Biomarker negative, age $\\leq65$ ($g_5$, $n=80$)','g5',None),('Mean selected size','size',None)]),
        ('Bias',[('Unadjusted','bias_raw',METHOD[0]),('MR','bias_mr',METHOD[0])]),
        ('Lower-bound coverage (%)',[(v,'lower_coverage',v) for v in methods]),
        ('Mean distance below unadjusted estimate',[(v,'L1_from_raw',v) for v in methods])]:
        rows.append(['*'+title+'*','','',''])
        for item in items:line(title,*item)
    foot='Entries give the Gaussian reference / fitted-Cox simulation. Selection probabilities use all trials. Size and bias condition on selection and availability, and coverage and distances also require a reported bound. Bias and distances are in log-hazard-ratio units. All bounds have nominal one-sided coverage of 95%.'
    (root/'main_table.qmd').write_text(md(rows)+'\n\n'+foot+'\n')
    pd.DataFrame(records,columns=['section','row','k','Gaussian','Gaussian_SE','Gaussian_n','Cox','Cox_SE','Cox_n']).to_csv(out/'main_table.csv',index=False)
    names={'raw':'Unadjusted estimate','mr':'MR estimate','bias_raw':'Unadjusted bias','bias_mr':'MR bias',
        'lower_coverage':'One-sided lower coverage (%)','upper_coverage':'One-sided upper coverage (%)','two_coverage':'Two-sided coverage (%)',
        'lower_two_error':'Lower endpoint above truth (%)','upper_two_error':'Upper endpoint below truth (%)',
        'L1':'One-sided lower','U1':'One-sided upper','L2':'Two-sided lower','U2':'Two-sided upper','width':'Two-sided width'}
    for center in ['raw','mr']:
        for e in ['L1','U1','L2','U2']:
            names[e+'_from_'+center]=f'{e}, from '+('unadjusted' if center=='raw' else 'MR')+' center'
    c=m.reset_index();c=c[(c.target=='complement')&c.study.isin(['primary','Cox'])]
    c.pivot(index=['method','quantity','k'],columns='study',values=['mean','se','available']).to_csv(out/'complement_table.csv')
    secs=[]
    for method in METHOD:
        rows=[]
        for label,quantities in [('Estimates and biases',MEAS[:4]),('Coverage and tails',COV),('Endpoints and width',MEAS[9:14]),('Signed endpoint distances',MEAS[14:])]:
            rows.append(['*'+label+'*','','',''])
            for q in quantities:
                vals=[]
                for k in gaps:
                    vals.append(' / '.join(display(m.loc[s,'complement',method,q,k]['mean']*(100 if q in COV else 1)) for s in ['primary','Cox']))
                rows.append([names[q],*vals])
        rows.append(['Available intervals',*[' / '.join(str(int(m.loc[s,'complement',method,'two_coverage',k].available)) for s in ['primary','Cox']) for k in gaps]])
        secs.append('## '+method+'\n\n'+md(rows))
    explanation='Each cell gives Gaussian reference / fitted Cox, conditional on reporting the induced complement. The Gaussian denominator counts integration points. Each gap has 24,576 primary outer points and 1,000 independent Cox trials. L1 and U1 are separate one-sided 95% limits. L2 and U2 are endpoints of a two-sided 95% interval. Signed distances are center minus lower or upper minus center, computed within trial. All effect quantities are log hazard ratios. The CSV supplies the standard error and available denominator for each entry.'
    (root/'SUPPLEMENT_six_candidate_complement.qmd').write_text('---\ntitle: "Six-candidate Cox comparison"\nsubtitle: "Supplementary table · inference for the selected subgroup’s complement"\nformat:\n  pdf:\n    pdf-engine: xelatex\n    latex-auto-install: false\n    fontsize: 10pt\n    geometry: margin=0.7in\n---\n\n'+explanation+'\n\n'+'\n\n\\newpage\n\n'.join(secs)+'\n')
    figobj,axes=plt.subplots(1,2,figsize=(8.2,3.55),layout='constrained')
    for ax,q,yl in zip(axes,['lower_coverage','L1_from_raw'],['Lower-bound coverage (%)','Distance below unadjusted estimate\n(log hazard ratio)']):
        factor=100 if q in COV else 1
        for i,(method,color,marker) in enumerate(zip(methods,['#356691','#B45822','#15705D'],['o','s','^'])):
            for j,(s,face) in enumerate([('primary','white'),('Cox',color)]):
                x=np.array(gaps)+(i-1)*.19+(j-.5)*.068
                points=[m.loc[s,'selected',method,q,k] for k in gaps]
                ax.errorbar(x,[r['mean']*factor for r in points],yerr=[r.se*factor for r in points],fmt=marker,
                            color=color,mfc=face,mec=color,ms=5,lw=1,capsize=2)
        ax.set(xlabel='Design gap, k',ylabel=yl,xticks=gaps,xticklabels=['−1','0','+1'],xlim=(-1.4,1.4))
        ax.spines[['right','top']].set_visible(False);ax.grid(axis='y',alpha=.16)
    axes[0].axhline(95,ls='--',color='#636363',lw=1)
    handles=[plt.Line2D([],[],marker=mk,ls='',color=col,label=meth) for meth,col,mk in zip(methods,['#356691','#B45822','#15705D'],['o','s','^'])]
    axes[1].legend(handles=handles,fontsize=8,frameon=False,loc='best')
    figobj.savefig(fig/'six_candidate_lower_limits.pdf');figobj.savefig(fig/'six_candidate_lower_limits.png',dpi=240);plt.close(figobj)
if __name__=='__main__':build(Path(sys.argv[1]))
