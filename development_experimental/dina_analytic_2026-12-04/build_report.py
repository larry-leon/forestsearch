"""Build the standalone dated QMD and the full-precision rows used in its main table."""
import argparse
from pathlib import Path

import pandas as pd

STUDY = Path(__file__).resolve().parent
RESULTS = STUDY / 'results'
REPORT = 'REPORT_DINA_analytic_reference_2026-12-04_v01'
GAPS = (-1, 0, 1)
ROWS = [
    ('selection_probability', 'g1', '$g_1$ (60 subjects)', 'g1_pct'),
    ('selection_probability', 'g2', '$g_2$ (100 subjects)', 'g2_pct'),
    ('selection_probability', 'other', 'Other selected subgroup', 'other_pct'),
    ('selection_probability', 'none', 'No subgroup', 'none_pct'),
    ('mean_selected_size', 'selected', 'Mean selected size', 'mean_selected_size'),
    ('bias', 'Unadjusted', 'Unadjusted', 'unadjusted_bias'),
    ('bias', 'MR', 'Two-term MR', None),
    ('lower_coverage', 'Unadjusted', 'Unadjusted', 'unadjusted_coverage_pct'),
    ('lower_coverage', 'MR-IJ normal', 'MR-IJ normal', None),
    ('lower_distance', 'Unadjusted', 'Unadjusted', 'unadjusted_distance'),
    ('lower_distance', 'MR-IJ normal', 'MR-IJ normal', None)]
HEADERS = {'selection_probability':'Selection probability (%)', 'bias':'Bias (MD)',
           'lower_coverage':'Lower-bound coverage (%)', 'lower_distance':'Distance below unadjusted estimate (MD)'}


def csv(name):
    return pd.read_csv(RESULTS / (name + '.csv'))


def table(headers, rows):
    first_width = 37 if len(headers) == 7 else 42
    separator = '|:' + '-' * first_width + '|' + '----------:|' * (len(headers) - 1)
    lines = ['| ' + ' | '.join(headers) + ' |', separator]
    return '\n'.join(lines + ['| ' + ' | '.join(map(str, row)) + ' |' for row in rows])


def fmt(x, metric):
    if pd.isna(x): return '—'
    return f'{x:.1f}' if metric in ('selection_probability','mean_selected_size','lower_coverage') else f'{x:#.2g}'.removesuffix('.')


def build(destination):
    primary = csv('main_table').set_index(['k','metric','method'])
    raw_slice = csv('selection_slice')
    sliced = raw_slice[raw_slice.residual_nodes == raw_slice.residual_nodes.max()].groupby(['k','metric']).estimate
    sel = sliced.mean()
    sel_se = sliced.sem()
    comp = csv('comparison').query("condition=='all' and target=='complement'").set_index(['k','metric','method'])
    hc3 = csv('fitted_ordinary')
    hc3 = hc3[hc3.power == hc3.power.max()].set_index(['k','target','metric'])
    cells = []
    main_table = []
    for ii, (metric, method, label, key) in enumerate(ROWS):
        if metric in HEADERS and (ii == 0 or ROWS[ii-1][0] != metric):
            main_table.append(['*' + HEADERS[metric] + '*'] + ['']*6)
        row = [label]
        for k in GAPS:
            p = primary.loc[k, metric, method]
            value = p.estimate if key is None else sel[k, key]
            valid = p.valid_mass if key is None else (1. if metric == 'selection_probability' else 1-sel[k,'none_pct']/100)
            cells.append(dict(k=k, metric=metric, method=method, analytic=value,
                              analytic_valid_mass=valid, numerical_se=p.qmc_se if key is None else sel_se[k,key],
                              integration='two-term winning moments' if key is None else 'conditional normal slice',
                              trial_estimate=p.empirical, trial_mcse=p.empirical_mcse, trial_n_valid=int(p.empirical_n_valid)))
            row += [fmt(value, metric), fmt(p.empirical, metric)]
        main_table.append(row)
    selected = pd.DataFrame(cells)
    headers = ['Quantity', 'Ref. $-1$', 'Trial $-1$', 'Ref. $0$', 'Trial $0$', 'Ref. $+1$', 'Trial $+1$']
    parts = []
    def add(s): parts.append(s.strip())
    def page(title): add('\\newpage\n\n## ' + title)
    add('''---
title: "DINA selection, bias and lower-bound coverage"
subtitle: "A conditional Gaussian reference for the four-stratum experiment"
date: 2026-12-04
format:
  pdf:
    pdf-engine: pdflatex
    latex-auto-install: false
    documentclass: article
    papersize: letter
    fontsize: 10pt
    geometry: margin=0.82in
execute:
  enabled: false
---''')
    add('## DINA selected subgroup')
    add('Each gap pairs a **conditional Gaussian reference** (Ref.) with the **10,000 fitted DINA trials** (Trial). The reference uses the treatment assignment and folds from that gap’s first trial, specified clinical covariance, and ideal Gaussian multiplier moments. The trial analyses estimate clinical influences and use finite banks. All estimates and distances are on the treated-minus-control mean-difference (MD) scale.')
    add(table(headers, main_table))
    def get(k, metric, method): return selected.query('k==@k and metric==@metric and method==@method').iloc[0]
    b = get(0,'bias','MR'); u = get(0,'bias','Unadjusted'); cov = get(0,'lower_coverage','MR-IJ normal')
    add(f'When $g_1$ and $g_2$ both have MD 4 ($k=0$), the unadjusted biases were {fmt(u.analytic,"bias")} in the reference and {fmt(u.trial_estimate,"bias")} in the trials. Two-term MR reduced them to {fmt(b.analytic,"bias")} and {fmt(b.trial_estimate,"bias")}. The normal MR-IJ lower bound covered {cov.analytic:.1f}% and {cov.trial_estimate:.1f}%, respectively, against a nominal 95%.')
    page('Design, estimands and availability')
    add('There were 0, 14 and 1 DINA nonselections in the three trial columns, with no analysis errors. The selection denominator is 10,000 at each gap. Selected size, bias, coverage and distance use 10,000, 9,986 and 9,999 trials, respectively. An entry rounded to 0.0% can represent a positive probability.')
    add(r'''In baseline order $(1,1),(1,0),(0,1),(0,0)$, the four fixed stratum sizes are 20, 40, 80 and 260. Half of each stratum receives treatment. With $\tau=\sqrt8$, the effects are $8,\;2+1.5\tau\max(k,0),\;3+1.25\tau\max(-k,0),\;1$. The independent responses have mean $A_i\gamma_s$ and variance 100. The simulation refits DINA in every trial. The reference integrates new outcomes on one campaign assignment and fold pattern per gap. These are conditional comparisons, and a difference can reflect both the conditioning and the covariance or bank convention.''')
    add(r'''Observed selection uses the 60-subject inclusive boundary, native Gaussian DINA discovery qualification, the zero MD floor and maximal clinical ranking. $g_1$ means $X_1=1$ and $g_2$ means $X_2=1$. Each returned membership $H$ is evaluated against its own stratum-weighted $\beta_H$. Bias is estimate minus truth. Lower coverage is $P(L\le\beta_H\mid\mathrm{available})$. All four distance comparisons in the preceding simulation and both here use the unadjusted estimate minus the one-sided lower bound. The zero-winner state has an empty selected set and a 400-subject geometric complement. It contributes no selected-subgroup or induced-complement MR inference. A whole-cohort winner likewise has an empty clinical complement.''')
    none = [sel[k,'none_pct'] / 100 for k in GAPS]
    add(table(['Probability or count'] + ['$k=-1$', '$k=0$', '$k=+1$'], [
        ['Analytic no-selection probability'] + [f'{v:.7f}' for v in none],
        ['Analytic selected availability (normal slice)']+[f'{1-v:.7f}' for v in none],
        ['Analytic complement MR availability']+[f'{comp.loc[k,"bias","MR"].valid_mass:.7f}' for k in GAPS],
        ['Trial selected MR valid']+[str(int(primary.loc[k,'bias','MR'].empirical_n_valid)) for k in GAPS],
        ['Trial complement MR valid']+[str(int(comp.loc[k,'bias','MR'].empirical_n_valid)) for k in GAPS]]))
    add('Analytic denominators are probability masses. The output files also give actual numerical evaluation counts and per-method masses. The direct outer quadrature and the independent normal slice estimate those masses separately. Trial denominators count actual returns. Complement estimates and covered counts are available in the simulation bundle and the supporting files here.')
    add('### Which intervals are available')
    add('The specified-covariance reference supplies unadjusted and normal two-term MR-IJ lower bounds. A second integral evaluates the native fitted-HC3 unadjusted bound. Analytic calibrated ordinary still requires the child-selected, immediately parent-centered calibration-root law. Analytic calibrated IJ additionally requires the local second-moment/IJ calculation at each calibration parent. The completed simulation supplies results for both calibrated methods.')
    operator = (STUDY/'operator.md').read_text().split('### Fitted clinical covariance')[0]
    page('The joint discovery and clinical law'); add(operator)
    add(r'''The Gaussian DINA working design omits the $X_1X_2$ interaction present in the outcome-generating treatment effect. For example, at $k=0$ the working discovery mean in stratum $(1,1)$ is $0.8340+2.2981+2.7430=5.8751$, whereas the true clinical MD there is 8. Thresholding each discovery score at its clinical mean would give a different selection law.''')
    page('Fitted clinical covariance and its unadjusted bound')
    op = (STUDY/'operator.md').read_text().split('### Fitted clinical covariance')[1].split('### Integration of the fitted')[0]
    add(op[op.index('\n'):])
    add(r'''For the unadjusted lower bound the wrapper uses $\widehat\beta-\Phi^{-1}(.95)\|B_H\|$. The six replicate-1 endpoints matched the archived values within $1.8\times10^{-14}$. Equal arm counts allow pooling four within-cell sums of squares in each stratum into $100\chi^2_{n_s-4}$. One common treatment-shift direction leaves arm residuals and fitted SEs unchanged. We integrate it analytically, then integrate the remaining 15 Gaussian and four chi-square coordinates with eight independent scrambles of $2^{17}$ Sobol nodes. The largest fitted coverage numerical SE was 0.0026 percentage points. The MR-IJ row on page one uses the specified clinical covariance.''')
    hcrows=[]
    for target in ('selected','complement'):
        hcrows.append(['*'+target.capitalize()+'*']+['']*6)
        for met, m, label in [('lower_coverage_pct','lower_coverage','Coverage (%)'),('lower_distance','lower_distance','Distance (MD)')]:
            row=[label]
            for k in GAPS:
                empirical = (primary if target=='selected' else comp).loc[k,m,'Unadjusted'].empirical
                row.extend([fmt(hc3.loc[k,target,met].estimate,m),fmt(empirical,m)])
            hcrows.append(row)
    add(table(['Fitted unadjusted', *headers[1:]], hcrows))
    add('Here “Ref.” uses the fitted HC3 scale within each Gaussian outcome state. Conditional fitted-HC3 estimates, usable mass, integration uncertainty and resolution changes by target are in `results/fitted_ordinary.csv`.')
    moment = (STUDY/'moments.md').read_text()
    page('Ideal multiplier corrections and centered IJ'); add(moment.split('\n',1)[1].split('## Region integration')[0].replace('## Conditional correction and IJ','### Conditional correction and IJ'))
    page('Integration and numerical checks')
    add(moment.split('## Region integration')[1].split('## Reproduction')[0])
    add(r'''For the outer law, an independent check conditions on $T=(2A-1)^T\varepsilon/(10\sqrt{400})\sim N(0,1)$. Every clinical contrast increases by $T$, so its rank remains fixed along this direction. Each discovery affine score has positive slope on the three conditioning designs. Row $j$ enters when $T$ exceeds both its discovery and clinical thresholds. In descending clinical order its winning interval ends at the earliest entry of any higher-ranked row. Normal interval probabilities and first moments give selection, mean size, unadjusted bias, coverage and distance. The remaining six coordinates use eight independent scrambles of $2^{16}$ Sobol points. These are the selected-target estimates on page one wherever this slice applies.''')
    add('For the MR rows, the direct outer quadrature uses a mixture of the original Gaussian law and a Gaussian shifted toward zero clinical contrasts. The mixture likelihood ratio restores the specified sampling law and improves evaluation of rare nonselection. Both MR corrections and the IJ use conditional Gaussian winning moments in each outer state’s discovery-qualified family. The same nodes for a region serve its subgroup and complement.')
    settings=csv('integration_settings'); fine=settings[settings.resolution=='fine']
    n_scr = fine.scramble.nunique(); no,nt,inner = (int(fine[c].iloc[0]) for c in ('nominal_nodes','tilted_nodes','inner_power'))
    chk=csv('moment_checks'); valid=chk.absolute_difference <= chk.tolerance
    assert valid.all()
    mr = primary.reset_index().query("method=='MR' or method=='MR-IJ normal'")
    mr_cov=mr.query("metric=='lower_coverage'"); mr_bias=mr.query("metric=='bias'")
    add(f'The finest MR calculation used {n_scr} independent scrambles with {no:,} original and {nt:,} shifted outer nodes per scramble and {2**inner:,} nodes for the remaining inner coordinates. For selected subgroups averaged over winners, the final outer refinement changed MR bias by up to approximately {mr_bias.outer_final_change.abs().max():.4f} MD and the largest change in MR-IJ coverage was {mr_cov.outer_final_change.abs().max():.3f} percentage points. The largest selected MR-IJ coverage numerical SE was approximately {mr_cov.qmc_se.max():.4f} percentage points. Refining the inner layer from 256 to 1,024 changed mean selected MR-IJ distance by at most 0.012 MD. Rare individual winners have larger numerical uncertainty. The results report their numerical errors separately from trial Monte Carlo errors.')
    add(f'The {len(chk)} Gaussian moment comparisons passed. The two-candidate unrestricted benchmark matched to $4.5\\times10^{{-16}}$ and the stable-selection IJ variance was exactly four times ordinary variance. At one full-family state the largest discrepancy from independent direct four-dimensional integration fell from 0.02283 to 0.00113 between 256 and 4,096 nodes per scramble. These validate the moment computation at the checked states. The per-gap outer comparisons are in `results/selection_crosscheck.csv` and `results/comparison.csv`.')
    page('Induced complements and checks against native DINA')
    crows=[]
    for metric in ('bias','lower_coverage','lower_distance'):
        crows.append(['*'+HEADERS[metric]+'*']+['']*6)
        for method in (('Unadjusted','MR') if metric=='bias' else ('Unadjusted','MR-IJ normal')):
            row=[method];
            for k in GAPS:
                p=comp.loc[k,metric,method];row.extend([fmt(p.estimate,metric),fmt(p.empirical,metric)])
            crows.append(row)
    add(table(headers,crows))
    add('The complement is induced by the subgroup winner. Complement truth and limits use the complement’s own subjects. Each comparison above uses available nonempty complements; `results/comparison.csv` also conditions on each observed membership and records nonselection separately.')
    add((STUDY/'operator.md').read_text().split('### Operator checks')[1].split('The native reference paths')[0].split('###')[0])
    page('GRF discovery in the same design'); add((STUDY/'grf_gate.md').read_text().split('\n',1)[1])
    page('Reproduction and review files')
    add('The study directory is `development_experimental/dina_analytic_2026-12-04`. Use this checkout on `experimental/mr-development`. The native learner CI integration is at `dac424ea` and the 30,000 paired-trial result is at `e2df918c`. The analytic operators and checks are at `5566b2d8`, and the gap-specific integrations are at `f9324623`. The simulation report and the full-precision packed trial records are in `development_experimental/learner_table1_2026-12-03/`. The result rows for both learners are preserved there.')
    add('''```bash
s=development_experimental/dina_analytic_2026-12-04
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export _R_CHECK_LIMIT_CORES_=TRUE PYTHONDONTWRITEBYTECODE=1
Rscript --vanilla "$s/operator.R"
Rscript --vanilla "$s/check_grf_gate.R"
python3 "$s/check_moments.py"
python3 "$s/check_rule_rows.py"
python3 "$s/check_selection_slice.py"
python3 "$s/fitted_ordinary.py"
nice -n 15 python3 "$s/operating_characteristics.py" --workers 10
python3 "$s/build_report.py"
(cd "$s" && quarto render REPORT_DINA_analytic_reference_2026-12-04_v01.qmd)
```''')
    add('The Gaussian code uses NumPy, SciPy, pandas and a local C++ compiler. The small native checks use R and the existing forestsearch, grf and policytree packages. Integration runs at trial-independent quadrature nodes, without native learner refits at those nodes. The full-precision rows for page one are in `results/reported_reference.csv`. `results/integration_scrambles.csv` and `results/integration_resolution.csv` retain the separate numerical integrations. `results/empirical_by_winner.csv` and `results/comparison.csv` give the fitted-trial comparisons and target-specific denominators. `inputs/` contains the conditioning designs, 22-rule map, means and joint covariance. The independent checks retain their measured errors in `results/`.')
    add('The next extension is the ordinary-studentized calibration-root integral conditional on each parent’s realized family and child-selected identity. A fitted-MR comparison additionally needs the verified random HC3 cross-products jointly with selection, and native finite-bank terms for a finite-bank comparison. The GRF gate requires the adaptive out-of-bag remainder described on the preceding page.')
    destination.mkdir(exist_ok=True,parents=True)
    path=destination/(REPORT+'.qmd'); content='\n\n'.join(parts)+'\n'
    if path.exists() and path.read_text()!=content: raise FileExistsError('Choose a new report version for a different edition')
    path.write_text(content)
    (destination/'results').mkdir(exist_ok=True)
    selected.to_csv(destination/'results/reported_reference.csv',index=False,float_format='%.17g')
    print(path)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir', type=Path, default=STUDY)
    build(parser.parse_args().output_dir)
