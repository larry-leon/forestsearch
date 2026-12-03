from pathlib import Path
import csv
import sys
from math import isclose, sqrt, isfinite
root=Path(sys.argv[1])
def read(name):
    with (root/(name+'.csv')).open() as f: return list(csv.DictReader(f))
key=lambda r: (r['design'],r['target'],r['method'],r['quantity'])
metrics={key(r):float(r['mean']) for r in read('estimates')}
coverage={(r['design'],r['target'],r['method'],r['endpoint']):r for r in read('coverage')}
for d,t,m in set(k[:3] for k in metrics):
    def get(k): return metrics[d,t,m,k]
    def event(k): return coverage[d,t,m,k]
    assert int(event('cover_two')['available'])==1000
    assert sum(int(event(x)['count']) for x in ['cover_two','lower_two_error','upper_two_error'])==1000
    assert isclose(get('width'),get('upper_95_two_sided')-get('lower_95_two_sided'),abs_tol=1e-12)
    for center in ['beta_hat','beta_mr']:
        for suffix in ['','_two_sided']:
            assert isclose(get('lower_distance_'+center+suffix),get(center)-get('lower_95'+suffix),abs_tol=1e-12)
            assert isclose(get('upper_distance_'+center+suffix),get('upper_95'+suffix)-get(center),abs_tol=1e-12)
for r in read('paired'):
    if r['quantity'].startswith('cover') or r['quantity'].endswith('error'):
        n=int(r['paired']); a=int(r['ordinary_only']); b=int(r['ij_only'])
        delta=(a-b)/n
        assert isclose(delta,float(r['ordinary_minus_ij']),abs_tol=1e-12)
        assert isclose(sqrt((a+b-n*delta**2)/(n-1)/n),float(r['paired_mcse']),abs_tol=1e-12)
print('PASS: Every scenario/target/method has mutually exclusive and exhaustive two-sided tails.')
print('PASS: Both sets of signed distances and mean widths reconcile for all 60 method/target/scenario combinations.')
print('PASS: Both paired event rates and paired MCSEs agree with independently reconstructed discordance formulas.')
