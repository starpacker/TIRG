"""Post-opening diagnosis of frozen outcomes. No new primary decisions."""
import json
import math
from collections import Counter
from pathlib import Path
from statistics import median
import frozen as f

def split(a,j,g):
    n0,n1,n2=a['hist'][g]
    lam=f.LAM[j]
    r=f.Q/(1-f.Q)
    x=math.log1p(-lam*r*r)
    y=math.log1p(lam*r)
    z=math.log1p(-lam)
    scale=1/(a['k']+g)
    intercept=((n0+n1+n2)*x + (n1+2*n2)*(y-x))*scale
    cost=(2*y-x-z)*n2*scale
    assert abs(intercept-cost-a['logs'][g][j])<1e-8
    return intercept,cost

def upper(a):
    return max(min(split(a,j,g)[0] for g in (0,1)) for j in range(len(f.LAM)))

def failed_where(grid):
    ok=[a for a in grid if a['eligible']]
    if not ok: return 'no_eligible'
    if max(a['L'] for a in ok)>=f.CUT: return 'passed'
    if max(upper(a) for a in ok)<f.CUT: return 'insufficient_intercept'
    return 'double_penalty'

def frac(a,g):
    x,y,z=a['hist'][g]
    return (y+2*z)/(2*(x+y+z))

def describe(rows):
    best=[r['best'] for r in rows]
    fixed=[r['grid'][5] for r in rows]
    counters={}
    for r in rows:
        group=r['file'].split('/')[-1].split('_')[0]
        counters.setdefault(group,[0,0])[int(bool(r['choices']))]+=1
    ok=[r for r in rows if r['choices']]
    return dict(n=len(rows), run_counts_fail_pass=counters,
        seconds_median=median(r['frames']/200 for r in rows),
        k_median=median(a['k'] for a in best),
        median_flip30ms=median(frac(a,0) for a in fixed),
        median_double30ms=median(a['hist'][0][2]/sum(a['hist'][0]) for a in fixed),
        median_double_best=median(a['hist'][0][2]/sum(a['hist'][0]) for a in best),
        median_flip_best=median(frac(a,0) for a in best),
        median_best_log=median(a['L'] for a in best),
        best_log_at_30ms=max(a['L'] for a in fixed),
        median_log_at_30ms=median(a['L'] for a in fixed),
        fixed30=Counter(failed_where([a]) for a in fixed),
        grid=Counter(failed_where(r['grid']) for r in rows),
        fixed30_intercept_alone_below_cut_without_pair_gate=sum(upper(a)<f.CUT for a in fixed),
        grid_both_no_pair_gate=sum(any(a['L']>=f.CUT for a in r['grid']) for r in rows),
        grid_T_B_separate=[sum(any(a['eligible'] and max(a['logs'][g])>=f.CUT
                             for a in r['grid']) for r in rows) for g in (0,1)],
        n_at_1000x_selection_cost=sum(a['L']>=f.CUT+math.log(1000) for a in best),
        n_at_1e6x_selection_cost=sum(a['L']>=f.CUT+math.log(1e6) for a in best),
        median_worst_path_lower_nats_among_passed=median(2*(r['best']['L']-f.CUT) for r in ok) if ok else None)

def run(out):
    data={}
    for g in f.GROUPS:
        rows=json.loads((out / (g+'_grid.json')).read_text())
        data[g]=dict(all=describe(rows),passed=describe([r for r in rows if r['choices']]),
                     failed=describe([r for r in rows if not r['choices']]))
        print(g,data[g]['all'])
    f.save(data,out/'diagnostics.json')

if __name__=='__main__':
    import sys
    run(Path(sys.argv[1] if len(sys.argv)>1 else 'out'))
