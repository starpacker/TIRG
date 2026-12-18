"""Post-053 reproduction. --checks recomputes the constituent deterministic prices.
Does not start new sampling. Optional --reprice reruns the isolated composition.
"""
from pathlib import Path
from fractions import Fraction as F
from decimal import Decimal as D, getcontext
import argparse, subprocess, sys, os, json
from concurrent.futures import ThreadPoolExecutor
import population
getcontext().prec=60
root=Path(__file__).resolve().parent
env=dict(os.environ,PYTHONUTF8='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
def run(line):
    name,*args=line.split()
    j=[sys.executable,'-X','utf8','-B','-u',str(root/(name+'.py')),*args]
    print('check',line,flush=True)
    s=subprocess.check_output(j,cwd=root.parent,env=env).decode('utf-8').strip().splitlines()
    assert s
    print('done',line,s[-1][:118],flush=True)
    return s
def checks():
    # Different inputs are checked in separate Python interpreters.
    batch=['gate_fix/chain','source_fix/verify','gate_lift/audit --products',
        'lower_fix/price --mode fresh --cold .000132441733382 .000261850750913 .002',
        'lower_fix/sign .000132441733382 .000261850750913','lower_fix/risk',
        'lower_fix/static_bound','lower_fix/swap','lower_fix/lineage',
        'gibbs_fix/honest','gibbs_fix/law_new','visible/ashen/direction','gate_fix/low',
        'weakdual/receipt','weakdual/selection','weakdual/orbit_flow/checks',
        'weakdual/spectrum/examples','pupil/audit/matching','pupil/audit/replay',
        'adjoint/power_test','relief/test','relief/fiber','relief/positive','weakdual/hidden/atom_credit',
        'fold/exact','fold/collision','visible/ashen/checks','start_fix/posterior','start_fix/transfer',
        '../research156/bound']
    with ThreadPoolExecutor(2) as pool:
        for _ in pool.map(run,batch):pass
def arithmetic(data):
    r=population.price(data)
    dec=lambda x:D(str(x))
    vals=r['conditional_population_intervals']
    a,A,b,B=(dec(vals[i][side]) for i in 'AB' for side in ('lower','upper'))
    u,v=a.ln()-2*B.ln(),A.ln()-2*b.ln()
    q=r['contrast']
    assert dec(q['lower'])<u<v<dec(q['upper']) and dec(q['width_upper'])>v-u
    for tag in 'AB':
        z=r[tag+'_projection']
        x,y,L,Q,E=map(dec,(z['observable_mean_lower'],z['observable_second_upper'],
               vals[tag]['lower'],z['Q_upper'],z['residual_upper']))
        assert x>0 and y>x*dec(z['clip']) and 2*x*x/y>L and E>Q-L/2
    return r
def main():
    parser=argparse.ArgumentParser()
    for key in ('checks','emit','reprice'):
        parser.add_argument('--'+key,action='store_true')
    a=parser.parse_args()
    assert __debug__ and 'PYTHONOPTIMIZE' not in env
    if a.checks:checks()
    data=json.loads((root/'reduced.txt').read_text('utf-8').splitlines()[-1])
    record=arithmetic(data)
    if a.reprice or a.checks:
        new=json.loads(run('reduced --full')[-1])
        assert arithmetic(new)==record
    if a.emit:print(json.dumps(record,indent=2))
    else:
        assert record==json.loads((root/'BASE_204.json').read_text('utf-8'))
        print('Matched corrected base certificate before window pricing',record['contrast'])
if __name__=='__main__':main()
