"""Frozen scalar invariant orbit score-product grid; no physical sampling.
Use exact input time cells from passive grid, score only R0 J component."""
import json,subprocess,os,sys,time
from pathlib import Path
from fractions import Fraction as F
here=Path(__file__).resolve().parent
cells=[(F(i,500),F(i+1,500),2 if i<4 else 1)for i in range(8)]
def fmt(l,h):return f'{int(l*1000):03d}_{int(h*1000):03d}'
def inputstem(l,h):return f'{float(l):.7f}_{float(h):.7f}'
def aggregate():
 rows=[]
 for l,h,n in cells:
    prefix=f'canonical_backward_interval_orbit_{fmt(l,h)}'
    # tuple refinement replaces, never adds to, existing momentum cell.
    tq=here/f'canonical_backward_interval_orbit_tuple_{fmt(l,h)}_certificate.json'
    q=tq if tq.exists()else here/f'{prefix}_certificate.json'
    if q.exists():
       try:r=json.loads(q.read_text())
       except json.JSONDecodeError:continue
       assert F(r['l'])==l and F(r['h'])==h
       rows.append(r)
 s=sum((F(r['physical_product_contribution_upper'])for r in rows),F(0))
 out=dict(scope='partial orbit-averaged score-product physical time cells for invariant scalar pairing, R1 omitted' if len(rows)<8 else 'full orbit-averaged score-product physical integral for invariant scalar pairing, R1 omitted',complete=len(rows),planned=8,sum_upper=str(s),sum_display=float(s),rows=rows)
 (here/'canonical_orbit_score_grid_certificate.json').write_text(json.dumps(out,indent=2)+'\n');print('orbit score cells',len(rows),'sum',float(s),flush=True)
def run(order):
 for i in order:
    l,h,n=cells[i];prefix=f'canonical_backward_interval_orbit_{fmt(l,h)}'
    if (here/f'{prefix}_certificate.json').exists():continue
    stem=inputstem(l,h);dat=here/f'canonical_backward_interval_{stem}.dat';rec=dat.with_suffix('.json')
    # Normal passive runner writes exact same deterministic cells. Do not race its exporter.
    for _ in range(240):
       if dat.exists() and rec.exists():break
       time.sleep(15)
    else:raise RuntimeError('waiting for exact input from passive grid exceeded 1h')
    z=json.loads(rec.read_text());assert F(z['l'])==l and F(z['h'])==h
    for j in range(n):
       q=here/f'{prefix}_block{j}.json';log=here/f'{prefix}_block{j}.log'
       if q.exists()and q.stat().st_size:assert json.loads(q.read_text())['blocks']==n;continue
       print('start orbit',prefix,j,n,flush=True)
       with q.open('w')as f,log.open('w')as g:subprocess.run([str(here/'canonical_backward_interval_orbit'),str(dat),str(n),str(j)],stdout=f,stderr=g,check=True)
       print('done orbit',prefix,j,n,flush=True)
    subprocess.run([sys.executable,str(here/'canonical_score_momentum_product_certificate.py'),str(l),str(h),str(n),prefix],check=True,env={**os.environ,'OPENBLAS_NUM_THREADS':'1','PYTHONDONTWRITEBYTECODE':'1'})
    aggregate()
if __name__=='__main__':
 if len(sys.argv)>1 and sys.argv[1]=='aggregate':aggregate()
 else:run(list(map(int,sys.argv[1:]))or list(range(8)))
