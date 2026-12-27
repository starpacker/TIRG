"""Strict eight-cell mixed R1 orbit gradient product grid for invariant scalar pairing.
Separate from passive R0 and score R0J. No actual movie acquisition."""
import os,sys,subprocess,json,time
from pathlib import Path
from fractions import Fraction as F
here=Path(__file__).resolve().parent
cells=[(F(i,500),F(i+1,500),4 if i<4 else 1)for i in range(8)]
def tag(l,h):return f'{int(l*1000):03d}_{int(h*1000):03d}'
def stem(l,h):return f'{float(l):.7f}_{float(h):.7f}'
def prefix(l,h):return f'canonical_backward_mixed_orbit_gradient_{tag(l,h)}'
def aggregate():
 rows=[]
 for l,h,n in cells:
    q=here/f'{prefix(l,h)}_certificate.json'
    if q.exists():
       try:r=json.loads(q.read_text())
       except json.JSONDecodeError:continue
       assert F(r['l'])==l and F(r['h'])==h and 'full-orbit invariant' in r['scope'];rows.append(r)
 total=sum((F(r['physical_R1_contribution_upper'])for r in rows),F(0))
 out=dict(scope='partial orbit-invariant R1 physical integral cells' if len(rows)<8 else 'complete orbit-invariant R1 physical integral upper, score separate',complete=len(rows),planned=8,sum_upper=str(total),sum_display=float(total),rows=rows)
 (here/'canonical_mixed_orbit_gradient_grid_certificate.json').write_text(json.dumps(out,indent=2)+'\n');print('R1 orbit cells',len(rows),'sum',float(total),flush=True)
def run(order):
 for i in order:
    l,h,n=cells[i];pre=prefix(l,h)
    if (here/f'{pre}_certificate.json').exists():continue
    s=stem(l,h);dat=here/f'canonical_backward_mixed_group_interval_{s}.dat';rec=dat.with_suffix('.json')
    if not(dat.exists()and rec.exists()):
       with (here/f'canonical_backward_mixed_group_{s}_export.log').open('w')as log:
          subprocess.run([sys.executable,str(here/'canonical_backward_mixed_interval_group_export.py'),str(l),str(h)],stdout=log,stderr=subprocess.STDOUT,check=True,env={**os.environ,'OPENBLAS_NUM_THREADS':'1','PYTHONDONTWRITEBYTECODE':'1'})
    z=json.loads(rec.read_text());assert F(z['l'])==l and F(z['h'])==h
    for j in range(n):
       q=here/f'{pre}_block{j}.json';log=here/f'{pre}_block{j}.log'
       if q.exists()and q.stat().st_size:assert json.loads(q.read_text())['blocks']==n;continue
       print('start R1 orbit',pre,j,n,flush=True)
       with q.open('w')as f,log.open('w')as g:subprocess.run([str(here/'canonical_backward_interval_orbit_gradient'),str(dat),str(n),str(j)],stdout=f,stderr=g,check=True)
       print('done R1 orbit',pre,j,n,flush=True)
    subprocess.run([sys.executable,str(here/'canonical_mixed_gradient_product_certificate.py'),str(l),str(h),str(n),pre],check=True,env={**os.environ,'OPENBLAS_NUM_THREADS':'1','PYTHONDONTWRITEBYTECODE':'1'})
    aggregate()
if __name__=='__main__':
 if len(sys.argv)>1 and sys.argv[1]=='aggregate':aggregate()
 else:run(list(map(int,sys.argv[1:]))or list(range(8)))
