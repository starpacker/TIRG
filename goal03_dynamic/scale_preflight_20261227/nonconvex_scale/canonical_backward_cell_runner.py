"""Frozen eight .002 time cells; sequential interval covariance blocks, exact upper integration."""
import os,sys,subprocess,json,time
from pathlib import Path
from fractions import Fraction as F
from decimal import Decimal as D
from math import isqrt
here=Path(__file__).resolve().parent
# Early groups have max rank5 before the second C; choose four blocks for memory.
# Mid groups may have more prior factors, keep four until the last two cells.
cells=[(F(i,500),F(i+1,500),4 if i<6 else 2)for i in range(8)]
def tag(l,h):return f'{float(l):.7f}_{float(h):.7f}'
def certificate(l,h,n):
 z=tag(l,h)
 p=here/f'canonical_backward_interval_{z}.json'
 if not p.exists():return None
 meta=json.loads(p.read_text());assert F(meta['l'])==l and F(meta['h'])==h
 total=F(0);rows=[]
 for j in range(n):
    q=here/f'canonical_backward_interval_{z}_block{j}.json'
    if not q.exists() or not q.stat().st_size:return None
    try:r=json.loads(q.read_text(),parse_float=D)
    except json.JSONDecodeError:return None
    assert r['blocks']==n and r['block']==j
    u=F(r['real_square_hi']);assert u>=0
    # Pad representation of binary64 outward endpoint printed with 17 significant digits.
    total+=u*(1+F(1,10**15))+F(1,10**30)
    rows.append(dict(block=j,display_square_upper=str(u)))
 # sqrt via exact integer arithmetic, ceil at 10^-24.
 Q=10**24;r=isqrt(total.numerator*Q*Q//total.denominator)+1;rm=F(r,Q);assert rm*rm>total
 db=json.loads((here/'certify_passive_local_transfer_grid.json').read_text())
 fac=next(F(x['L2_transfer_upper'])for x in db['rows']if int(x['degree'])==8 and F(x['T'])==h)
 fee=(h-l)*fac*rm
 out=dict(scope='strict physical passive conditional residual contribution over this entire cell',l=str(l),h=str(h),blocks=n,gaussian_square_upper=str(total),gaussian_RMS_upper=str(rm),prefix_transfer_upper=str(fac),physical_integral_contribution_upper=str(fee),physical_integral_display=float(fee),receipts=rows)
 (here/f'canonical_backward_interval_{z}_certificate.json').write_text(json.dumps(out,indent=2)+'\n')
 return out
def aggregate():
 rows=[certificate(l,h,n)for l,h,n in cells]
 out=[r for r in rows if r]
 total=sum((F(r['physical_integral_contribution_upper'])for r in out),F(0))
 a=dict(scope='partial strict contributions' if len(out)<8 else 'strict complete passive conditional error ||u-u0-u_C||_mu upper over full movie',complete=len(out),planned=8,certified_cells=[(r['l'],r['h'])for r in out],sum_upper=str(total),sum_display=float(total),rows=out)
 (here/'canonical_backward_interval_grid_certificate.json').write_text(json.dumps(a,indent=2)+'\n');print('certificate',len(out),float(total),flush=True)
 return a
def run(order):
 for i in order:
    l,h,n=cells[i];z=tag(l,h);r=certificate(l,h,n)
    if r:print('already',z,r['physical_integral_display'],flush=True);continue
    dat=here/f'canonical_backward_interval_{z}.dat'
    if not dat.exists():
       with (here/f'canonical_backward_interval_{z}_export.log').open('w')as log:
          subprocess.run([sys.executable,str(here/'canonical_backward_interval_export.py'),str(l),str(h)],stdout=log,stderr=subprocess.STDOUT,check=True,env={**os.environ,'OPENBLAS_NUM_THREADS':'1','PYTHONDONTWRITEBYTECODE':'1'})
    for j in range(n):
       q=here/f'canonical_backward_interval_{z}_block{j}.json';log=here/f'canonical_backward_interval_{z}_block{j}.log'
       if q.exists() and q.stat().st_size:
          r=json.loads(q.read_text());assert r['blocks']==n and r['block']==j;continue
       print('start',z,j,n,flush=True)
       with q.open('w')as f,log.open('w')as g:
          subprocess.run([str(here/'canonical_backward_interval_compact'),str(dat),str(n),str(j)],stdout=f,stderr=g,check=True)
       print('done',z,j,n,flush=True)
    aggregate()
if __name__=='__main__':
 if len(sys.argv)>1 and sys.argv[1]=='aggregate':aggregate()
 else:run(list(map(int,sys.argv[1:]))or list(range(8)))
