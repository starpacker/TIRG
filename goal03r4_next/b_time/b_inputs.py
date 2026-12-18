"""Read only existing corrected B sources and the new angular ledger."""
import os,sys
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
from pathlib import Path
from functools import lru_cache
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'b_lower'))
from old import *
import quote,paired,mart
from goal03r4_next.a_lower.cone import force
from paired import d2,d4,d02,d04,g2,g4,g02,g04
J=range(3)
scale=R('1.273945')/R('1.2929168')
if __name__=='__main__':
    for i in (48,56,63):
        print('i',i)
        z,a,res,mu=conditioned.moments(i)
        display('z,a,res,moments',z,a,res,*mu)
        for c in map(F,('0','.5','1')):display('coef',str(c),*paired.support(i,c))
        display('cols',*prior.calc()[i])
    rows=[]
    for fn in [lambda C,E,k: C*g02[k]*d2[k]+E*d02[k]*g2[k],
               lambda C,E,k: max(C.b,E.b)*d2[k]*g2[k],
               lambda C,E,k: C*g04[k]*d4[k]+E*d04[k]*g4[k]]:
        rows.append(sum(fn(*old.leg(k,j,r),k) for j in (1,2,3) for r in range(j) for k in J)/4000)
    display('static direct second, antispectrum, fourth',*rows)
    for t in ('.4','.45','.5','.55','.6','.65','.7','.9'):
        display('tail',t,rr(force.probability(t)),rr(force.excess(t)))
    prior.rebase.guard()
