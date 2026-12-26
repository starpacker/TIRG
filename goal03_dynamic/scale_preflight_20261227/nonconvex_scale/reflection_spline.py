'''Exact rational C1 concave reflected-distance certificate, using LP proposal only.'''
from fractions import Fraction as F
from math import comb
from scipy.optimize import linprog
import numpy as np,json
from pathlib import Path
a=F(5,4);c=F(1,18);dx=F(1,20);n=140;R=dx*n
# shape f'(r_i)=d_i, f' linear on each cell.
def rows(lam):
    for i in range(n):
        r=i*dx
        b=[a*r-c*r**3,dx*(a-3*c*r*r),-3*c*r*dx*dx,-c*dx**3]
        poly=[{} for _ in range(5)]
        def add(k,j,v):poly[k][j]=poly[k].get(j,F(0))+v
        # f_i = trapezoid sum of all preceding cells.
        if i:
            add(0,0,lam*dx/2);add(0,i,lam*dx/2)
            for j in range(1,i):add(0,j,lam*dx)
        add(0,i,-4/dx);add(0,i+1,4/dx)
        add(1,i,lam*dx);add(2,i,-lam*dx/2);add(2,i+1,lam*dx/2)
        for k,v in enumerate(b):
            add(k,i,v);add(k+1,i,-v);add(k+1,i+1,v)
        for j in range(5):
            res={}
            for k in range(j+1):
                w=F(comb(j,k),comb(4,k))
                for q,v in poly[k].items():res[q]=res.get(q,F(0))+w*v
            yield res
def trial(lam):
    rr=list(rows(lam));A=np.zeros((len(rr)+n,n+1))
    for i,row in enumerate(rr):
        for j,v in row.items():A[i,j]=float(v)
    for i in range(n):A[len(rr)+i,i+1]=1;A[len(rr)+i,i]=-1
    rhs=np.zeros(len(A));rhs[:len(rr)]=-1e-7 # explicit strict cushion
    ob=np.zeros(n+1);ob[-1]=-1
    p=linprog(ob,A_ub=A,b_ub=rhs,bounds=[(1,1)]+[(float(max(F(1,50),lam/(c*R*R-a))),1)]*n,method='highs')
    return p
if __name__=='__main__':
    scans=[]
    for lam in map(F,['.04','.05','.06','.07','.08','.09','.10','.12','.14','.16','.20']):
        p=trial(lam);scans.append([str(lam),p.success,float(p.x[-1]) if p.success else None]);print(scans[-1],flush=True)
    # objective λ with prefactor <=12; only exact replay can accept.
    good=[(F(s[0]),s[2])for s in scans if s[1] and s[2]>.084]
    print('good',good,flush=True)
    lam=max(x[0]for x in good);p=trial(lam)
    den=10**12;di=[F(round(v*den),den)for v in p.x]
    # ensure monotonicity after same monotone rounding
    assert di[0]==1 and all(di[j]>=di[j+1] for j in range(n))
    mx=max(sum(v*di[j] for j,v in rr.items())for rr in rows(lam));assert mx<=0 and di[-1]*(c*R*R-a)>=lam
    out=dict(scope='exact rational C1 piecewise quadratic metric f, reflection comparison for 257 modes at rprime=-1.25',scans=scans,lambda_exact=str(lam),R=str(R),dx=str(dx),slope_den=den,slope_num=[int(x*den)for x in di],slope_min=float(di[-1]),W1_prefactor=float(1/di[-1]),max_Bernstein_exact=str(mx),verified_cells=n,verified_coefficients=5*n)
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n');print({k:v for k,v in out.items()if k!='slope_num'},flush=True)
