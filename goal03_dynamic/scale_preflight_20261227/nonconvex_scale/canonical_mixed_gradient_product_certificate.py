"""Rigorous vector Gaussian chaos product upper for R1=C·∇PCB times past slots.
Uses unaveraged complex gradient upper and exact C rank1/3 norm, no physical sampling."""
from physical_quartic_batch_tangent import M,K,N
from fractions import Fraction as F
from decimal import Decimal as D
from math import isqrt,comb,factorial
from pathlib import Path
import numpy as np,json,sys
here=Path(__file__).resolve().parent
Q=10**30
def up(x):
 x=F(x);assert x>=0;return F(isqrt(x.numerator*Q*Q//x.denominator)+1,Q)if x else F(0)
def pad(x):
 x=F(x);assert x>=0;return x*(1+F(1,10**15))+F(1,10**30)if x else F(0)
def Cnorm():
 kk=np.asarray(M.keys,int);K0=np.asarray(K,int);shells,sh=np.unique(K0,return_inverse=True);vs=[F(2,2*int(k)+3)for k in shells]
 V=sum(vs[sh[i]]for i in range(N));cl=F(987,500)-V/2;C1=cl*cl*V;counts=np.zeros((len(shells),)*3,np.int64)
 for i,a in enumerate(kk):
    for j,b in enumerate(kk):
       mask=np.sum((kk+a+b)**2,axis=1)<=9;counts[sh[i],sh[j]]+=np.bincount(sh[mask],minlength=len(shells))
 C3=sum(F(int(counts[i,j,k]),6)*vs[i]*vs[j]*vs[k]for i,j,k in np.ndindex(counts.shape))
 return {1:C1,3:C3},int(counts.sum())
def run(l,h,n,prefix):
 rows=[json.loads((here/f'{prefix}_block{i}.json').read_text(),parse_float=D)for i in range(n)]
 H={r:sum(pad(a['rank_upper'][r])for a in rows)for r in range(10)}
 C,count=Cnorm();V={r:up(v)for r,v in H.items()if v};Y={k:up(v)for k,v in C.items()}
 # General Hilbert-vector product formula: sum over gradient components is an output contraction;
 # tensor contraction norm <= product of total vector tensor norms. Orthogonality across output chaos ranks.
 Z=[F(0)]*14
 for n,x in V.items():
    for k,y in Y.items():
       for r in range(min(n,k)+1):
          o=n+k-2*r;c=F(factorial(r)*comb(n,r)*comb(k,r))*up(F(factorial(o),factorial(n)*factorial(k)))
          Z[o]+=c*x*y
 norm=up(sum(x*x for x in Z));db=json.loads((here/'certify_passive_local_transfer_grid.json').read_text());fac=F(min((x for x in db['rows']if int(x['degree'])==9 and F(x['T'])>=h),key=lambda x:F(x['T']))['L2_transfer_upper'])
 fee=(h-l)*norm*fac
 scope='strict full-orbit invariant scalar R1 mixed residual contribution using vector chaos product; one time cell' if all('orbit averaged' in x['scope'] for x in rows) else 'strict physical unaveraged R1 mixed residual contribution using generic vector chaos product; one time cell'
 out=dict(scope=scope,l=str(l),h=str(h),gradient_rank_upper={str(k):str(v)for k,v in H.items()},C_rank_square_upper={str(k):str(v)for k,v in C.items()},C_retained_ordered_triples=count,gradient_RMS_upper=float(up(sum(H.values()))),R1_gaussian_RMS_upper=str(norm),R1_gaussian_RMS_display=float(norm),t9_factor=str(fac),physical_R1_contribution_upper=str(fee),physical_R1_contribution_display=float(fee))
 (here/f'{prefix}_certificate.json').write_text(json.dumps(out,indent=2)+'\n');print({k:v for k,v in out.items()if k not in ['gradient_rank_upper','C_rank_square_upper']},flush=True)
if __name__=='__main__':run(F(sys.argv[1]),F(sys.argv[2]),int(sys.argv[3]),sys.argv[4])
