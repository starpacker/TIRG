"""Exact rational Gaussian five-frame witness Gram and nuisance-adjusted KL bound."""
from fractions import Fraction as F
from itertools import permutations
from pathlib import Path
import sys,json
sys.set_int_max_str_digits(0)
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'tirg_weak_gu_finite_h_ledger'))
from low_triad_kernel import Iv,exp_iv

def det(a):
 n=len(a)
 if n==0:return Iv(1)
 return sum((prod(a[i][p[i]] for i in range(n))*((-1)**sum(p[i]>p[j]for i in range(n)for j in range(i+1,n)))for p in permutations(range(n))),Iv(0))
def prod(xs):
 z=Iv(1)
 for x in xs:z=z*x
 return z
def adj(a):
 n=len(a)
 return [[det([[a[r][c]for c in range(n)if c!=i]for r in range(n)if r!=j])*(-1)**(i+j)for j in range(n)]for i in range(n)]
def bil(x,a,y):
 return sum((x[i]*a[i][j]*y[j]for i in range(len(x))for j in range(len(y))),Iv(0))
def val(lo,hi):return Iv(F(lo),F(hi))
def floor(x,s=10**25):return F((x.numerator*s)//x.denominator,s)
def main():
    # Inputs full exact rational matrix from previous ledger, including 4 lag coefficients.
    D=json.loads((Path(__file__).resolve().parent.parent/'tirg_fixed_movie_multilag_rank/LEDGER.json').read_text())
    out={}
    for m_s,d in D.items():
        m=F(m_s);q=[18+m,45+m]
        mu=[1/q[0]+F('0.00043839161449976796'),1/q[1]+F('0.0002236587457687685')]
        def M(a,i,j):
            return Iv(mu[a]**2)+ (Iv(mu[a]**2)if i==j else exp_iv(2*q[a]*abs(i-j))/(q[a]**2))
        def CV(i,j,k,l):return M(0,i,k)*M(1,j,l)+M(1,i,k)*M(0,j,l)-M(0,i,l)*M(1,j,k)-M(1,i,l)*M(0,j,k)
        G=[[sum((CV(i,i+k,j,j+l)for i in range(5-k)for j in range(5-l)),Iv(0))/((5-k)*(5-l))for l in range(1,5)]for k in range(1,5)]
        for n in range(1,5):assert det([row[:n]for row in G[:n]]).l>0
        dg=det(G);ag=adj(G);out[m_s]={}
        for R,v in d.items():
            cols=[[val(*row[k]['exact'])for row in v['lags']]for k in ['JJ','Jlambda','Jepsilon']]
            rows={}
            for z in (1,2):
                N=cols[1:z+1];T=N+[cols[0]]
                mat=[[bil(x,ag,y)for y in T]for x in T]
                den=det([row[:z]for row in mat[:z]])*dg
                assert den.l>0
                num=det(mat)
                lb=floor(max(F(0),num.l)/den.n)
                ub=max(F(0),num.n)/den.l
                rows[str(z)]={"nuisance_count":z,"mahalanobis_squared_lower":str(lb),"KL_per_J4_lower":str(2*lb),"decimal_KL_per_J4":[float(2*lb),float(2*ub)]}
                if z==1 or R=="4":assert lb>0
                print(m_s,R,z,rows[str(z)]['decimal_KL_per_J4'])
            out[m_s][R]=rows
    Path(__file__).with_name('LEDGER.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
