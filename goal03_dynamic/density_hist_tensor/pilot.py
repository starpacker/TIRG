"""First projection of the parity-restricted vector field and its stationary scales."""
from pathlib import Path
import sys
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent/'density_hist_static'))
from score import *
def coefficients(cam,sign,bit=1):
    O=obs(cam);b={k:{}for k in O}
    for k in O:
        if not k[0]%2:continue
        d=force(cam,k,sign)
        for i in q:
            j=diff(k,i)
            if i[0]%2!=bit or i in O or j not in q or not K[i]or not K[j]or j in O:continue
            b[k][i]=d[tuple(sorted((i,j)))]/q[i]
    return b
def calc(cam,s,b):
    O=obs(cam);R=Counter();dev=Counter()
    for k,l in cartesian(O,repeat=2):
        T=source(cam,s,b,k,l)
        if k==neg(l):R.update(T)
        for h,v in T.items():
            dev[len(h)]+=float(v)**2*prod(fac(n)for n in Counter(h).values())/prod(float(q[i])for i in h)
    sig=Counter()
    for h,v in R.items():sig[len(h)]+=float(v)**2*prod(fac(n)for n in Counter(h).values())/prod(float(q[i])for i in h)
    d=Counter();j1=j2=0
    for k,v in b.items():
        for i,m in v.items():
            a=diff(k,i)
            d[a]+=m*m*q[i]
            j1+=float(m*m/(2*q[i]*q[a]))
            j2+=float(K[i]*m*m/(2*q[i]*q[a]))
    j0=float(sum(v/q[a]for a,v in d.items()))
    sd=float(sum(2*v*v/q[a]**2 for a,v in d.items()))**.5
    print(cam,s,round(float(R[()]),5),[round(sig[i]**.5,5)for i in range(1,4)],[round(dev[i]**.5,5)for i in range(4)],*[round(x,6)for x in (j0,sd,j1,j2)],flush=True)
if __name__=='__main__':
    for tag in [1,-1]:
        for bit in (1,0):calc('A',tag,coefficients('A',tag,bit))
