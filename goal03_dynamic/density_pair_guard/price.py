"""Certified nodal transform and conditionally protected positive evaluation of A2."""
from pathlib import Path
import sys
rootp=Path(__file__).resolve().parent
sys.path.insert(0,str(rootp.parent/'density_bern_two'))
from reprice import *
from fractions import Fraction as F
import math
@cache
def control():
    u=[F(float(v))for v in f.Nodes(10).u]
    T=controls(4)
    gap=F(1,10**15)
    error=F()
    # Product of affine factors via iterative degree elevation.
    for l,t in enumerate(u):
        for c in range(4):
            P=[F(1)];d=[F(0)]
            for j,v in enumerate(u):
                if j==l:continue
                n=len(P)
                a,b=[(F(w,4)-v)/(t-v)for w in (c,c+1)]
                rad=gap*(1+2*max(abs(a),abs(b)))/(abs(t-v)-2*gap)
                Y=[F(0)]*(n+1);e=[F(0)]*(n+1)
                for k,(p0,r)in enumerate(zip(P,d)):
                    for z,i,g in [(a,k,F(n-k,n)),(b,k+1,F(k+1,n))]:
                        Y[i]+=g*z*p0
                        e[i]+=g*(abs(z)*r+rad*(abs(p0)+r))
                P,d=Y,e
            for j,(p0,r)in enumerate(zip(P,d)):
                error=max(error,abs(F(float(T[c*10+j,l]))-p0)+r)
    assert error<F('1e-9')
    return T,float(error)
def testform(G,T):
    d=np.einsum('ji,rji->rj',T,T@G)
    mass=np.max(abs(G),axis=(1,2))[:,None]
    length=np.sum(abs(T),1)
    # Entry error <= 1e-9, length perturbation <= 1e-8.
    return np.sqrt(np.maximum(d,0)+mass*(3e-8*(1.+length)+2e-13*length**2)).sum(0)
def terms(D,name):
    i,s,k=key(name)
    T,_=control()
    B=np.zeros((3,11,40))
    for tag in range(3):
        for n in range(1,11):
            B[tag,n]=testform(D[f'{name}_{tag}_{n}'],T)
    E=B[0]**2;W=np.zeros((12,40))
    J=np.arange(11)[:,None]
    W[1:]=np.sqrt(E+np.minimum(J*E,B[1]**2))
    W[:-2]+=np.minimum(np.sqrt(J)*B[0],B[2])[1:]
    W[0]=0. # The remaining momentum -i forbids a constant after multiplication.
    return Beta(i,s,k,E,{():E,(0,):W**2/f.q(s[0][0])},4,9)
def combine(trial=False):
    A=load(rootp/'low.npz')
    path=rootp.parent/'density_pair_angular'
    if trial:
        r=[0,1,1,1,1,1,4,2,1,0,0]
        H={k:a[r[int(k.split('_')[2])]:]for k,a in load(home/'forms.npz').items()}
    else:
        H=load(path/'high.npz')
        layout=json.loads((path/'layout.json').read_bytes())
        for k,v in A.items():assert layout[k]==len(v)+int(k.endswith('_6'))
    assert A.keys()==H.keys() and len(A)==990
    D={k:np.concatenate((A[k],H[k]))for k in A}
    pweight.drift=fockbound.drift
    centers=json.loads((home.parent/'density_force_p/center.json').read_bytes())
    costs={}
    for s in sorted({k.split('_')[0] for k in A}):
        acc=terms(D,s)
        g=centers[str(tuple(sorted(map(abs,acc.i))))]['moments']
        costs[s]=optimize(acc,g)
    assert len(costs)==33
    x=aggregate(costs,lambda _:True)
    return dict(trial=trial,transform=control()[1],padding='1.0001',matrix=[[math.ceil((y*1.0001)*1e10)/1e10 for y in row[:3]] for row in x['matrix']],
                diagnostic=x['total'],rows=costs)
if __name__=='__main__':print(json.dumps(combine('--trial'in sys.argv),indent=1))
