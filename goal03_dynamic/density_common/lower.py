"""Certified obstruction on rank 7 alone, using the 1582 common controls."""
from common_fit import *
sys.path.insert(0,str(base.parent/'density_factor'))
from factor import factor
from math import isqrt
S=1<<168
P=10**49
R=1<<40
def input7(stems):
    data={}
    for B,t,a,b in src.load_terms(7):
        j,n=stems[B]
        k=-sum(q.w[i] for i in B)
        r=7-len(B)
        assert r in (2,3)
        # All common-column coefficients multiplied by 150000
        f=n*(-25000 if r==3 else 3*(t-q.q[q.ix[k]]-22087))
        for U,m in src.suffix(k,r)[t]:
            H=q.canon(B+U)
            row=data.setdefault(H,{})
            row[-2]=row.get(-2,0)+(b-a)*m
            row[-1]=row.get(-1,0)+a*m
            row[j]=row.get(j,0)+f*m
    assert len(data)==133945
    return data
def exact(cols,data):
    n=len(cols)+1
    G=[[0]*(j+1)for j in range(n)]
    Hwidth=0
    touches=0
    while data:
        h,row=data.popitem()
        width=row.pop(-2)
        d=row.pop(-1)
        assert d*(d+width)>0
        assert width>=0
        num=q.mul(h)*500**8
        den=q.orbit(h)*prod(q.q[i]for i in h)*q.rate(h)
        w=num*S//den
        Hwidth+=-((-num*S*width**2)//den)
        assert w>0
        keys=sorted(row.items())+[(n-1,d)]
        for pos,(i,u) in enumerate(keys):
            p=w*u
            for j,v in keys[:pos+1]:G[i][j]+=p*v
        touches+=len(keys)
    assert Hwidth*10**70 < S*P*P
    return G,dict(width_numerator=Hwidth,width_squared_divisor=S*P*P,
            width_bound='1e-35',entries_before_Gram=touches)
def verify(G,level):
    # Floor each entry of the rescaled matrix, then subtract n ulps on
    # the diagonal to account for all off-diagonal errors, in either sign.
    n=len(G)
    D=[1+isqrt(r[-1]) for r in G]
    assert all(i>1 for i in D)
    A=np.zeros((n,n),np.int64)
    for i,row in enumerate(G):
        A[i,:i+1]=[(v*R)//(D[i]*D[j]) for j,v in enumerate(row)]
    A[-1,-1]+=(-S*P*P*level**2*R)//(D[-1]**2)
    A.flat[::n+1]-=n
    note={}
    return factor(A,shift=20,report=note),note
if __name__=='__main__':
    cols,stems=setup()
    H=input7(stems)
    print('rows',len(H),file=sys.stderr,flush=True)
    G,meta=exact(cols,H)
    threshold=F('6.017')
    yes,report=verify(G,threshold)
    assert yes
    print(json.dumps(dict(controls=len(cols),rank=7,unit='1e-6',scope='full rank seven against common controls',
        gram=meta,reference_lower=str(threshold),certificate=report,
        guaranteed_after_width='6.016999999999'),indent=1))
