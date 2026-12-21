"""Audit the exact real/complex camera weights. No stochastic input."""
import sys,os,json,hashlib
from pathlib import Path
from fractions import Fraction as F
from itertools import product
from collections import Counter
from functools import cache
os.environ['OPENBLAS_NUM_THREADS']=os.environ['OMP_NUM_THREADS']='1'
import numpy as np
home=Path(__file__).resolve().parent
for name in ['density_mh_gateaudit','density_hodge_second','density_replica']:
    sys.path.insert(0,str(home.parent/name))
import core,space,basis,forms
N=2197
b=F('.824');m=F('2.974')
ks=[tuple(map(int,i))for i in space.k]
rev=lambda x:tuple(-i for i in x)
K=ks+list(map(rev,ks[1:]))
idx={a:i for i,a in enumerate(K)}
opp=[idx[rev(a)] for a in K]
L=[9*sum(a*a for a in k)for k in K]
q=[m+l for l in L]
@cache
def R(*W):
    return forms.slots(tuple(sorted(K[i]for i in W)))[0]/len(W)
@cache
def tri():
    out=Counter()
    for i,a in enumerate(K):
        for j,c in enumerate(K):
            k=idx.get(tuple(-x-y for x,y in zip(a,c)))
            if k is None:continue
            W=(i,j,k)
            sym=min(tuple(sorted(W)),tuple(sorted(opp[z]for z in W)))
            A,C,J=L[i],L[j],L[k]
            zz=324*sum((a[r-1]*c[r-2]-c[r-1]*a[r-2])**2 for r in range(3))
            g=(m*(A+C+J)+zz)/(100*(q[i]+q[j]+q[k]))
            out[sym]+=g/3+R(*W)
    return out
def pairs(cam):
    d=Counter();r=Counter()
    for i,x in enumerate(K):
        for j,y in enumerate(K):
            if i in cam and j in cam:continue
            k=idx.get(tuple(s+t for s,t in zip(x,y)))
            if k not in cam[:3]:continue
            t=cam.index(k),min(i,j),max(i,j)
            v=F(L[i]+L[j]-L[k],100)-b/2
            h=((L[i]-L[k])*q[i]+(L[j]-L[k])*q[j])/(50*(q[i]+q[j]+q[k]))
            d[t]+=v;r[t]+=v-2*h
    return d,r
def scalar(cam):
    tr=sum(1/a for a in q)
    a=sum((F(k,50)-m*k/(50*(2*k+3*m)))/l for k,l in zip(L,q))
    c=(m-1)/2*(tr+b*b)+(a-m*b)*b-(b**4+6*b*b*tr+3*tr*tr)/24
    quad=[R(i,opp[i])for i in range(123)]
    sh=-sum(d/l for d,l in zip(quad,q))
    lin=R(0)-3*sum(R(i,opp[i],0)/q[i]for i in range(123))
    hid=tr-sum(1/q[i]for i in cam)
    return [a,c,sh,lin,hid/2]+quad
def audit(arm):
    raw=core.table(arm)
    t=space.data()
    assert raw.startswith(t)
    assert hashlib.sha256(t).hexdigest()=='914c1c3d7fc9c14fa9645d9b3512ae6eb539a6b2ee33b06ffc50a2a1040bf169'
    n=len(t)
    def take(dtype,shape):
        nonlocal n
        a=np.frombuffer(raw,dtype,int(np.prod(shape)),n).reshape(shape)
        n+=a.nbytes
        assert np.isfinite(a).all()
        return a
    val=take('<f8',(128,))
    count=take('<i4',(4,))
    A=take('<f8',(1500,4))
    B=take('<f8',(180,5))
    Z=take('<f8',(6,N))
    assert n==len(raw)
    cam=[idx[k]for k in [(1,0,0),(1,1,0),[(1,2,0),(2,1,0)][arm]]]
    cam+=list(opp[i]for i in cam)
    s=scalar(cam)
    assert max(abs(F(float(a))-b)for a,b in zip(val,s))<=F('1e-14')
    assert max(map(abs,s))<3 and max(map(abs,s[5:]))<F('.02')
    maps=[tri(),*pairs(cam)]
    assert tuple(count)==(len(maps[0]),len(maps[1]),0,arm)
    assert len(maps[0])==620 and len(maps[1])<=117
    for matrix,col,ref in zip((A,B,B),(3,3,4),maps):
        seen=set()
        for row in matrix[:len(ref)]:
            k=tuple(map(int,row[:3]))
            assert tuple(row[:3])==k and k not in seen
            seen.add(k)
            assert abs(F(float(row[col]))-ref[k])<F('1e-14')
            assert abs(row[col])<=3 and abs(ref[k])<=3
        assert seen==set(ref)
    assert sum(map(abs,maps[0].values()))<710
    assert all(sum(map(abs,x.values()))<165 for x in maps[1:])
    assert max(Counter(i for w in maps[0] for i in w).values())<=64
    # The six numpy FFT columns are additional, outside the archived Plan.
    ax,_=basis.rational()
    ax={k:F(v*10**21//1,10**21)for k,v in ax.items()}
    for i,l in enumerate(cam):
        for j,point in enumerate(product(range(13),repeat=3)):
            r=sum(x*y for x,y in zip(point,K[cam[i%3]]))
            val=ax[(r+6)%13-6,int(i<3)]
            assert abs(F(float(Z[i,j]))-val)+F('2e-21')<F('1e-14')
    return dict(table_sha256=hashlib.sha256(raw).hexdigest(),triples=int(count[0]),pairs=int(count[1]),
                center_times_1e15=s[1]*10**15//1,true_center_times_1e15=(s[1]+m*b*b/2)*10**15//1)
if __name__=='__main__':
    X=[audit(a)for a in range(2)]
    print(X)
    path=home/'tables.json'
    if '--write' in sys.argv:
        with path.open('x')as f:json.dump(X,f,indent=1);f.write('\n')
    else:assert X==json.loads(path.read_bytes())
