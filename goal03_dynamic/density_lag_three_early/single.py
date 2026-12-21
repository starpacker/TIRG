"""One moving late coordinate. All prior early readouts stay at or before t."""
from pathlib import Path
import sys
local=Path(__file__).resolve().parent
sys.path.insert(0,str(local.parent/'density_lag_four'))
from charge4 import *
from tighter import direct,cost4
from numpy.polynomial import legendre as lg
tmp=base/'single'
def active(E):
    b=list(z.legs)
    for t in E:b.remove(t)
    assert len(b)==1
    return b[0]
def decode(ids):return [tuple(map(int,x[x>=0]))for x in digest(ids,5)]
def shift5(api,tab,e,H,V,verbose=False):
    out=None
    for j in range(0,len(H),3000):
        r,A=through5(api,tab,H[j:j+3000],e)
        T=A@V[j:j+3000]
        if out is None:out=(r,T)
        else:
            g,v=out
            c=np.union1d(g,r)
            w=np.zeros((len(c),V.shape[1]))
            w[np.searchsorted(c,g)]+=v
            w[np.searchsorted(c,r)]+=T
            out=(c,w)
    return out
class Time:
    def __init__(self,d):
        self.N=f.Nodes(d)
        self.x=4*self.N.u
        self.quad=f.Nodes(max(18,d))
    def interp(self,v):return lg.legvander(v/2-1,len(self.x)-1)@self.N.inv
    def integrate(self,R,V):
        rates=q[np.clip(digest(R,5),0,122)]
        rates=np.where(digest(R,5)>=0,rates,0).sum(axis=1)
        y,idx=np.unique(rates,return_inverse=True)
        W=np.empty_like(V)
        mats=[]
        for t in self.x:
            s=t*self.quad.u
            L=self.interp(s)
            Z=np.exp(-(y[:,None]/z.D)*(t-s))*self.quad.w*t*f.h
            mats.append(Z@L)
        A=np.stack(mats,axis=1)
        for j in range(0,len(V),4000):
            a=slice(j,j+4000)
            W[a]=np.einsum('nij,nj->ni',A[idx[a]],V[a])
        return W
    def assignment(self,E):
        # Exact y integration and time interval, up to Legendre interpolation.
        N=f.Nodes(10)
        result=defaultdict(lambda:np.zeros((N.n,len(self.x))))
        for T,w in z.weights().items():
            end=max(T)
            early=canon((i,t)for i,t in zip(z.legs,T)if t<end)
            if tuple(i for i,t in early)!=E:continue
            t0=max(t for i,t in early)
            def add(l,k,W):
                for j,(i,t)in enumerate(early):
                    if t>l:continue
                    rem=tuple((b,max(0,r-l))for b,r in early[:j]+early[j+1:])
                    name=f.shape_name(i,rem,k).replace('/','-')
                    result[name]+=1e6*float(w)*W
            # t=y+k+w, y later than every early slot
            for k in range(end-t0):
                W=[]
                for v in N.u:
                    b=end-t0-k-v
                    x=b*self.quad.u
                    y=end-k-v-x
                    p=np.exp(-f.h*sum(f.q(i)*(y-t)for i,t in early))
                    W.append(b*(self.quad.w*p)@self.interp(x))
                add(t0,k,np.array(W))
            # y=l+v. At least one early slot comes after y.
            for l in range(t0):
                R=f.h*sum(f.q(i)for i,t in early if t<=l)
                a=f.h*sum(f.q(i)*(l-t)for i,t in early if t<=l)
                c=np.exp(-a)*(-np.expm1(-R))/R
                for k in range(t0-l,end-l):
                    add(l,k,c*self.interp(end-l-k-N.u))
        return dict(result)
def build(api,tab,E,d):
    k=active(E)
    e=(z.neg(k),)
    time=Time(d)
    V=np.exp(-time.x[None,:]*(f.h*f.q(k)))
    ids=np.array([1+idx[k]],np.uint64)
    xs={}
    for j in (1,2,3):
        ids,R=shift5(api,tab,e,decode(ids),V)
        V=time.integrate(ids,R)
        print(code(E),j,len(ids),np.linalg.norm(V),flush=True)
        xs['h'+str(j)]=ids;xs['v'+str(j)]=V
    with (tmp/(code(E)+str(d)+'.npz')).open('xb')as g:np.savez(g,**xs)
def roots5(E,d):
    gid=np.load(tmp/(code(E)+str(d)+'.npz'))
    time=Time(d);Z=time.assignment(E)
    keys=gid['h3']
    k=z.neg(active(E))
    n,lam,w=metrics(keys,k)
    H=gid['v3']
    old=json.loads((top/'scale.json').read_bytes())[code(E)]['norms']
    assert set(old)==set(Z)
    res={};err=0.
    N=f.Nodes(10)
    sq=[]
    for j in range(1,6):
        s=n==j
        sq.append(H[s].T@(w[s,None]*H[s]))
    for t,W in Z.items():
        beta=np.einsum('ti,nij,tj->nt',W,sq,W)
        val=np.sqrt(np.maximum(0.,beta))@N.w
        err=max(err,abs(old[t]-val[3]))
        res[t]=val.tolist()
    print(code(E),'delta',err,'peak',max(r[4]for r in res.values()),flush=True)
    assert err<1e-8
    return dict(rows=res,error4=err,size=np.bincount(n).tolist())
def selected():return [E for E in groups()if len(E)==3]
def run():
    tmp.mkdir(exist_ok=True,parents=True)
    d=18
    todo=[E for E in selected()if not (tmp/(code(E)+str(d)+'.npz')).exists()]
    if todo:
        tab=spans_array((),raw())
        with native()as api:
            for E in todo:build(api,tab,E,d)
    res={code(E):roots5(E,d)for E in selected()}
    path=local/'input.json'
    if '--store'in sys.argv:
        with path.open('x',encoding='ascii')as g:json.dump(res,g,indent=1);g.write('\n')
    else:
        old=json.loads(path.read_bytes())
        for k,v in res.items():
            for t,row in v['rows'].items():np.testing.assert_allclose(row,old[k]['rows'][t],rtol=1e-7,atol=3e-9)
if __name__=='__main__':run()
