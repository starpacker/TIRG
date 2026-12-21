"""Kinetic transfer on a homogeneous nonzero wave with the true D4 untouched."""
from kinetic import *
class Mixed(Kinetic):
    def __init__(self,mark):
        super().__init__(mark,negative=False)
        output=np.array([n for n,K1 in self.out])
        c=self.cx*0
        x=output[self.by[self.oy]]
        rq=self.M.tocoo()
        c[self.ix[rq.row]]=x[rq.col]
        assert np.all(c[self.ix[rq.row]]==x[rq.col])
        self.post=c
    def power(self,E,N=10):
        # E[m][K-1, t] is a norm bound, not its square.
        M=self.M
        T=np.stack([E[m][k-1]for m,k in self.A])
        floor=1.e-200
        d=np.zeros((12,T.shape[1]))
        X=np.maximum(T[self.cx[self.ix]],1e-100)
        def norm(B,j,k):
            Z=np.zeros((k,B.shape[1]))
            np.add.at(Z,j,B*B)
            return np.sqrt(np.maximum(Z,floor))
        candidates=[]
        for t in range(N):
            W=M.T@X
            u=norm(W,self.oy,len(self.by))
            c=np.zeros((len(self.out),T.shape[1]))
            np.add.at(c,self.by,u)
            Y=W*(c[self.by]/u)[self.oy]
            V=M@Y
            pay=np.zeros((len(self.cx),T.shape[1]))
            np.maximum.at(pay,self.ix,V/X)
            val=np.zeros_like(d)
            np.add.at(val,self.post,pay*T[self.cx]**2)
            candidates.append(np.sqrt(val))
            X=np.maximum(V*(T[self.cx]/norm(V,self.ix,len(self.cx)))[self.ix],1e-95)
        return np.min(candidates,axis=0)
def signed():
    fields=load('pre')
    old=json.loads((folder/'signed.json').read_bytes())
    pre=np.load(folder/'pre.npz')
    for s in ('a','d'):
        for m in (6,7):
            fields[s,m]=fields[s,m]-pre[s+str(m)]+np.array(old[s]['envelope'][str(m)])
    return fields
def branches0():
    sv=signed();v=load('pre')
    op=np.array(json.loads((folder/'scale.json').read_bytes())['op'])
    ans={}
    for i in f.root:
        s=f.abc[i]
        if s=='c':continue
        mat=Mixed(i)
        labels=['coarse','directed','six','seven','eight','nine']
        W=[];old=[]
        for t,h in enumerate(labels):
            E={m:(v if h=='coarse'else sv)[s,m]*(t<=1 or m==t+4)for m in range(6,10)}
            W.append(E)
            c=np.zeros((10,30))
            for m in E:c[m]=np.linalg.norm(E[m],axis=0)
            old.append(op@c)
        C=[]
        # Do not split the time profile across m.
        for o in W:C.append(mat.power(o,6))
        ans[s]={tag:dict(old=x.tolist(),new=y.tolist(),chosen=np.minimum(x,y).tolist())for tag,x,y in zip(labels,old,C)}
    cost={}
    for t in labels:
        cost[t]={}
        for h in ('old','new','chosen'):
            cost[t][h]=bill({s:np.array(a[t][h])for s,a in ans.items()})
            print(t,h,cost[t][h]['total'],flush=True)
    return dict(output=ans,price=cost)
if __name__=='__main__':
    p=folder/'mixed.json'
    t=branches0()
    if '--store'in sys.argv:
        with p.open('x',encoding='ascii')as g:json.dump(t,g,separators=(',',':'));g.write('\n')
    elif p.exists():
        old=json.loads(p.read_bytes())
        for label,price in t['price'].items():np.testing.assert_allclose(price['chosen']['matrix'],old['price'][label]['chosen']['matrix'],rtol=2e-6)
