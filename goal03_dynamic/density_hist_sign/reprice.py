"""Signed upper from a lower certificate on opposite-sign four-products."""
from classes import *
from math import isqrt
import cap
def access(cam,tag):
    pp=cap.entries(cam,tag)
    with np.load(base/f'{cam}_{tag}.npz')as f:table={int(k[1:]):integers(f[k])for k in f}
    @cache
    def N(a,b,r,e,t,g):
        total=pp(a,b,r,e,t,g)
        if r!=2:return total
        i=cols[r].index((a,min(e,a-r-e)));j=cols[r].index((b,min(t,b-r-t)))
        z,p,q=np.indices((8,8,8))
        if 2*e>a-r:p^=z
        if 2*t>b-r:q^=z
        v=total-2*table[g][i,j][z,p,q]
        assert v.min()>=0
        return v
    return N
def budget(cam,tag):
    pp=access(cam,tag)
    U,V,W,X,Y,Z=graph_indices()
    cost=Counter();cross=Counter()
    for g,cnt in Counter(orientations().values()).items():
        T=np.array([permute(g,k)for k in range(8)])
        other=(T[Z],T[V],T[W])
        for n,t,h,x,y in G['graphs']():
            a,b,i=h[0];d,e,s=h[1]
            j=x[0][2];m=x[1][2];k=y[0][2];l=y[1][2]
            z=pp(a,b,i,j,l,0)[U,V,X]*pp(d,e,s,j,k,0)[other]
            z=np.minimum(z,pp(a,d,j,i,s,g)[V,U,Z]*pp(b,e,m,i,s,g)[Y,U,Z])
            z=np.minimum(z,pp(a,e,k,i,s,g)[W,U,Z]*pp(b,d,l,i,s,g)[X,U,Z])
            value=sum(1+isqrt(q-1)for q in z.flat if q)
            cost[n]+=cnt*value
            if n==8 and sorted([i,s])==[1,2]and j==m==k==l==2:cross[n]+=cnt*value
            if n==9 and i==s==1 and sorted([j,m,k,l])==[2,2,2,3]:cross[n]+=cnt*value
    pp.cache_clear()
    raw={n:F(cost[n],3*10**32)for n in range(8,13)}
    prev=G['load']('density_hist_blocks/checked')[cam][tag]
    low=Counter()
    for word,m,v,e,a in G['load']('density_hist_eight/'+cam)[tag]:
        H=bytes.fromhex(word)
        low[len(H)]+=F(16*M.fact(H)*max(0,abs(v)-e)**2,10**36*m)
    fmt=G['up']
    signed={n:raw[n]-low[n]for n in raw}
    envelope={n:F(prev['high'][n-8])for n in raw}
    high={n:min(signed[n],envelope[n])for n in raw}
    assert min(high.values())>0
    def show(x):return [fmt(t)for t in x.values()]
    return dict(raw=show(raw),high_signed=show(signed),high_envelope=show(envelope),
                high=show(high),high_total=fmt(sum(high.values())),previous=prev['high_total'],
                eight_key=fmt(F(cross[8],3*10**32)),nine_key=fmt(F(cross[9],3*10**32)))
if __name__=='__main__':
    data={}
    for cam in 'AB':
        if len(sys.argv)>1 and cam not in sys.argv:continue
        data[cam]={}
        for tag in ('minus','plus'):
            v=budget(cam,tag)
            print(cam,tag,v,flush=True)
            data[cam][tag]=v
    if len(sys.argv)==1:
        p=base/'checked.json'
        if p.exists():assert data==json.loads(p.read_bytes())
        else:
            with p.open('x')as f:json.dump(data,f,indent=1);f.write('\n')
