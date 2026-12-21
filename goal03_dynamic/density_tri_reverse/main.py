"""Final semigroup cost of B. Same physical h and unshifted readout denominator."""
from pathlib import Path
import sys
folder=Path(__file__).resolve().parent
sys.path.insert(0,str(folder.parent/'density_phase_reverse'))
from direct import *
from paired import area
legs3=((1,0,0),(1,1,0),(-2,-1,0))
weights=tuple(F(z) for z in ('-.115','-.195','-.92'))
assert tuple(K[i]for i in legs3)==(9,18,45)
def explicit(W):
    z=marked(W,-1)
    bins={}
    target=tuple(sum(k[j]for k in W)for j in range(3))
    for d in sorted(set(map(len,z))):
        g=[Counter()for i in range(d+1)]
        for H,y in z.items():
            if d!=len(H)or not y:continue
            assert tuple(sum(k[j]for k in H)for j in range(3))==target
            mass=y*y*prod(fac(i)for i in Counter(H).values())/prod(q[i]for i in H)
            key=[i*1024+j*32+k for i,j,k in H]
            for r in range(d+1):
                for I in combinations(key,r):g[r][sum(I)]+=ceil(10**32*mass)
        bins[d]=[{i:F(x,10**32*fac(d)*comb(d,r))for i,x in v.items()}for r,v in enumerate(g)]
    u=cov(z);v=walk(bins)
    assert v>=u*u
    return dict(words=len(z),gamma2=fmt(u),gamma4=fmt(v),rms=fmt(sq(u+sigma*sq(v-u*u))))
def tail_bound(scale,j):
    # W <= scale*(R1+R2), with independent Exp(1) variables under gamma only.
    e=F(1)/sum(F(j**i,fac(i))for i in range(75))
    def T(p):return scale**p*fac(p)*(p+1+j)*e
    return scale*j,sq(T(2)+sigma*sq(T(4)))
def one(i):
    k=legs3[i];j,l=legs3[:i]+legs3[i+1:]
    f=explicit((k,));g=explicit((j,l))
    scale=max(1/(n(j)*q[l]),1/(n(l)*q[j]))
    src=load('density_tri_force/k%d.json'%K[k])
    assert tuple(src['mode'])==k and len(src['rows'])==src['n']==8
    x,y=sorted((q[k],q[j]+q[l]))
    u=F(K[k]+3);v=81-u
    I=kernels(u,v)[0][0]
    assert I>0
    vals=[]
    costs=Counter()
    for r,col in enumerate(src['rows']):
        A,B,A4=[F(col[t])for t in ('F','G','F4')]
        b,z=min((b*A**2+v*A4**2,t)for t in range(24)for b,v in [tail_bound(scale,t)])
        terms=dict(F=F(f['rms'])*B,G=F(g['rms'])*A,T=2*sq(tau2*(B**2/n(k)+b)))
        m=area(h*F(8-r,8),x,y)[1]-area(h*F(7-r,8),x,y)[0]
        assert m>0
        for t,w in terms.items():costs[t]+=m*w
        vals.append(dict(cell=r,weight=fmt(m),clip=z,**{t:fmt(w)for t,w in terms.items()}))
    price=10**6*abs(weights[i])/I
    return dict(F0=f,G0=g,alpha=str(q[k]),beta=str(q[j]+q[l]),u=str(u),v=str(v),w=str(weights[i]),
                denominator_lower=fmt(I,False),cells=vals,integral=fmt(sum(costs.values())),
                parts={t:fmt(v*price)for t,v in costs.items()},micro=fmt(sum(costs.values())*price))
def restore():
    d={str(K[k]):one(i)for i,k in enumerate(legs3)}
    return dict(channels=d,micro=fmt(sum(F(v['micro'])for v in d.values())))
if __name__=='__main__':
    result=restore()
    print(result['micro'])
    for t,x in result['channels'].items():print(t,x['micro'],x['parts'])
    dst=folder/'checked.json'
    if '--write'in sys.argv:
        with dst.open('x',encoding='ascii')as f:json.dump(result,f,indent=2);f.write('\n')
    else:assert result==json.loads(dst.read_bytes())
