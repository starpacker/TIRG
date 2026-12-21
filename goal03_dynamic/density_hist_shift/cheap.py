"""Exact obstruction for separated hidden-shift estimates. Fitting is optional."""
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_phase_time'))
from transfer import F, K, q, modes, neg, defect, cov, Counter, prod, fac, lru_cache, load, fmt, sq, json, sigma, tau2
from math import ceil
zero=(0,0,0)
e0=F('.02')*sum(K[k]/q[k]for k in K)-F('.824')*(1+sum(1/q[k]for k in K)/2)-F('.824')**3/6
def orbit(k):return tuple(sorted(map(abs,k)))
@lru_cache(None)
def energy(k,z):
    a=[e0**2 if k==zero else F(),F(),F(),F()]
    for H,v in defect(k,z).items():a[len(H)]+=mass(H,v)
    return tuple(a)
def mass(H,v):return v*v*prod(fac(n)for n in Counter(H).values())/prod(q[i]for i in H)
def directions(cam):return (modes['a'],modes['d'],modes['c'if cam=='A'else'e'])
@lru_cache(None)
def atoms(cam,s,k):
    obs=directions(cam)
    vis=set(obs+tuple(neg(t)for t in obs))
    hidden=sorted(i for i in K if i not in vis)
    ind={k:j for j,k in enumerate(hidden)}
    W=Counter()
    for H,v in defect(k,s).items():
        I=tuple(ind[i]for i in H if i not in vis)
        if I:W[len(H),I]+=mass(H,v)
    return hidden,W
def fit(hidden,W):
    import numpy as np
    from scipy.sparse import coo_matrix
    rows=[];cols=[];data=[]
    for j,(_,I) in enumerate(W):
        for i in I:
            rows.append(j);cols.append(i);data.append(float(ratio(hidden[i])))
    A=coo_matrix((data,(rows,cols)),shape=(len(W),len(hidden))).tocsr()
    y=np.array(list(map(float,W.values())))
    u=np.ones(len(hidden))/len(hidden)
    for _ in range(1000):
        d=A@u
        f=(y/d).sum()
        g=A.T@(y/d**2)
        if g.max()<f*1.000001:break
        u*=np.sqrt(g)
        u+=1.e-14;u/=u.sum()
    return [max(1,int(round(x*10**12)))for x in u]
@lru_cache(None)
def ratio(i):return q[i]/sum(energy(orbit(i),0))
def certify(hidden,W,lam):
    assert len(lam)==len(hidden)==117 and all(type(z)==int and z>0 for z in lam)
    grid=10**22
    d0=[ratio(i)*F(t,sum(lam)) for i,t in zip(hidden,lam)]
    cost=0;grad=[0]*len(hidden)
    for (_,I),w in W.items():
        d=sum(d0[i]for i in I)
        cost+=w*grid//d
        for i in I:grad[i]+=ceil(w*grid*ratio(hidden[i])/d**2)
    assert cost<=max(grad)
    return F(cost**2,grid*max(grad))
def cross():
    total=lambda z:sum(sum(energy(orbit(i),z))for i in K)
    D,S=total(1),total(0)
    assert abs(D-F(load('density_score_bound/checked.json')['gamma_norm2']))<F(1,10**23)
    assert abs(D-S-F(load('density_prefix/flux.json')['mean']))<F(1,10**17)
    assert all(sum(energy(orbit(i),1))>=sum(energy(orbit(i),0))>0 for i in K)
    return dict(D=fmt(D),S=fmt(S))
def run(args):
    result=dict(gamma=cross())
    base=load('density_hist_cov/joint.json')
    for cam in 'AB':
        total=F()
        info={}
        for tag,s in [('positive',1),('negative',-1)]:
            prices=[]
            for j,k in enumerate(directions(cam)):
                h,W=atoms(cam,s,k)
                key=cam+tag+str(j)
                if key not in args:args[key]=fit(h,W)
                prices.append(2*certify(h,W,args[key]))
            info[tag]=dict(pairs=[fmt(x,False)for x in prices],floor=fmt(sum(prices),False),previous=base[cam][tag])
            total+=sum(prices)/2
        assert total>F(base[cam]['history'])
        info['floor']=fmt(total,False);info['previous']=base[cam]['history']
        result[cam]=info
    return result
if __name__=='__main__':
    key=here/'weights.json';receipt=here/'checked.json'
    write='--write'in sys.argv
    if write:assert not key.exists() and not receipt.exists()
    weights={} if write else json.loads(key.read_bytes())
    if not write:assert len(weights)==12
    result=run(weights)
    if write:
        for f,d in ((key,weights),(receipt,result)):
            with f.open('x',encoding='ascii') as o:
                json.dump(d,o,indent=2 if f==receipt else None);o.write('\n')
    else:assert result==json.loads(receipt.read_bytes())
    print(json.dumps(result,indent=2))
