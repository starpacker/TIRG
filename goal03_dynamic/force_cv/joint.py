"""Transfer g=i_(D-U)H in joint polynomial blocks. No new random inputs."""
import sys
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'hodge_force'))
from transfer import (F,np,json,fac,comb,ceil,combinations,grid,root,power,show,up,upper,
                      counts,keys,codes,modes,orbits,inv_q,inv_weight,channels,schedule)


def prices():
    fixed=json.loads((here/'costs.json').read_text(encoding='utf8'))
    assert F(fixed['shift'])==F('.1')
    return {F(p):F(row['cost']) for p,row in fixed['bounds'].items()}


def projected_bins(j,m,W,data):
    """Gram contractions over all W, output or both, indexed by free Gaussian momentum."""
    ids,out,mass=data
    n=j+m
    r={1:2,2:6}[j]
    alpha=F(r-1,r)
    R=power(W[2*j/alpha],alpha)
    wt=inv_weight(j,F('.1'),alpha)
    bins=np.zeros((3,m+1,len(keys)),np.int64)
    for w in combinations(range(n),j):
        gs=tuple(i for i in range(n) if i not in w)
        val=up(mass*upper(R*comb(n,j)*fac(m)))
        val=up(val*wt[modes[ids[:,w]].sum(1)])
        for i in gs:
            val=up(val*inv_q[ids[:,i]])
        move=codes[ids[:,w]].sum(1)
        for t in range(m+1):
            v=up(val*upper(F(1,comb(m,t))))
            z=up(v*grid)
            assert z.max()<2**62 and z.min()>=0
            u=np.ceil(z).astype(np.int64)
            tally=sum(map(int,u))
            for legs in combinations(gs,t):
                center=codes[ids[:,legs]].sum(1)
                for i,ix in enumerate((center,center+move,center-codes[out])):
                    encoded=orbits[ix]
                    assert encoded.min()>=0 and int(bins[i,t].sum())+tally<2**62
                    np.add.at(bins[i,t],encoded,u)
    return [[[F(int(x),grid) for x in row] for row in mat] for mat in bins]


def joint(blocks,r,arm):
    # Majorize all Wick orders in M^*M before taking the norm.
    a=[F()]*(2*max(blocks)+1)
    for m,U in blocks.items():
        for n,V in blocks.items():
            for h in range(min(n,m)+1):
                s=m-h
                t=n-h
                x=U[arm][s]
                y=V[arm][t]
                energy=sum(xi*yi/b for xi,yi,b in zip(x,y,counts))
                a[s+t]+=root(energy/F(fac(m)*fac(n)),2)*comb(m,h)*comb(n,h)*fac(h)
    coeff=[F(1)]
    assert r%2==0
    for _ in range(r):
        q=[F()]*(len(coeff)+len(a)-1)
        for i,u in enumerate(coeff):
            for l,v in enumerate(a):
                for h in range(min(i,l)+1):
                    q[i+l-2*h]+=u*v*comb(i,h)*comb(l,h)*fac(h)
        coeff=q
    return dict(cost=show(root(coeff[0],2*r)),Hermite_upper=list(map(show,a)))


def report():
    assert __debug__ and grid==float(grid)
    old=json.loads((here.parent/'hodge_force'/'transfer.json').read_text(encoding='utf8'))
    force=old['results']['i_(D-U) H']
    W=prices()
    d={1:{},2:{}}
    for n in range(1,5):
        data=channels(n)
        for j in range(1,min(n,2)+1):
            d[j][n-j]=projected_bins(j,n-j,W,data)
    total=F(force['gamma'])
    result={'comparison':force['gamma']}
    for j,r in [(1,2),(2,6)]:
        group={name:joint(d[j],r,i) for i,name in enumerate(('HS','W','output'))}
        cost=min(F(x['cost']) for x in group.values())
        total+=cost
        result[str(j)]=dict(cost=show(cost),majorants=group)
    low,high=F(24,5),F(120,19)
    t=(6-low)/(high-low)
    W[6]=power(W[low],1-t)*power(W[high],t)
    for j,m in ((3,0),(3,1),(4,0)):
        _,e,alpha,R=schedule(j,m)
        assert e==F('.1')
        # Upper bound for the old unrounded scaling used in the original tabulation.
        # price_old >= sqrt(R) times the unscaled exact tensor bound.
        ratio=root(power(W[2*j/alpha],alpha)/R,2)
        fee=ratio*F(force['terms'][f'{j},{m}']['norm_upper'])
        result[f'{j},{m}']=dict(relative=show(ratio),cost=show(fee))
        total+=F(show(fee))
    result['norm_upper']=show(total)
    return result


if __name__=='__main__':
    print(json.dumps(report(),indent=2))
