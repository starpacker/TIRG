"""Independent prices and 1D transformations. 2D array inputs from collapse."""
from one import *
from math import lcm,isqrt,prod
import sys

keys=dict(a='9',d='18',c='45')
J=load('score_apply/static')['moments']
D0=load('score_direct/verified')['Dminus2']
joint=load('joint/lag')
prior=load('orbit_new/prices')
gauss=load('early_gauss/checked')
SLOPE={F(t['max_lag']):t['J_slope'] for t in load('grad_y_ext/slopes')}
force1=load('pair_force/one')
force2=load('pair_force/direct')
forward=load('force_review/high2')
rows=load('collapse/two')['rows']

def root(x):
    assert x>0
    den=10**40
    v=F(isqrt(ceil(x*den**2)-1)+1,den)
    assert v*v>=x
    return v

def T(vec,l,m=3):
    assert 0<l<=4 and 0<=m<len(vec)
    return sum(comb(m,j)*F(vec[j])*prod(F(l,250)*(F('30.41')+4*t)
              for t in range(j,m)) for j in range(m+1))
def product_price(x,y,m):
    return root(min(F(v)*F(y[2*m-j]) for j,v in enumerate(x) if 0<=2*m-j<len(y)))
def endpoints():
    b={}
    for i in I:
        k=keys[i]
        j=J[k]['0']
        b[i]=[product_price(J[k]['2'],j,m) for m in range(4)]
        for p in range(4):
            label=i+str(p)
            ref=prices['labels'][label]
            early=T([product_price(D0[i],j,m) for m in range(4)],p+1)
            late=min(root(T(D0[i],p+1,y)*F(prior[i+str(12-2*y)]['upper'])) for y in (2,3))
            for tag,x in [('early',early),('late',late)]:
                assert x<=F(ref[tag])<x+F('1e-18')
            assert ref['center']==gauss[i]['force_center']
            assert ref['radius']==gauss[i]['rows'][p]['radius']
    for p in range(4):
        upper=T(list(map(min,zip(*b.values()))),p+1)
        assert upper<=F(prices['common'][str(p)])<upper+F('1e-18')
    return len(prices['labels'])
def checked_pairs():
    histogram=Counter()
    assert len(rows)==len(prices['pairs'])==len(joint['rows'])==344
    for t,pr,w in zip(rows,prices['pairs'],joint['rows']):
        i,j=t['pair']
        x=t['x']+1
        d=x-t['t']-(t['kind']=='t_high')
        assert 1<=d<=x<=4
        rem=[(I[m],d if a<0 else x-a,a==-1) for m,a in t['rem']]
        assert sorted(i+j+''.join(m for m,_,_ in rem))==list(slots)
        # Compare the sixth power directly. No fractional-power code from the source.
        gradient6=(12*h*d*F(SLOPE[d*h][keys[j]]['slope']))**6*T(D0[i],x)**3
        gradient6*=prod(T(J[keys[m]]['6'],r) for m,r,_ in rem)
        assert gradient6<=F(pr['gradient'])**6
        factors=[]
        count=Counter((m,r) for m,r,_ in rem)
        locked=Counter((m,r) for m,r,z in rem if z)
        used=Counter()
        weights=w['weights']
        assert len(weights)==len(w['groups'])
        for a,p,y,v in weights:
            assert v=='1'
            ty,k,r=w['groups'][a]
            used[ty]+=1
            if ty=='rev':
                assert (k,r,p,y)==(i,x,2,4)
                vec=D0[i]
            elif ty=='fwd':
                assert (k,r,p,y)==(j,d,4,1)
                vec=forward[keys[j]]['4']
            elif ty=='field':
                assert (p,y) in ((6,4),(8,3))
                count[k,r]-=1
                vec=J[keys[k]][str(p)]
            elif ty=='force1':
                assert (k[0],r,p,y)==(j,d,3,1) and locked[k[1],d]>0
                count[k[1],d]-=1
                vec=[s['upper'] for s in force1[k]]
            else:
                assert ty=='force2' and (k,r,p,y)==(i+j,d,2,2)
                assert all(together for _,_,together in rem)
                count.clear()
                vec=[s['upper'] for s in force2[k]]
            factors.append((p,y,T(vec,r,y)))
        assert all(c==0 for c in count.values())
        assert used['rev']==1 and used['fwd']+used['force1']+used['force2']==1
        assert used['field']+used['force1']+2*used['force2']==2
        den=lcm(*(p for p,y,v in factors))
        assert sum(den//p for p,y,v in factors)==den
        assert sum(y*(den//p) for p,y,v in factors)==3*den
        assert prod(v**(den//p) for p,y,v in factors)<=F(pr['drift'])**den
        histogram[used['force1']+2*used['force2']]+=1
    return dict(histogram)

def triangle_fees():
    # Inherit only the previously reviewed 2D Bernstein arrays, not the LP or move code.
    sys.path.insert(0,str(here.parent/'collapse'))
    import transport
    groups=transport.batches()
    change={}
    exact={}
    for (i,p),g in groups.items():
        b=[F(pars[f'b{i}{p}_{j}'],10**15) for j in range(9)]
        for idx,pair,u,e,A,err in g:
            assert idx not in change
            r=rows[idx]
            assert i==pair[0] and p==r['x'] and pair==r['pair']
            assert all(m==-1 for _,m in r['rem']) and len(A)==len(u)==190
            copies=slots.count(pair[1])-int(i==pair[1])
            assert copies>0
            v=[abs(u[k]-copies*sum(x*y for x,y in zip(a,b))) for k,a in A.items()]
            change[idx]=sum(v)/380+(e+copies*err*max(map(abs,b)))/2
            exact[idx]=sum(map(abs,u.values()))/380+e/2
            assert dec(exact[idx],23)==r['variation'][1]
    assert len(change)==45
    answer={}
    for name in ('full','omit_p_same_controls','unmoved'):
        cost=Counter()
        ref=target[name]
        for idx,r in enumerate(rows):
            m=F(r['variation'][1])
            if name!='unmoved':m=change.get(idx,m)
            else:m=exact.get(idx,m)
            if name=='full':assert dec(m)==ref['variation'][str(idx)]
            for k,v in prices['pairs'][idx].items():cost[k]+=m*F(v)
        for k,v in cost.items():assert dec(v)==ref['by_term'][k],(name,k,dec(v),ref['by_term'][k])
        total,center=check(name,True)
        total+=sum(cost.values())
        assert dec(total)==ref['radius']
        assert dec(total+abs(center))==ref['sector_upper']
        answer[name]={k:dec(v) for k,v in cost.items()}
    return answer
def audit():
    return dict(one_dimensional=run(),endpoints=endpoints(),pair_types=checked_pairs(),
                from_collapse_triangles=triangle_fees())
if __name__=='__main__':
    print(json.dumps(audit(),indent=2))
