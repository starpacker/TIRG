"""Independent normal moment and shell checks on the finite receipts."""
from baseline import F,load,fmt,root,here,json
from math import prod,ceil
from collections import Counter
from itertools import combinations_with_replacement
assert __debug__
def moment(values,r):
    H=[[1],[0,1]]
    for n in range(1,len(values)):
        B=[0]+H[-1]
        for i,a in enumerate(H[-2]):B[i]-=n*a
        H.append(B)
    P=[F(0)]*len(values)
    for h,z in zip(H,list(map(F,values))):
        for i,x in enumerate(h):P[i]+=x*z
    y=[1]
    for _ in range(r):
        z=[F()]*(len(y)+len(P)-1)
        for i,v in enumerate(y):
            for j,w in enumerate(P):z[i+j]+=v*w
        y=z
    return sum(y[j]*prod(range(1,j,2)) for j in range(0,len(y),2))

def run():
    prior=load('local_residual/baseline')
    rows=load('local_residual/bins')
    N=rows['counts']
    assert sum(N)==25**3 and len(N)==455
    C=load('hodge_force/checked')['i_(D-U) H']
    for n,c in enumerate(C['energy_upper_by_degree']):
        # For j=0 and free-leg count 0, summing order-n squared kernels gives
        # the comparison Wick energy after multiplication by n!.
        H=rows['blocks'][f'0_{n}'][0]
        val=F(sum(k for i,e,t,k in H if i==1)*prod(range(1,n+1)),rows['grid'])
        assert F(c)-F('1e-19')<=val<=F(c)+F('1e-8')
    for name,M in rows['blocks'].items():
        j,m=map(int,name.split('_'))
        assert len(M)==m+1
        for h,mat in enumerate(M):
            tally=Counter()
            for i,e,t,k in mat:
                assert 0<=e<=9*j and 0<=t<len(N) and k>=0
                tally[i,e]+=k
            assert all(tally[0,e]==tally[1,e]==tally[2,e] for e in range(9*j+1))
    table=load('local_residual/paired')
    params=load('local_residual/plan')
    for tag,v in table['pairs'].items():
        r=params[tag][0]
        est=root(moment(v['bins'],r),r)
        # Recorded intermediate bins and final costs were separately rounded up.
        assert abs(F(v['upper'])-est)<F('5e-15')
    w=list(map(F,table['diagonal_rms']))
    total=sum(t*t for t in w)
    for i,j in combinations_with_replacement(range(5),2):
        if i==j:continue
        tag=f'{i}{j}'
        v=w[i]*w[j]
        if tag in table['pairs']:v=min(v,F(table['pairs'][tag]['upper']))
        total+=2*v
    assert abs(total-F(table['squared_upper']))<F('1e-16')
    assert F(table['norm_upper'])<F(prior['norm_upper'])<F(load('force_cv/checked')['norm_upper'])
    return dict(groups=len(rows['blocks']),orthogonal_bins=len(N),comparisons=5,
                ordinary_moments=len(table['pairs']),sum_rebuilt=fmt(total))
if __name__=='__main__':print(json.dumps(run(),indent=1))
