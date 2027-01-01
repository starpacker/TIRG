"""Small independent, reproducible checks. No experimental reads."""
import numpy as np
from scipy.optimize import linprog
from predict import field_bit,spectrum
from band import intervals,params,initial,work

g=np.random.default_rng(2718)
def band_check(x,a,b,s):
    l,u=intervals(x,s)
    m=np.diff(np.eye(len(x)),axis=0)
    return linprog(np.zeros(len(x)),A_ub=np.vstack([m,-m]),
        b_ub=np.repeat([b,-a],len(x)-1),bounds=np.stack([l,u],axis=1),method='highs').success
for j in range(80):
    n=65
    v=g.uniform(8,84,n) if j%3 else g.uniform(10,75)*np.ones(n)
    u=(np.cumsum(v)+g.uniform(0,1000))%1000
    x=(u<360)|((u>=450)&(u<560))
    if j%2:x=x[::-1]
    for s in initial(x):
        p=params(x,s)
        assert (p is not None)==band_check(x,5,85,s)
        # Independent LP with shared unknown minimum speed
        l,h=intervals(x,s)
        m=np.diff(np.eye(n),axis=0)
        M=np.c_[np.vstack([m,-m]),np.repeat([-1.5,1],n-1)]
        # Impose the absolute upper bound too
        M=np.vstack([M,np.c_[m,np.zeros(n-1)]])
        feas=linprog(np.zeros(n+1),A_ub=M,b_ub=np.repeat([0.,85.],[2*n-2,n-1]),bounds=list(zip(l,h))+[(5,85)],method='highs')
        assert bool(p and 2*p[0]<=3*p[1])==feas.success
    if j%2:continue
    t=g.normal(size=n-1)
    low,high=work(x,t)
    w=t@v[1:]/1000*2*np.pi*20/(n-1)
    assert low-1e-8<=w<=high+1e-8
print('Checked 160 interval systems at absolute and 1.5 ratio bounds, 40 work enclosures')
for d in range(110,181):
    y=(np.arange(1000)[:,None]+np.arange(4)*d)%1000
    x=(y<360)|((y>=450)&(y<560))
    words=x@[8,4,2,1]
    assert not (words==11).any() and (words==13).sum()==200-d
print('Exact 71 discrete shifts on 1000 phases')
for j in range(4):
    x=g.normal(size=(2,60000))
    a=spectrum(x)
    x[1]=x[1,::-1]
    b=spectrum(x)
    assert a['tri']==b['tri'] and a['arrow']==-b['arrow']
    assert abs(a['A']-b['A'])<1e-9
print('Paired reversal checks passed')
