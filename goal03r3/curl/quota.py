"""Passive first-response price, including all signed permutations and all modes."""
from calibration import *
from collections import Counter,defaultdict
from math import factorial
from functools import lru_cache
from pathlib import Path

modes=np.array([x for x in product(range(-3,4),repeat=3) if sum(u*u for u in x)<=9])
motions=np.array([np.eye(3,dtype=int)[list(order)]*sgn
                  for order in permutations(range(3)) for sgn in product((-1,1),repeat=3)])
def sorted_key(xs):
    return tuple(sorted(tuple(map(int,x)) for x in xs))

@lru_cache(None)
def orbit(label):
    vals=np.array(label)
    keys={sorted_key(vals@r) for r in motions}
    return min(keys),len(keys)

def wick(cols,group=True):
    ans=defaultdict(lambda:np.zeros(186))
    def add(modes,coef):
        label=sorted_key(modes)
        if group:
            canonical,n=orbit(label)
        else:
            rev=sorted_key(-np.array(label))
            canonical,n=min(label,rev),1+(label!=rev)
        wt=1.
        for w,c in Counter(label).items():
            wt*=factorial(c)*v[sum(j*j for j in w)]**c
        ans[canonical]+=coef*np.sqrt(wt/n)
    for j in range(3):
        left=np.delete(X,j,axis=0)
        for e in modes:
            f=X[j]-e
            if wave(f)>9 or not e@f:continue
            z=(-9*(e@f))*(cols[j]@(a[wave(e)]*a[wave(f)])**times)
            add([*left,e,f],z)
            for i,x in enumerate(left):
                if not np.any(e+x):
                    add([*np.delete(left,i,axis=0),f],z*v[wave(x)])
                if not np.any(f+x):
                    add([*np.delete(left,i,axis=0),e],z*v[wave(x)])
    for i,j in permutations(range(4),2):
        m=X[i]+X[j]
        if wave(m)>9:continue
        key=tuple(sorted([wave(m),*(wave(x) for x in np.delete(X,[i,j],axis=0))]))
        if key in cols:
            add([*np.delete(X,[i,j],axis=0),m],cols[key])
            cols[key]=np.zeros_like(cols[key])
    return {n:g*h*np.column_stack([z for x,z in ans.items() if len(x)==n]) for n in [3,5]}

def combos(p):
    # Each is the difference between products of two outward innovations.
    lut={tuple(t):(i%186,1 if i<186 else -1) for i,t in enumerate(both)}
    def simple(mask,lag,filter):
        S=np.array(mask)
        U=1-p+p*np.prod(a[k[S]])
        V=1-p+p*np.prod(a[k[~S]])
        r,s=(U**(4*lag),V**(4*lag)) if filter else (1.,1.)
        x=np.zeros(186)
        for lt,rt,d in [(-lag,lag,1),(-lag,0,-r),(0,lag,-s)]:
            t=np.where(S,rt,lt)+2
            t[2:]=np.sort(t[2:])
            if tuple(t) in lut:
                j,sgn=lut[tuple(t)]
                x[j]+=d*sgn
        return x
    for name,mask in [('a+c',[1,1,0,0]),('a-b',[1,0,1,0]),('a',[1,0,0,0]),
                      ('c',[0,1,0,0]),('-b',[0,0,1,0])]:
        for lag in (1,2):
            for filt in (False,True):
                x=simple(np.array(mask,bool),lag,filt)
                if filt:
                    assert abs(x@operator(p,True)).max()<1e-14
                yield name+str(lag)+('R' if filt else '0'),x

def compute(p=.94):
    prob,t=clock(p)
    cols={}
    Z=design(prob,t,cols)
    sig=response(prob,t)
    cov=covariance(p,np.full(10,.001))
    L=np.linalg.cholesky(cov)
    coeff=wick(cols.copy())
    raw=wick(cols.copy(),False)
    print('grouped Wick orbits',coeff[3].shape[1],coeff[5].shape[1])
    print('name, mean, camera SD, relative amplitude, launch harmonic SD, first raw SD, first group SD, cubic, quintic, .305*group/signal')
    def show(name,x):
        s=x@sig
        b=np.sqrt(x@cov@x)
        e=abs(float(x@Z['harmonic'][:,0]))*np.sqrt(2*v[1]*v[5]*v[2]**2/24)
        p1,p2=[np.linalg.norm(x@coeff[n]) for n in [3,5]]
        pre=np.hypot(*(np.linalg.norm(x@raw[n]) for n in [3,5]))
        g1=np.hypot(p1,p2)
        print(name,*('%.6g'%z for z in (s,b,s/b,e,pre,g1,p1,p2,.305*g1/abs(s))))
    for name,x in combos(p):
        show(name,x)
    for key,Y in [('none',Z['none']),('harmonic',Z['harmonic']),('operator',operator(p)),
                  ('operator3',np.column_stack([operator(p),coeff[3]])),
                  ('operator5',np.column_stack([operator(p),coeff[5]])),
                  ('operator35',np.column_stack([operator(p),coeff[3],coeff[5]])),
                  ('operator+degree2',np.column_stack([operator(p),Z['degree2']]))]:
        z=solve_triangular(L,Y,lower=True)
        norm=np.linalg.norm(z,axis=0)
        z=z[:,norm>1e-17]/norm[norm>1e-17]
        U,s,V=np.linalg.svd(z,full_matrices=False)
        Q=U[:,s>1e-10]
        y=solve_triangular(L,sig,lower=True)
        r=y-Q@(Q.T@y)
        w=solve_triangular(L.T,r/np.linalg.norm(r))
        show(key+'-'+str(Q.shape[1]),w)
        if key=='operator35':
            from exact import weights
            trial=np.array(list(map(float,weights())))
            print('exact projected score under calibration')
            show('frozen',trial)
    return coeff,cov,sig
if __name__=='__main__':
    compute()
