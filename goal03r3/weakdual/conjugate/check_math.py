"""The two scalar branches, checked independently against high precision."""
from pilot import np,dual
from mpmath import mp
mp.dps=55
def oracle(x,m):
    # Solve m+log(y/x)=4.6(y−x). Branch W_{−1} gives the concave maximum.
    u=mp.mpf(float(x));ell=mp.mpf(float(m));p=mp.mpf('2.3')
    def d(y):
        z=y-u
        return (y*mp.log(y/u) if y else 0)-z+ell*z-p*z*z
    a=-2*p*u*mp.exp(-2*p*u-ell)
    if a< -1/mp.e:return d(0)
    return max(d(0),d(-mp.lambertw(a,-1)/(2*p)))
if __name__=='__main__':
    pairs=[]
    for u in (.25,.251,.3,.44,.5,.99,1,1.125,2,4,12):
        m=1-4.6*u+np.log(4.6*u)
        for l in (-7.4,-2,-1,-.5,0,.5,1,2,4,8,16,26.5,m-1e-12,m,m+1e-12):
            pairs.append((u,l))
    seq=np.asarray(pairs)
    exact=np.array([float(oracle(u,m)) for u,m in pairs])
    checked=dual(*seq.T,2.3)-exact
    print('cases, least and greatest support error',len(seq),checked.min(),checked.max())
    assert checked.min()>-2e-12 and checked.max()<2e-9

