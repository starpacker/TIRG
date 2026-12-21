from main import *
from zipfile import ZipFile
from io import BytesIO
from math import comb
def noise():
    import numpy as np
    root=here.parent.parent
    baseline=json.loads((root/'goal03r4_next'/'baseline.json').read_bytes(),parse_float=R)
    values=baseline['development']['camera_noise']
    with np.load(root/'out/steady/anchor.npz',allow_pickle=False)as z:
        coeff=[R.from_float(float(x))for x in z['var']]
    with ZipFile(root/'archive/TIRG_Phase03_Fixed_Drive_Closeout.zip')as af:
        with np.load(BytesIO(af.read('refresh_audit/projected_tree/FROZEN.npz')),allow_pickle=False)as z:
            archived=[R.from_float(float(x))for x in z['camera_var']]
        assert 'np.sqrt(s/2)*(rng.normal(size=film.shape)+1j*rng.normal' in af.read('src/posterior_smoothing.py').decode()
    for i,k in enumerate([a,d,c]):
        assert 0<min(values[i],coeff[i],archived[i])<=max(values[i],coeff[i],archived[i])<s[k]
    print('calibration',s)
def angular(P):
    def pos(p):
        return p if next(x for x in p if x)>0 else tuple(-i for i in p)
    # Directly compute the two-copy average of the second moment,
    # enumerating all distinct rotated rows.
    images={tuple(pos(tuple(u*v[j]for j,u in zip(J,S)))for v in axes)
            for J in permutations(range(3))for S in product((1,-1),repeat=3)}
    weights=Counter()
    for W in images:
        for m,x in P.data.items():
            w=x/R(len(images))/prod(z**p for z,p in zip(q,m))
            weights[tuple(sorted(j for j,p in zip(W,m)for l in range(p)))]+=w
    value=sum(w*v*prod(fac(j)for j in Counter(Q+Q2).values())for Q,w in weights.items()for Q2,v in weights.items())
    assert value==P.gaussian()**2+P.var()
def adj(links):
    # Enumerate by original noise masks then compare with the incidence
    # formula. Symbolic real variance is half this complex product.
    P={}
    for n in links:
        for i,j,w in [(n,n+1,1),(n+1,n,-1)]:
            t=(3*i+a,3*i+d,3*i+d,3*j+c)
            for mask in range(1,16):
                noise=tuple(sorted(v for r,v in enumerate(t)if mask&(1<<r)))
                true=tuple(sorted(v for r,v in enumerate(t)if not(mask&(1<<r))))
                P.setdefault(noise,Counter())[true]+=w
    cov=Counter()
    for y,col in P.items():
        m=prod(fac(i)for i in Counter(y).values())
        for (x,r),(z,t) in product(col.items(),repeat=2):
            cov[x,z,tuple(sorted(w%3 for w in y))]+=m*r*t
    expected=Counter()
    def g(n):return (3*n+a,3*n+d,3*n+d)
    def f(n):return (3*n+c,)
    # The five monomials in Var(theta_g|X).
    def var(n):
        x,y=3*n+a,3*n+d
        return [((y,y),(a,),1),((x,y),(d,),4),((y,),(a,d),4),((x,),(d,d),2),((),(a,d,d),2)]
    for i in range(5):
        cut=[(n,w)for n,w in ((i-1,1),(i+1,-1)) if min(n,i)in links]
        for (j,r),(k,t)in product(cut,repeat=2):
            expected[g(j),g(k),(c,)]+=r*t
            for X,N,l in var(i):
                expected[tuple(sorted(X+f(j))),tuple(sorted(X+f(k))),N]+=l*r*t
    for n in links:
        for i in (n,n+1):
            for X,N,l in var(i):expected[X,X,tuple(sorted((c,)+N))]+=l
    assert cov==expected
    assert sum(1 for j in range(5)if j-1 in links and j in links)==sum(n+1 in links for n in links)
    print('conditional variance expansion',links,len(cov))
def time_integrals():
    from math import factorial
    from main import J,exp
    for y in [alpha,beta]:
        assert J(y)>=sum((-y)**k*h**(k+1)/fac(k+1) for k in range(19))
    gap=J(beta)-(exp(beta*h)[0]-exp(2*alpha*h)[1])/(2*alpha-beta)
    # 22-term integral of the product of exponential Taylor expansions,
    # bounding both nonnegative factors from above.
    high=sum((-beta)**i*(-(-2*alpha)**j)*h**(i+j+1)/fac(i+j+1)
             for i in range(23)for j in range(1,22))
    assert gap>=high>0
if __name__=='__main__':
    noise();time_integrals()
    for P in [A,D,C,g,H,V,mixed(C,V),C*g,J(2*alpha)*g+J(2*beta)*C*H]:
        angular(P)
    for links in [(0,1,2,3),(0,3),(1,2)]:adj(links)
    assert run()==json.loads((here/'checked.json').read_bytes())
