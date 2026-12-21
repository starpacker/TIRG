"""Exact receipt checks and independent deterministic quadrature / polynomial tests."""
from jerk import *
import numpy as np
import mpmath as mp
from itertools import product
from static import components
def parse(name):
    return json.loads((here.parent/(name+'.json')).read_bytes())
def identities():
    x=parse('density_propagate/checked')
    close=lambda y,z: abs(F(y)-z)<=F(1,G)
    assert eta==F(parse('density_gauge/candidate')['lam'])/2
    assert b>=(1-eta)*F(parse('density_gauge/checked')['I_upper'])
    assert x['result']==price(x) and len(x['rows'])==84
    for n,row in enumerate(x['units']):
        scale=sum(F(v)**2/w for v,w in zip(row,[6,24,12]))
        sums=sum(map(F,row))
        assert close(x['mark'][n],root(scale) if n<2 else sums)
        for i,v in enumerate(row):
            assert F(v)==sum(F(z[n][0])for s,_,_,z in x['rows'] if s==i)
    return True
def real_walk():
    z=parse('density_propagate/checked')['U']
    N=len(c.X)
    Q=np.asarray(c.q)/500
    T=np.zeros((N,N),complex)
    T[61,61]=1
    for j in range(61):
        T[j,j]=T[122-j,j]=1/np.sqrt(2)
        T[j,122-j]=1j/np.sqrt(2)
        T[122-j,122-j]=-1j/np.sqrt(2)
    T=T/np.sqrt(Q[:,None])
    e=0.
    for i,slot in enumerate(slots[:3]):
        V=np.zeros((N,N))
        for a,d in product(range(N),repeat=2):
            if tuple(x+y for x,y in zip(c.X[a],c.X[d]))!=c.X[slot]:continue
            qa,qd,qk=Q[a],Q[d],Q[slot]
            V[a,d]=.02*(qa*(qa-qk)+qd*(qd-qk))/(qa+qd+qk)
        # Diagonalize one generic rotated real component.
        mat=((T.T@V@T)*np.exp(1j*.743)).real
        ev=np.linalg.eigvalsh(mat)
        # Pair opposite eigenvalues first. Multiplying signed factors one by
        # one is ill-conditioned in double precision at the highest orders.
        assert max(abs(ev+ev[::-1]))<1e-13
        M=np.zeros(25)
        M[0]=1.
        for a in ev[62:]:
            P=np.array([comb(2*l,l)*a**(2*l) for l in range(25)])
            M=np.convolve(M,P)[:25]
        for j in range(2,49,2):
            w=(fac(j)*M[j//2]*2**j/comb(j,j//2))**(1/j)
            e=max(e,abs(float(z[i][str(j)])-w))
    assert e<2e-13
    return float(e)
def direct_polynomial():
    x=np.array([(7*j%19-9+1j*(9*j%13-6))/40 for j in range(123)])
    x[61]=.716
    x[62:]=x[:61][::-1].conjugate()
    Z=x.copy()
    Z[61]+=.824
    @cache
    def wick(w):
        if not w:return 1.
        i=w[0]
        u=w[1:]
        z=122-i
        v=x[i]*wick(u)
        if z in u:v-=u.count(z)/(c.q[i]/500)*wick(u.replace(bytes([z]),b'',1))
        return v
    D={}
    for i in [*slots[:3],61]:
        y=1.974*x[i]-(.824 if i==61 else 0)
        for a in range(123):
            for j in range(123):
                r=tuple(v-u-w for v,u,w in zip(c.X[i],c.X[a],c.X[j]))
                if r==(0,0,0):y-=.18*sum(u*v for u,v in zip(c.X[a],c.X[j]))*Z[a]*Z[j]
                if r in c.id0:y-=Z[a]*Z[j]*Z[c.id0[r]]/6
        D[i]=y
    e=0.
    for n in dn:
        word,q,Y,P=components(n)
        for y,i in zip(Y,[*slots[:3],61]):
            v=D[i]*wick(word.replace(bytes([i]),b'',1))
            z=sum(t0/c.B*wick(w)for w,t0 in y.items())
            e=max(e,abs(z-v))
        for sub in [set([0]),set([1]),set([2]),set([0,2]),set([1,2]),set([2,3]),set([1,2,3]),set([0,2,3]),set([0,1,2])]:
            f=bytes(sorted([slots[v]for v in sub]+[61]*n))
            v=sum(D[i]*wick(f[:r]+f[r+1:]) for r,i in enumerate(f))
            z=sum(t0/c.B*wick(w) for w,t0 in defect(f).items())
            e=max(e,abs(z-v))
    assert e<1e-12
    return float(e)
def kernel_quadrature():
    # Independently integrate original x (and v, if needed) before summing tags.
    # Samples here are quadrature abscissae on time polynomials only.
    mp.mp.dps=43
    z,v=mp.gauss_quadrature(12,'legendre')
    nodes=[((a+1)/2,b0/2) for a,b0 in zip(z,v)]
    def conv(f):return mp.mpf(f.numerator)/f.denominator
    def E(t):return mp.exp(t/k.D)
    def val(row,u):return mp.fsum(conv(y)*E(l+a*u)*u**d for (l,a,d),y in row.items() if y)
    C,S,H=build()
    _,_,M,L=k.drift(p.data6())
    err=mp.mpf(0)
    count=0
    for f in [mp.mpf(0),mp.mpf('.25'),mp.mpf('.5'),mp.mpf('.75')]:
        parts=defaultdict(lambda:mp.mpf(0))
        for (i,rem,j),P in {**M,**L}.items():
            marks=[(r,k.rates[a]) for a,r in rem if r>0]
            R=k.rates[i]+sum(k.rates[a]for a,r in rem if r==0)
            l=min((r for r,q in marks),default=0)
            for cell in range(j+1):
                a=f if cell==j else 0
                xr=[(j+u*(1-a)+a,v*(1-a)*val(P,u*(1-a)+a))for u,v in nodes]
                if cell<l:
                    stop=min(1,l-cell-f)
                    yr=[(cell+f+stop*u, v*stop*R/k.D*E(-R*u*stop)/(1-E(-mp.mpf(R))))for u,v in nodes]
                else:yr=[(cell+f,1)]
                key=i,cap(rem,cell),cell
                for n in dn:
                    active=sum(k.rates[a]for a,r in rem if r<0)+2974*n
                    v0=sum(v*E(-active*(x-cell-f))for x,v in xr)
                    w0=sum(v*E(active*(y-cell-f)-sum(max(0,r-y)*q for r,q in marks)) for y,v in yr)
                    parts[key,n]+=v0*w0/250
        for tag,rows in H.items():
            for n,row in rows.items():
                err=max(err,abs(val(row,f)-parts[tag,n]))
                count+=1
    assert err<mp.mpf('1e-25')
    return count,float(err)
if __name__=='__main__':
    assert identities()
    if '--full' in sys.argv:
        new=evaluate()
        new['result']=price(new)
        assert json.loads(json.dumps(new))==parse('density_propagate/checked')
    output=dict(receipt=True,walk_abs=float(real_walk()),poly_abs=float(direct_polynomial()),time=kernel_quadrature())
    print(json.dumps(output,indent=1))
