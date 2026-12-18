"""High-precision checks on selected already-frozen centers; not a full arithmetic proof."""
import sys
from pathlib import Path
from mpmath import mp
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'upper_a'))
import formal
import numpy as np
from start import weak,force
mp.dps=58
r=mp.mpf
s=mp.sqrt
exp=mp.exp
log=mp.log
def direct(x):
    # Take the generated binary64 centers and table entries as given real numbers.
    i,j,k,C,L,z,D,Q=weak.tables()
    vals=[mp.mpc(complex(a)) for a in x]
    tri=[(a,b,c,r(float(d))) for a,b,c,d in zip(i.tolist(),j.tolist(),k.tolist(),C[:,15])]
    wave=np.asarray(force.wave)
    assert wave.shape==(123,3)
    a=r('2.28')/r('2.68')*(1-r('.99732')**27)
    def V(x):
        u={}
        for (i,j,k),p in zip(wave.tolist(),x):
            for (a,b,c),q in zip(wave.tolist(),x):
                t=(i+a,j+b,k+c)
                u[t]=u.get(t,0)+p*q
        return sum(abs(z)**2 for z in u.values())/24
    base=V(vals)
    W=exp(sum(abs(y)**2 for y in vals)/2-base)
    def moved(sign):
        y=vals.copy()
        y[61]+=sign*a
        ratio=exp(base-V(y)-(abs(y[61])**2-abs(vals[61])**2)/2)
        phi=(sum(y[i]*y[j]*y[k]*z for i,j,k,z in tri)+y[61]*r(float(L[15]))).real
        p2=sum((abs(y[t])**2-1/r(float(q)))*r(float(d)) for t,(q,d) in enumerate(zip(Q,D[:,15])))
        u=sign*phi
        h=[r(1),u]
        for m in range(2,5):h.append(u*h[-1]-(m-1)*r(float(z[15]))*h[-2])
        plus=sum(h[m]/mp.factorial(m) for m in range(5))+p2
        minus=sum((-1)**m*h[m]/mp.factorial(m) for m in range(5))+p2
        return ratio,ratio*plus,ratio*max(0,minus)
    p,b,c=moved(1);q,d,e=moved(-1)
    return [W,(p+q)/2,(p-q)/(p+q),(b+d)/2,(b-d)/2,(c+e)/2,(c-e)/2]
def verify():
    formal.initialize()
    points=0;peak=r(0);err=r(0)
    for j in (0,119,255):
        rng=np.random.Generator(np.random.PCG64DXSM(np.random.SeedSequence([formal.seed,j])))
        source=formal.rows.field(rng,512)
        row=formal.rows.pair2(formal.point(source))
        y=formal.evaluate(row)
        for i in sorted(set([0,int(np.argmax(y)),int(np.argmin(y)),int(np.argmax(abs(row[2])))])):
            exact=direct(source[i])
            peak=max(peak,max(abs(u-r(float(v[i]))) for u,v in zip(exact,row)))
            W,A,m,v,o,w,j0=exact
            assert 0<A and abs(m)<1 and w>=abs(j0) and W<exp(r('1.5'))
            x=r(float(y[i]))
            precise=log(1-r('.95')*min(61,x*r('1.000001')+r('1e-8'))/61)
            fp=np.log1p(-.95*min(61.,y[i]*(1+1e-6)+1e-8)/61)
            err=max(err,abs(precise-r(float(fp))))
            points+=1
    print('frozen centers',points,'peak difference of 7 fields',mp.nstr(peak,15),'log arithmetic difference',mp.nstr(err,15))
    assert peak<r('1e-11') and err<r('1e-14')
if __name__=='__main__':verify()
