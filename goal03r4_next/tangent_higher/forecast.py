"""Planning guide for residual gamma moment prices. No source or trial draws.
Approximate Gamma_o by exponential scale 1.3315e-6. Diagnostics, not certificates.
"""
from clock import *
from scipy.special import gamma
def costs():
    z0,*_=p.data()
    out=[]
    for i in range(16):
        out.append(np.array([np.array(list(map(float,z0[k]))) for k in p.LEVELS],dtype=object))
        z0=p.step(z0,p.better)
    return out
def control(rows,r,odd=True):
    s=r/(r-1)
    n=min(5,int(np.floor(s+1.e-10)))
    x=0.
    for row in rows:
        k=-1 if odd else 0
        a=row[n-1][k]
        b=row[n][k] if n<5 else a
        x+=(a**(n+1-s)*b**(s-n))**(1/s)
    return x
def test():
    rows=costs()
    m=np.mean([x[0][-1] for x in rows]);v=.000982446
    d,pr,_=table()
    h=d/32
    U=np.hypot(.111555234/32,v)
    print('average O², rms gamma',m,U)
    for law in ['shift','pi','tilt']:
        print(law)
        for r in [1.25,4/3,1.4,1.45,1.5,1.55,1.6,1.65,1.7,1.8,1.9,2.]:
            z=control(rows,r)/16
            C=[]
            mu=1.3315e-6
            for c in np.arange(.005,.0172,.0001):
                per=.55/32
                const=1.717/.62632568
                if law=='tilt':norm=(U/c)**r
                if law=='shift':norm=const
                if law=='pi':norm=1.
                reserve=norm*np.sinh(c)**r*10./(2**22*.99)
                tail=np.diff(np.sinh(np.maximum(h,c))**r)@pr
                exposure=reserve+tail
                for a in np.arange(0.,5.1e-6,.2e-6):
                    g=mu**r*gamma(r+1)*np.exp(-a/mu)
                    bill=(g+exposure)**(1/r)
                    C.append((m*a+bill*z,c,a,bill*z,bill,exposure,g,z))
            print('r, total, c, shift, risk, raw, prior norm',r,*min(C))
if __name__=='__main__':test()
