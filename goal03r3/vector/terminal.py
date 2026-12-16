"""Short-time information relative to pi. True laws, stopped marginals and Gaussian tilt."""
if __package__:
    from .radial import *
else:
    from radial import *
from math import floor,ceil
def terminal(mom,sharp=True,inv=None):
    u,v2,hit=inputs(sharp)
    profile=[R(0)]
    if inv is None:
        pay,rho,_=project(mom,sharp,False,profile)
    else:
        if __package__:
            from .even import joint
        else:
            from even import joint
        pay,rho,_,even,u=joint(mom,inv,sharp,False,profile)
    sd=sqrt(R('2.413e-7'))
    rate=R('.11046')/64 if sharp else R('.001771')
    # Reuse the zero-coordinate shift bound from ../tilt/credit.py.
    d=R('.395551')
    k=R('.008767')
    p=sqrt(k/2)
    t=R('.246')
    shift=sqrt((5*R('.00182'))**2+R('.0004')*123*125*exp(-250*t)*(1-2*t)**(R(-127)/2))
    residual=R('.262')+R('.00245')*(sqrt(1+R('3.36944')/2)/2+R('.102'))
    L=R(0)
    M=R(0)
    m2=R(0)
    A=1-R('.00245')
    out=[(0,)+(R(0),)*11]
    for n in range(1,65):
        j=n-1
        L+=rate+sd*u[j]
        true=L+3*hit+R('1.5e-9')
        chi=u[n]**2+rho[n]**2
        kl=true-profile[n]
        tv=min((sqrt(chi)/2+hit).b,sqrt(kl/2).b)
        # Same rate weights in all prefixes, dynamic recursion.
        gate=R('2.2808')*(1-p-u[j]*p)-R('.3044')*(p+u[j])
        gate-=R('.001')+sqrt(1+u[j]**2+v2[j])*shift
        M=A*M+(gate-residual*rho[j])/1000
        m2=A*A*m2+1
        C=M-R('.000247')*sqrt(m2*v2[n])-12*hit
        C-=rho[n]*sqrt(4*exp(-18)/(6**3*sqrt(2*iv.pi)))
        assert C>0
        lam=R('.0047')*n
        z=lam*lam/2
        ref=iv.log(1+d*z+(d*d+2*d)*lam**4/24+exp(z)-1-z-z*z/2)
        tilt=lam*C-ref
        E2=d+u[n]*sqrt(d*d+2*d)+36*hit
        sign=C**2/(2*E2)
        assert sign>0 and tilt>0 and kl>tilt and kl>sign
        out.append((n,pay[n],rho[n],chi,profile[n],kl,tv,C,tilt,kl-tilt,sign,kl-sign))
    return out
def report(raw,sharp,improved=False):
    name='sharp' if sharp else 'old'
    if improved:name='even_'+name
    head='n,D_lo,rho_hi,stopped_chi2_hi,reverse_lo,true_KL_pi_hi,TV_pi_hi,C_lo,tilt_lo,true_KL_tilt_hi,JS_lo,even_KL_pi_hi'
    data=[head]
    for row in raw:
        terms=[str(row[0])]
        for i,x in enumerate(row[1:],1):
            lo=i in [1,4,7,8,10]
            k=floor(float(x.a)*1e9)-1 if lo else ceil(float(x.b)*1e9)+1
            if row[0]==0:k=0
            assert (x>=R(k)/10**9 if lo else x<=R(k)/10**9)
            terms.append('0.%09d'%k)
        data.append(','.join(terms))
        if row[0] in (1,16,32,48,64):print(data[-1])
    result='\n'.join(data)+'\n'
    file=base/(name+'.csv')
    if file.exists():assert file.read_text()==result
    else:file.write_bytes(result.encode())
if __name__=='__main__':
    mom=price(data(False),ratios(False),False)
    for use in (False,True):
        report(terminal(mom,use),use)
        if '--even' in sys.argv:
            from even import inverse
            report(terminal(mom,use,inverse(ratios(False))),use,True)
