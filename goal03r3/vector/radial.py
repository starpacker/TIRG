"""Joint zero and nonzero reverse innovations. Use static data via cert.py."""
if __package__:
    from .cert import *
else:
    from cert import *
def inputs(sharp):
    if sharp:
        with (base.parent/'clock/prefix.csv').open() as f:
            data=list(csv.reader(f))[1:]
        assert [int(row[0]) for row in data]==list(range(1,65))
        u=[R(0)]+[R(int(row[1]))/10**8 for row in data]
        mean,hit=R('.11046')/64,R('2.638e-9')
    else:
        u=[R(0)]+[R(x) for x in ('.061','.126','.198','.306') for _ in range(16)]
        mean,hit=R('.001771'),R('2.19e-10')
    v2=[x*x+1-exp(-2*j*mean) for j,x in enumerate(u)]
    return u,v2,hit

def dual(t,s,j,mom,u,v2,rad,hit):
    mu,sigma,omega,D2,sd,D4,D6,D8=mom
    # Clip the entire joint scalar score at 10 for hit replacement.
    r2=t**2+s**2*(D2+u[j]*sd)
    r6=t**6+3*t**4*s**2*D2+3*t**2*s**4*D4+s**6*D6
    r8=t**8+4*t**6*s**2*D2+6*t**4*s**4*D4+4*t**2*s**6*D6+s**8*D8
    # absolute correction for conditional signed Gaussian log mgf.
    herm=R('.84')*(t**3*sqrt(R('.008767'))+R('1.5')*s*s*(t*sqrt(D4)+s*sqrt(D6)))+2*sqrt(r8)
    clip=sqrt(v2[j]*15*r6*R(16)/729/10**4)
    return r2/2+rad[j]*herm+clip+80*hit

def project(mom,sharp=True,verbose=True,profile=None):
    u,v2,hit=inputs(sharp)
    mu,sigma,omega,D2,sd,D4,D6,D8=mom
    assert D2>0 and (D4*R('3e-19'))**R('.25')/sqrt(R('.0005'))<R('.002')
    ss,tt,oo=map(R,('.262','.145','.051'))
    h2=R('.0005')
    rad=[R(0)]
    nz=[R(0)]
    z=[R(0)]
    vec=[R(0)]
    for n in range(1,65):
        b=[R('.00245')*(n-j-R('.5')) for j in range(n)]
        temp=sqrt(v2[n]-z[-1]-vec[-1])
        G=sum((1-x)*R('2.2808')-(1+x)*R('.3044')*u[j]-R('.001') for j,x in enumerate(b))
        G-=2*ss*sum(rad)+(ss+tt+2*oo)*temp
        G-=sqrt(v2[n]*sum((2*tt+4*oo*x)**2 for x in b))
        assert G>0
        w=[1+x for x in b]
        z.append(h2*G**2/sum(x*x for x in w))
        temp=sqrt(v2[n]-z[-1]-vec[-1])
        lower=mu-sigma*sqrt(u[n-1]**2+rad[-1]**2)-omega*temp
        nz.append(max(lower,R(0)))
        vec.append(vec[-1]+h2*nz[-1]**2/D2)
        rad.append(sqrt(v2[n]-z[-1]-vec[-1]))
        if verbose and n in (1,16,32,48,52,56,60,64):
            print('step, nz, zero, vector, total credit, RMS',n,*[float(v.a) for v in (lower,z[-1],vec[-1],z[-1]+vec[-1])],float(rad[-1].b))
        if n==48 or profile is not None:
            # Individual optimized trial coefficients fixed by the common event.
            scale=sqrt(h2)*G/sum(x*x for x in w)
            record=[]
            for raw in (('0','.7','.8','.9','.95','1') if n==48 else ('.95',)):
                m=R(raw)
                val=scale*sqrt(h2)*G
                for j in range(1,n+1):
                    s=m*sqrt(h2)*nz[j]/(D2+sd*u[j])
                    t=scale*w[j-1]
                    val+=s*sqrt(h2)*nz[j]-dual(t,s,j,mom,u,v2,rad,hit)
                record.append((val.a,raw))
            if n==48:best=max(record)
            if profile is not None:profile.append(max(record)[0])
            if verbose:print('joint conditional KL credit',best)
    return [i+j for i,j in zip(z,vec)],rad,best[0]
def results(sharp=True):
    return project(price(data(False),ratios(False),False),sharp,False)

if __name__=='__main__':
    m=price(data(),ratios())
    for b in (False,True):
        print('new prefix',b)
        project(m,b)
