"""Even density projection by forward-normalized scores on reverse innovations."""
if __package__:
    from .radial import *
else:
    from radial import *
def inverse(Z):
    assert hashlib.sha256((base/'inverse.py').read_bytes()).hexdigest() in (base/'inverse.md').read_text('utf-8-sig')
    table=list(csv.reader((base/'inverse.csv').read_text().splitlines()))
    assert len(table)==64 and [int(t[0]) for t in table]==list(range(64))
    avg=R(sum(int(t[1]) for t in table))/2**50
    fourth=(R('10.6')/R('.18'))**4/(120*118*116*114)
    w=R('1.72')
    assert 14*exp(-11)+exp(-10)<R('.000280')
    return (avg+w*sqrt(20*fourth/262144))/Z,w*fourth/Z

def joint(mom,inv,sharp=True,verbose=True,profile=None):
    whole,v2,hit=inputs(sharp)
    u=[R(0)]
    even=[R(0)]
    next_credit=R(0)
    since=R(0)
    mu,sigma,omega,D2,sd,D4,D6,D8=mom
    assert D2>0 and (D4*R('3e-19'))**R('.25')/sqrt(R('.0005'))<R('.002')
    ss,tt,oo=map(R,('.262','.145','.051'))
    h2=R('.0005')
    rad=[R(0)]
    d0=R('1.15')*2*R(105)**(R(1)/8)*R('1e-14')**(R(3)/8)
    dd=R('1.15')*2*(15*D6)**(R(1)/6)*R('1e-14')**(R(1)/3)
    b0,bd=inv[0],sqrt(D4*inv[1])
    c=sqrt(h2)
    nz=[R(0)]
    z=[R(0)]
    vec=[R(0)]
    for n in range(1,65):
        even.append(next_credit)
        u.append(sqrt(whole[n]**2-even[-1]))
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
        # Aggregate all future scores observed through n+1 without committing
        # those credits to the n-th projection.
        since+=max(R(0),c*nz[-1]-dd)**2
        next_credit+=h2*(max(R(0),c*G-d0*sum(w))**2/(b0*sum(x*x for x in w))+since/bd)
        if verbose and n in (1,16,32,48,52,56,60,64):
            print('step, even credit, odd credit, u, rho',n,float(even[-1].a),float((z[-1]+vec[-1]).a),float(u[-1].b),float(rad[-1].b))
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
            if n==48 and verbose:print('joint conditional KL credit',best)
    return [i+j for i,j in zip(z,vec)],rad,best[0],even,u

def results(sharp=True):
    Z=ratios(False)
    return joint(price(data(False),Z,False),inverse(Z),sharp,False)

if __name__=='__main__':
    Z=ratios(False)
    mom=price(data(False),Z,False)
    inv=inverse(Z)
    print('inverse moments',*inv)
    for k in (False,True):joint(mom,inv,k)
