"""Adjacent wedge second moment by prefix orthogonality and conditional noise."""
from power import *
def mart():
    # M is the squared norm of one martingale increment. L bounds its
    # instantaneous squared norm per time before the endpoint.
    h0=C.gaussian()
    va=2*J(2*q[a]);vd=2*J(2*q[d])
    y=2*D+4*A+4*(vd+va)
    z=4*(D+vd)
    corr=2*root(((C-h0)**4).upper(),4)*(Ld*root((D*y*y).upper())+La*root((A*z*z).upper()))
    w=J(2*alpha)*g+J(2*beta)*C*H
    area=h/(2*beta)-(1-exp(2*beta*h)[1])/(2*beta)**2
    return w.upper()+corr*area,(g+C*H).upper()+corr*h
def drift_new():
    u=C*g
    v=moment((2,2,4))/24
    p=(exp(alpha*h)[1]-exp(beta*h)[0])*root((u.gaussian()+sig*root(u.var()+v))/2)
    r1=J(alpha)*root((g**2).upper(),4)*Lc
    r2=R(load('density_phase_variance/input.json')['scalar'])
    return p,r1,r2
def sensor():
    t=h*2
    inc=1-exp(alpha*t)[0];x=2*J(2*alpha,t)
    dc=root((inc**4*C**2+4*x*inc**2*C+2*x*x).upper(),4)+J(alpha,t)*Lc
    plain=root((V**2).upper())*dc**2
    gp=2*J(beta,t)*(beta*g.upper()+root(g.upper())*R(load('density_phase_variance/input.json')['G2']))
    return dict(near=(s[c]*g+mixed(V,C)).upper(),middle=(s[c]*gp+plain)/2,both=s[c]*V.upper())
def calculate(links):
    assert tuple(sorted(set(links)))==links and set(links)<=set(range(4))
    N=len(links)
    m,L=mart();p,r1,r2=drift_new()
    def seen(rate):
        low=(1-exp(rate*h)[1])/rate
        return min(m,L*(h-low)/(rate*low))
    cross=sum(root(j*m)*p+root(j*m+seen(alpha))*r1+root(j*m+seen(beta))*r2
              for j in range(N))
    drift=(p+r1+r2)**2
    m2=m/N+2*cross/N**2+drift
    n=sensor()
    middle=sum(i+1 in links for i in links)
    n2=((N-middle)*n['near']+middle*n['middle']+N*n['both'])/N**2
    return dict(martingale=out(m),inst=out(L),endpoint=out(p),D_c=out(r1),G=out(r2),
        cross=out(2*cross/N**2),drift=out(drift),latent=out(m2),
        sensor={k:out(y)for k,y in n.items()},conditional_noise=out(n2),
        M2=out(m2+n2),sum_M2=out((m2+n2)*N**2))
def run():
    return {k:calculate(v)for k,v in dict(all=(0,1,2,3),inside=(1,2),outside=(0,3)).items()}
if __name__=='__main__':
    z=run()
    print(json.dumps(z,indent=1))
    f=here/'checked.json'
    if '--write'in sys.argv:
        with f.open('x',encoding='ascii')as fp:json.dump(z,fp,indent=2);fp.write('\n')
    else:assert z==json.loads(f.read_bytes())
