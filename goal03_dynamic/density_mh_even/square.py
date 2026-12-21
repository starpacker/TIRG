"""Alternative scalar-square trial with a common symmetric times antisymmetric factor."""
from analytic import coefficients
import clock as c
from clock import F,comb,fac,rootup as up,fmt,json,here,sys,ceil,unit
def layer(g,moment):
    v=prior=F()
    cs={}
    for (l,h),(t,_)in zip(g,g[1:]):
        opt=[]
        for k in (1,2):
            m=moment(k,t)
            y=up(m/h,k)
            slope=max(prior,F(k-1,k)*y)
            opt.append((m/(k*y**(k-1))+slope*h,slope))
        cost,prior=min(opt)
        cs[l]=v
        v+=F(ceil((t-l)*cost*unit),unit)
    cs[c.T]=v
    return {s:v-u for s,u in cs.items()}
def evaluate(M,Z,cubic):
    # T4 odd polynomials delta_o=w_o-phi. The optional cubic correction removes the quartic endpoint.
    z=F('.03138')
    l0=1-z/2
    l1=1-F('.03137')/2
    dl=F('.0079')
    assert l0>F(1,4) and l0<(l0+dl)**2
    d3=F(1,8) if cubic else F(1,6)
    # Coefficients in delta_o have opposite signs.
    od=lambda k:dl**k*M[k]+d3**k*M[3*k]
    # Passive pi. |d|<= .0063+.00436 ||X||². Bare Gaussian dominates the radial norm.
    d2=F('.001375')
    tau=F('4.168')
    d4=F('.0063')+F('.00436')*tau*up(up(F(105),2),2)
    # u moment lower M2^low, and constant e-1 = -(z/2-z²/8)+d+u²(1/2-z/4)+u⁴/24.
    z0=F('.03137')/2-z*z/8
    rho=z/2
    dpos=lambda k:sum(comb(k,j)*(l1/2)**(k-j)*M[2*k+2*j]/24**j for j in range(k+1))
    E2=(d2+up(rho**2+dpos(2)-z0*l0*F('.026732'),2))**2
    E4=(d4+up(up(rho**4+dpos(4),2),2))**4
    O2,O4=od(2),od(4)
    rem=d2+(up(M[12],2)/(1152*l0)if cubic else up(M[8],2)/24)
    def deriv(k,t):
        if k==1:return O2+E2*t
        return O4+6*t*up(O4*E4,2)+3*t*t*E4
    g=c.weighted_grid()
    ext=layer(g,deriv)
    high=layer(g,lambda k,t:c.horner(c.moment(2,2*k),t))
    T=c.T
    r=up(c.lam,2)*c.old
    def calculate(t):
        a,b=c.direct(t,2)
        e2,o2=Z[2]
        v=e2*a+o2*b+O2*t+E2*t*t/2
        early=up(2*((a*up(e2,2)+t*t/2*up(E2,2))/T)**2+
                 (b*up(o2,2)+t*up(O2,2))**2/T,2)
        late=up(high[t],2)+up(ext[t],2)
        total=v+late*late+2*r*(early+late)
        return up(c.old**2+total/c.lam,2),t
    bill,t=min(calculate(t)for t in ext if t>=F('.04'))
    joint=bill+rem/up(F(2),2)*F('1.000000000000001')
    assert (joint-bill)**2*2>=rem**2
    goal=F('.002343757453728')
    x=F('.094')
    exp=sum(x**i/fac(i)for i in range(12))+2*x**12/fac(12)
    budget=up((goal-F('.00004552300'))/(2*exp),2)-F(1,unit)-joint
    assert 2*exp*(budget+joint)**2+F('.00004552300')<goal
    # Optional removal of the variation of the clock at the endpoints.
    Dvar=4096*F('2.413e-7')
    # (Gamma-Gamma^R)/4=(D_capped(X)-D_capped(X'))/128.
    delta=up(2*Dvar,2)/128
    return dict(E2=fmt(E2),E4=fmt(E4),O2=fmt(O2),O4=fmt(O4),cut=fmt(t),
                correction=fmt(up(ext[0],2)),before_endpoint=fmt(bill),
                endpoint=fmt(joint-bill),joint=fmt(joint),remaining=fmt(budget,False),
                clock_delta=fmt(delta),product_only=fmt(budget-delta,False))
def run():
    M,z=coefficients()
    for _ in range(16):
        for j in range(4,18,2):M[j]=min(M[j],up(M[j-2]*M[j+2],2))
    c.upper=z
    c.moment.cache_clear()
    return dict(simple=evaluate(M,z,False),cubic=evaluate(M,z,True))
if __name__=='__main__':
    assert __debug__
    data=run()
    print(json.dumps(data,indent=1))
    dest=here/'square.json'
    if '--store'in sys.argv:
        with dest.open('x')as fp:json.dump(data,fp,indent=1);fp.write('\n')
    else:assert data==json.loads(dest.read_bytes())
