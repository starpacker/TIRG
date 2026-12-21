"""Independent continuous-time kernels and endpoint assembly. No project imports."""
from fractions import Fraction as R
from pathlib import Path
from collections import defaultdict
import json,sys
from mpmath import mp
mp.dps=65
n=mp.mpf
base=Path(__file__).resolve().parent
def read(name):
    return json.loads((base.parent/('density_'+name+'.json')).read_bytes())
def out(x):
    return mp.nstr(x,23)
h=n('.004')
a=n('2.974')+45
b=3*n('2.974')+9+18*2
sigma=n(read('mark_center/mass_checked')['sigma'])
K=(mp.exp(-a*h)-mp.exp(-b*h))/(b-a)
def J(r,t=h):return -mp.expm1(-r*t)/r if r else t
def power(t):
    # H(T)=sum c_i exp(-r_i T), H the integral of K
    z=[(0,1/(a*b)),(a,-1/(a*(b-a))),(b,1/(b*(b-a)))]
    return mp.sqrt(sum(c*d*J(i+j,t) for i,c in z for j,d in z)/2)
def mass(t):
    return ((t-J(a,t))/a-(t-J(b,t))/b)/(b-a)
def delay(t):
    return ((t**2/2-(t-J(a,t))/a)/a-(t**2/2-(t-J(b,t))/b)/b)/(b-a)
def radial():
    # W=Gamma(2)^2 r(u), u uniform. Exact integral after each angular bin majorant.
    G=n(1)/6/(n('2.974')+18)**2
    H=n(1)/3/(n('2.974')+18)/(n('2.974')+9)
    def rho(t):return G*t*t+H*t*(1-t)
    c=H/(2*(H-G))
    bins=[rho(sorted([c,n(i)/24,n(i+1)/24])[1]) for i in range(24)]
    for l in range(20,70):
        x=rho(c)*(n(l)/4)**2
        def moment(p):
            # Bin average of (v z^2-x)_+^p z exp(-z) dz, exact threshold sqrt(x/v)
            return sum(sum(mp.binomial(p,j)*v**j*(-x)**(p-j)*mp.gammainc(2*j+2,mp.sqrt(x/v),mp.inf)
                          for j in range(p+1))for v in bins)/len(bins)
        yield x,mp.sqrt(moment(2)+sigma*mp.sqrt(moment(4)))
def motion():
    t=read('lag_motion/first')
    m=t['motion']
    center=read('lag_motion/center')
    rem=n(m['ball'])
    p=defaultdict(lambda:n(0))
    costs=list(radial())
    rows=read('phase_force/checked')['rows']
    for i,row in enumerate(reversed(rows)):
        l=i*h/len(rows)
        r=l+h/len(rows)
        F,G,F4=(n(row[tag])for tag in ('F','G','F4'))
        j=mass(r)-mass(l)
        e=delay(r)-delay(l)
        u=sum(power(l+(r-l)*k/16) for k in range(1,17))*(r-l)/16
        p['correction']+=2*(n(center['G'])*F+n(center['F'])*G)*j
        p['hodge']+=2*rem*mp.sqrt(G**2/24+min(x*F**2+y*F4**2 for x,y in costs))*j
        for tag,Y,Y4 in [('F',G,n(m['B4'])),('G',F,F4)]:
            d={int(k):n(w)for k,w in m['gradients'][tag].items()}
            p['diffusion_'+tag]+=d[2]*Y*u
            p['transport_'+tag]+=e*Y*((n(m['U4'])+n(m['P4']))*d[4]+rem*
                min(d[k]*(Y4/Y)**(n(4)/k) for k in d if k>=4))
    scale=10**6/(2*K)
    for key in p:
        p[key]*=scale
        assert n(m['columns'][key])-p[key]>=-n('1e-19')
    q=read('lag_motion/sweep')
    old={int(k):n(x) for k,x in t['contact']['by'].items()}
    for i in [7,8]:
        old[i]=n(sum(s for _,_,s in q[str(i)]))/10**30
    w=mass(h)*scale
    off=w*sigma*mp.sqrt(sum(old.values()))
    assert n(t['contact_weight'][0])<=w<=n(t['contact_weight'][1])
    z=read('lag_motion/combined')
    assert abs(off-n(z['contact_price']))<n('1e-19')
    for i,sign in enumerate([-1,1]):
        val=w*n(t['contact']['mean'][i])+sign*(off+n(m['price']))
        assert abs(val-n(z[['lower','upper'][i]]))<n('1e-19')
    return dict(mass_factor=out(w),contact_price=out(off),moment_check={k:out(v)for k,v in p.items()})
def variance():
    x=read('lag_variance/checked')
    y=read('lag_variance/sharper')
    r=read('phase_variance/checked')['all']
    p,F,G=(n(r[k]) for k in ('endpoint','D_c','G'))
    M=n(x['weighted'])+n(x['power_motion'])
    lam=2*(b-a)
    def w(rate):
        return mp.quad(lambda s:mp.exp(lam*s)*J(rate,h-s),[0,h])/(J(-lam)*J(rate))
    wa,wb=w(a),w(b)
    cross=(p+F+G)*n(x['backward'])+n(x['reverse_A'])
    intra=2*mp.sqrt(M)*(F*mp.sqrt(wa)+G*mp.sqrt(wb))
    sensor=sum(n(x['sensor'][key])*k for k,key in zip((1,3,4),('near','middle','both')))/16
    off=(M+intra+(p+F+G)**2+3*cross)/4+sensor
    for val,t in [(wa,y['w1']),(wb,y['w2']),(M,x['martingale']),(cross,x['cross']),
                  (intra,y['intra']),(sensor,x['conditional_noise']),(off,y['M2'])]:
        assert abs(val-n(t))<n('4e-21')
    return dict(omega=[out(wa),out(wb)],cross=out(cross),noise=out(sensor),M2=out(off))
def endpoint():
    x=read('lag_sparse/checked')
    y=read('lag_motion/combined')
    s=read('phase_lag/checked')
    z=read('lag_variance/sharper')
    klo,khi=map(R,read('phase_time/checked')['c']['K'])
    assert n(klo.numerator)/klo.denominator<=K<=n(khi.numerator)/khi.denominator
    L=[]
    for i,sign in enumerate([-1,1]):
        p=x['projection'][str(sign)]
        action=R(x['static'][i])
        raw=R(s['center'][i])+sign*(R(p['charge'])+R(x['short']))
        assert abs(action-raw)<R(2,10**20)
        u=action+R(y[['lower','upper'][i]])
        L.append(2*[klo,khi][i]*u/10**6)
    assert 0<L[0]<L[1]
    kl=2*L[0]**2/R(z['M2'])
    def roundout(x,hi=False):
        i=(x*10**24).__ceil__() if hi else (x*10**24).__floor__()
        return f'0.{i:024d}'
    return dict(K=out(K),mean=[roundout(L[0]),roundout(L[1],True)],
                KL_floor=roundout(kl),KL_exact_from_displayed=str(kl))
if __name__=='__main__':
    assert __debug__
    data=dict(transfer=motion(),variance=variance(),endpoint=endpoint())
    v=json.dumps(data,indent=1)
    print(v)
    path=base/'assemble.json'
    if '--store' in sys.argv:
        with path.open('x')as f:f.write(v+'\n')
    else:assert json.loads(path.read_bytes())==data
