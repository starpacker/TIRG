"""Untruncated continuous shifted path. Arbitrary horizon and original five frames."""
from pathlib import Path
from fractions import Fraction as F
from math import ceil,exp
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'vis_flow'))
import limits as l
assert __debug__
def read(name):return l.load(name+'.json')
def upper(x,d=10**23):return F(ceil(x*d),d)
def txt(x):return l.show(x)

moment=read('strong_control/moments')
weight=read('strong_control/weighted')
old=read('joint/control_kl')
J=F('.016')
eta=l.visible()
def prices(s):
    row=old[s]['rates']
    return tuple(F(row[k]) for k in ('linear','quadratic','cubic'))

def uniform(s):
    lam,y,t,a=map(F,(weight[k] for k in ('damping','y','young','gradient')))
    assert lam>0 and 0<y<1 and t>0
    b=lam*(1-y)
    for k,w in weight['certificate']['weights'].items():
        q=1+a*int(k)
        f={9:F(1,3),18:F(1,6),45:F(1,12)}.get(int(k),0)
        assert F(w)==1+y*(1-y)*(1-f)*(t-2*q)/(q+b)
    R=F(weight['certificate']['upper'])
    z=F(moment[s]['upper'])
    m4=min(F(read('sensor_row/'+key)[s]['price']['4']['upper']) for key in ['price','improve'])
    lin=(y*(1-y)/t+y/(2*lam))*(z*m4)**2/(1+b)
    A,B,C=prices(s)
    g=y/(lam+1)
    rem=(B+C*g)*g*g
    quad=2*l.up(l.hi)*rem+2*(A*g+rem)**2
    rate=R+lin+quad
    assert rate<l.V
    return dict(M4=txt(m4),OU4=txt(z),static=txt(R),linear=txt(lin),other=txt(quad),
                upper=txt(rate),improvement=str(int((l.V-rate)*10**12))+'e-12')

def relative(s):
    row=read('strong_control/gap')
    lam,t,a=map(F,(row[k] for k in ('damping','young','gradient')))
    assert lam>0 and t>0 and a==F('.5127')
    y=F('.014') if s=='A' else F('.021')
    for k,w in row['certificate']['weights'].items():
        q=1+a*int(k)
        f={9:F(1,3),18:F(1,6),45:F(1,12)}.get(int(k),0)
        assert F(w)==(1-f)*(t-2*q)/(2*q+lam)
    static=y*F(row['certificate']['upper'])
    z=F(moment[s]['upper'])
    m4=min(F(read('sensor_row/'+key)[s]['price']['4']['upper']) for key in ['price','improve'])
    lin=y*(1/t+1/lam)*(z*m4)**2/(2+lam)
    A,B,C=prices(s)
    g=y/(lam+1)
    rem=(B+C*g)*g*g
    quad=2*l.up(l.hi)*rem+(A*g+rem)**2/y
    score=l.tau**2*y/(1-y)
    diff=static+lin+quad+score
    assert diff<0
    return dict(y=str(y),static_minus_lower=str(-ceil(static*10**15))+'e-15',linear=txt(lin),other=txt(quad),score=txt(score),
                decrease_lower=str(-ceil(diff*10**15))+'e-15',fraction_upper=txt(1+diff/l.V))

rho=F(3,20)
def main(y):
    return (1-y)**2*l.V+y*(2-y)*l.hi+l.parab(2*y*(1-rho)-1,2*y*l.cross(rho))

def suggest(s,n=128):
    a,b,c=map(float,prices(s))
    h=float(J/n)
    tr=exp(-h/2)
    x=[.8]*n
    slope=float(2*(1-rho)*l.tau**2+2*l.tau*l.cross(rho))
    for _ in range(25):
        g=0.
        du=[]
        for y in x:
            u=tr*g+(1-tr)*y
            z=u*(a+u*(b+c*u))
            du.append(2*(float(eta)**.5+z)*(a+u*(2*b+3*c*u)))
            g=tr*u+(1-tr)*y
        grad=0.
        for j in reversed(range(n)):
            gy=(1-tr*tr)*grad+(1-tr)*du[j]
            target=1-(slope+gy)/float(2*(l.V-l.hi))
            x[j]=.5*(x[j]+max(.6,min(1.,target)))
            grad=tr*tr*grad+tr*du[j]
    return dict(den=100000,counts=[round(y*100000) for y in x])

def finite(s,params):
    A,B,C=prices(s)
    p=[0,A,B,C]
    poly=[0]*7
    for i in range(1,4):
        poly[i]+=2*l.up(eta)*p[i]
        for j in range(1,4):poly[i+j]+=p[i]*p[j]
    n=len(params['counts'])
    h=J/n
    u=total=base=F()
    for count in params['counts']:
        y=F(count,params['den'])
        assert 0<=y<=1
        w=u+max(F(),y-u)*h
        z=sum(poly[j]*sum(u**i*w**(j-i) for i in range(j+1))/(j+1) for j in range(1,7))
        total+=upper(z)
        base+=upper(main(y))
        u=upper((1-h+h*h/2)*u+(h-h*h/2+h**3/6)*y)
    value=(base+total)*h
    prev=F(old[s]['chord']['upper'])
    assert value<prev
    return dict(n=n,prior=txt(prev),main=txt(base*h),visible_remainder=txt(total*h),upper=txt(value))

def run():
    params=read('strong_control/params')
    return dict(Vmax=txt(l.V),visible2=txt(eta),per_time={s:uniform(s) for s in 'AB'},
                gap_from_actual={s:relative(s) for s in 'AB'},
                five={s:finite(s,params[s]) for s in 'AB'})
if __name__=='__main__':
    print(json.dumps({s:suggest(s) for s in 'AB'} if '--propose' in sys.argv else run(),indent=1))
