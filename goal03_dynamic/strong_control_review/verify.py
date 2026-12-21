"""Independent visible-flow, rate-gap and short-time checks. No simulations."""
from pathlib import Path
from runpy import run_path
from fractions import Fraction as F
from collections import Counter
from math import prod, factorial, comb, ceil
import json
assert __debug__
here=Path(__file__).resolve().parent
base=here.parent
# Only the Fourier geometry, displacement moments and rational arithmetic
# from the previous independent flow audit. No strong_control code imports.
ctx=run_path(str(base/'feedback_review/verify.py'))
def get(*names):return (ctx[k] for k in names)
K,S,o,q,idx,neg,pairs,U=get('K','S','o','q','idx','neg','pairs','U')
read,up,fmt,moments=get('read','up','fmt','moments')
old=read('strong_control/checked')
tau=F(read('force_cv/checked')['norm_upper'])
cap=F(read('channel/rescale')['full']['upper'])
vis=read('vis_flow/visible')
obs=F(vis['visible']['upper'])
eta=F(read('vis_flow/limits')['visible']['separate'])
def kernel(a,b,O):
    return U[a,b] if (a,b) in O else F()
def projected(key):
    modes=[(1,0,0),(1,1,0),{'A':(1,2,0),'B':(-2,-1,0)}[key]]
    O={idx[v] for v in modes}
    O.update([neg[i] for i in O])
    assert O=={idx[tuple(x)] for x in read('sensor_row/price')[key]['visible']}
    allowed={(i,j) for k in O for i,j in pairs[k]}
    def u(a,b):return kernel(a,b,allowed)
    # Symmetrize over three pairings of each unordered quadruplet.
    words={tuple(sorted((i,j,r,s))) for k in O for i,j in pairs[k]
           if i<=j for r,s in pairs[neg[k]] if r<=s}
    sq=F()
    for i,j,r,s in words:
        a=(u(i,j)*u(r,s)+u(i,r)*u(j,s)+u(i,s)*u(j,r))/3
        mult=24//prod(factorial(x) for x in Counter((i,j,r,s)).values())
        sq+=24*mult*a*a/(q[i]*q[j]*q[r]*q[s])
    second=[sum(4*u(i,j)**2/q[j] for j in S)/q[i] for i in S]
    gauss=up((sum(second)/2)**2+2*sum(v*v for v in second)+sq,4)
    z=F('.02')
    row,col=Counter(),Counter()
    for k in O:
        for i,j in pairs[k]:
            di=z+(up(K[i],3)-F(1,10**29) if i!=o else 0)
            assert 0<di and (di-z)**3<=K[i]
            a=4*u(i,j)**2/(q[j]*di)
            row[k]+=a
            col[i]+=a
    A,B=max(row.values()),max(col.values())
    def directional(p):
        m,g=moments(p)
        vals=[m[0]]
        for j in range(1,p//2+1):
            v=min(m[j],g[j-1]/9)
            vals.append(up(v**(3-j)*g[j-1]**j,3))
        return up(sum(comb(p//2,j)*a*z**(p//2-j) for j,a in enumerate(vals)),p)
    w4,w6=map(directional,(4,6))
    choices=[]
    for h in [12,16,18,24,30,36,42,48,54,60,72,84,96]:
        gp=prod((A+2*j*B)*F(6+2*j,1+2*j) for j in range(h//2))
        choices.append((up(gp*w4**(h-12)*w6**12,h),h))
    linear,h=min(choices)
    a,b=moments(8)
    mixed=min([a[0]/16,min(a[1],b[0]/9)*F(4,27),min(a[2],b[1]/9)])
    nonzero=sum(max(up(u(i,j)**8/(K[i]*K[j]),4) for i,j in pairs[k]
                    if o not in (i,j)) for k in O)
    quad=up(nonzero**2*min(b[-1],b[0]),4)+2*max(abs(u(o,k)) for k in O)*up(mixed,4)
    ref=read('strong_control/moments')[key]
    for a,b in zip([gauss,linear,quad,gauss+linear+quad],ref['diag']+[ref['upper']],strict=True):
        assert a<=F(b)<a+F('2e-12'),(key,float(a),b)
    return dict(words=len(words),gauss=fmt(gauss),row=fmt(A),column=fmt(B),h=h,
                linear=fmt(linear),quad=fmt(quad),total=fmt(gauss+linear+quad))

def rates(key):
    rates=read('joint/control_kl')[key]['rates']
    return [F(rates[k]) for k in ('linear','quadratic','cubic')]
def u4(key):return F(read('strong_control/moments')[key]['upper'])
def static(row):
    d=row['test']
    h=F('.824')
    V=sum(1/x for x in q)
    e0=sum(F(k)/v for k,v in zip(K,q))/50-h*(1+V/2)-h**3/6
    e1=F('1.974')-(V+h*h)/2
    orbit=lambda v:tuple(sorted(map(abs,v)))
    am={orbit(x['mode']):F(x['value']) for x in d['a']}
    a=[am[orbit(v)] for v in ctx['ball']]
    b=F(d['b'])
    tr=sum(a[i]/q[i] for i in S)
    c=[F() for i in S]
    for k in S:
        w=F(row['weights'][str(K[k])])
        for i,j in pairs[k]:c[i]+=4*w*U[i,j]**2/q[j]
    loc=[b*(e1-q[o])+2*e0*a[o]-2*h*tr]
    loc.extend(c[i]+b*(F(K[i],50)-h/2)+2*a[i]*(e1-q[i])-tr for i in S)
    assert max(map(abs,loc))<=F(d['residual12'])<F('1e-12')
    constant=sum(c[i]/(2*q[i]) for i in S)+b*e0+2*e1*tr
    assert constant<=F(d['gamma_corrected'])<constant+F('1e-20')
    # Independently reconstruct the tangent at the supplied positive base.
    z=F(row['upper_calc']['z'])
    slope=offset=F()
    assert z>0
    for label,(value,eps) in row['adjusted'].items():
        m={'-2':8,'-4':0,'2':4,'3':3,'n3j2':4,'n3j3':4}[label]
        ref=F('.086788')+F(eps)*F('.247')**2
        base=z**8*ref-F(eps)*F('.247')**2
        k=F(value)*z**m*m/(8*ref*z**8)
        slope+=k
        offset+=F(value)*z**m-k*base
    diag=row['mixed']
    t=F('.095')/slope
    center=F(diag['R1_center'][1])+F(diag['delta_N2_correction'])
    bound=constant+offset+F(diag['intercept'])/(2*t)+F(diag['quadratic'])*t*10**12/2+center*10**6
    assert bound<=F(row['upper'])<bound+F('1e-20')
    return str(row['upper'])
def checks(key,relative):
    # Direct scalar completion check by polynomial coefficients.
    row=read('strong_control/'+('gap' if relative else 'weighted'))
    lam,young,a=[F(row[k]) for k in ('damping','young','gradient')]
    assert 2396-3125*a>0 and (2396-3125*a)**2>6*324**2
    y=F('.014' if key=='A' else '.021') if relative else F(row['y'])
    c=1/y if relative else F(2)
    assert y>0 and c>1
    # Phi + energy split into A0 alpha² + 2d(G+A1 alpha) − A2 d².
    A0=y*(c*y-2)
    A1=lam*(2-c*y)
    R=F(row['certificate']['upper'])
    M4=min(F(read('sensor_row/'+p)[key]['price']['4']['upper']) for p in ['price','improve'])
    linear=F()
    for k in set(K):
        p=1+a*k
        A2=(p+lam)*2*lam/y-c*lam**2
        assert A1>=0 and A2>0
        # Square completion and ordinary 2 alpha G <= t alpha² + G²/t.
        visfrac=F(2,K.count(k)) if k in (9,18,45) else F()
        w=(1-visfrac)*(A0+A1*(A1+young)/A2)
        g=(1+A1/young)/A2
        linear=max(linear,g*(u4(key)*M4)**2)
        paid=F(row['certificate']['weights'][str(k)])
        assert paid*y==w if relative else paid==1+w
    g=y/(1+lam)
    a,b,d=rates(key)
    rem=b*g*g+d*g**3
    other=2*up(obs,2)*rem+c*(a*g+rem)**2
    if relative:
        lower=-(y*R+linear+other+tau**2/(c-1))
        saved=old['gap_from_actual'][key]
        assert lower>=F(saved['decrease_lower'])>0
        assert 1-lower/cap<=F(saved['fraction_upper'])
        return dict(decrease_down=fmt(lower-F('1e-18')),fraction_up=fmt(1-lower/cap))
    bound=R+linear+other
    assert c==2 and bound<=F(old['per_time'][key]['upper'])
    return dict(rate=fmt(bound))

def main(y,r,visible=False):
    # Interpolate every admissible pair of knots, take the tightest valid cap.
    caps={F(k):F(row['upper']) for k,row in vis['cross'].items()}
    cr=min(((b-r)*u+(r-a)*v)/(b-a) for a,u in caps.items() for b,v in caps.items()
           if a<=r<=b and a<b)
    a=(F(1,3) if visible else 2*y-1)-2*y*r
    b=2*y*up(cr+r*r*cap,2)
    opts=[0,tau]
    if a<0 and 0<-b/(2*a)<tau:opts.append(-b/(2*a))
    return (1-y)**2*cap+y*(2-y)*obs+max(x*(a*x+b) for x in opts)

def mul(x,y):
    z=[F()]*(len(x)+len(y)-1)
    for i,a in enumerate(x):
        for j,b in enumerate(y):z[i+j]+=a*b
    return z
def cut(x):return F(ceil(x*10**28),10**28)
def finite(key):
    A,B,C=rates(key)
    data=read('strong_control/params')[key]
    h=F('.016')/len(data['counts'])
    assert min(main(F(1),F(t,100),True) for t in range(34))<=eta
    u=base=cost=F()
    for i in data['counts']:
        y=F(i,data['den'])
        assert u<y<=1
        base+=cut(main(y,F('.15'))*h)
        # g(t) <= u+(y-u)(s-s²/2+s³/6), s=h*x. Exact integral on x in [0,1].
        p=[u,(y-u)*h,-(y-u)*h*h/2,(y-u)*h**3/6]
        z=[F()]*10
        for term,v in zip((p,mul(p,p),mul(mul(p,p),p)),(A,B,C)):
            for j,b in enumerate(term):z[j]+=v*b
        a=up(eta,2)
        sq=mul([2*a+z[0]]+z[1:],z)
        cost+=cut(h*sum(c/(j+1) for j,c in enumerate(sq)))
        u=cut(sum(p))
    saved=old['five'][key]
    assert base<=F(saved['main']) and cost<=F(saved['visible_remainder'])
    assert base+cost<=F(saved['upper'])
    return dict(main=fmt(base),remainder=fmt(cost),upper=fmt(base+cost))
if __name__=='__main__':
    result={k:dict(visible4=projected(k),absolute=checks(k,False),actual=checks(k,True),
                   short=finite(k)) for k in 'AB'}
    result['static']={k:static(read('strong_control/'+k)['certificate']) for k in ('gap','weighted')}
    print(json.dumps(result,indent=2))
