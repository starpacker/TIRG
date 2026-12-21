"""Independent rational check of B support-plane prices, without importing solvers.
Read only existing JSON certificates. No simulation. Python 3.10+.
"""
from fractions import Fraction as Q
from itertools import combinations
from functools import cache
from math import comb, factorial, prod, ceil
from pathlib import Path
import json
assert __debug__
home=Path(__file__).resolve().parent.parent

def data(name):
    return json.loads((home/(name+'.json')).read_bytes())

def plane(name):
    return data('b_support/'+name)

# All positive elementary factors are enclosed upwards on the 10^-46 grid.
SCALE=10**46
def up(a):
    return Q(ceil(a*SCALE),SCALE)

def root(a,m):
    x=ceil(a*SCALE**m)
    assert x>0
    y=1<<((x.bit_length()+m-1)//m)
    while True:
        z=((m-1)*y+x//y**(m-1))//m
        if z>=y:break
        y=z
    assert y**m<=x<(y+1)**m
    return Q(y+(y**m<x),SCALE)

def show(a):
    j=a*10**23//1
    assert j>=0
    return f'{j//10**23}.{j%10**23:023d}'

def signs():
    import sympy as s
    A,B,X,a,b,x,u,v,k,K=s.symbols('A B X a b x u v k K')
    ordered=k*((B-2*v)*X*a-(A-2*u)*b*x)+K*((A-2*u)*X*b-(B-2*v)*a*x)
    dd=(K-k)*(A*X*b-B*a*x)
    dx=k*(X-x)*(A*b+B*a)
    flow=2*(u*b*(k*x-K*X)+v*a*(K*x-k*X))
    assert s.expand(ordered-dd-dx-flow)==0
    y,z,q=s.symbols('y z q')
    r=(y*y+z*z)/2
    for p in range(2,5):
        f=r**p
        act=s.diff(f,y,2)+s.diff(f,z,2)+(u-y*q)*s.diff(f,y)+(v-z*q)*s.diff(f,z)
        expected=2*p*r**(p-1)*(p-q*r+(y*u+z*v)/2)
        assert s.expand(act-expected)==0
    assert lag(Q(1,8))>Q(64,153)

def angle_polynomial():
    # Prove (.388*atanh(x)/x - x^6) >= 0 on [0,1], with y=x*x.
    n=47
    p=[Q(97,250*(2*k+1))-int(k==3) for k in range(n+1)]
    b=[sum(Q(comb(i,k),comb(n,k))*p[k] for k in range(i+1)) for i in range(n+1)]
    def descend(b,d):
        if min(b)>0:
            return min(b)
        assert d>0
        a,z=[b[0]],[b[-1]]
        while len(b)>1:
            b=[(x+y)/2 for x,y in zip(b,b[1:])]
            a.append(b[0]);z.append(b[-1])
        return min(descend(a,d-1),descend(z[::-1],d-1))
    result=descend(b,4)
    assert result>Q('0.0004204')
    return result

def pi_floor():
    def a(q,n):
        return sum(Q((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(n))
    return 16*a(5,38)-4*a(239,13)

def sinhc(x):
    # Upper through degree 20 plus a geometric bound from degree 22.
    assert 0<x<1
    return up(sum(x**(2*k)/factorial(2*k+1) for k in range(11))+
              x**22/factorial(23)/(1-x*x/(24*25)))

I=range(3)
q=[12,21,48]
n=[6,12,24]
h=Q(1,250)
tau=Q(data('local_residual/paired')['norm_upper'])
H=Q(data('channel/rescale')['full']['upper'])
S=[Q(data('vis_flow/visible')['shell'][str(u-3)]['upper']) for u in q]
P=plane('modes')
p2,p12=[[Q(z) for z in P['powers'][k]] for k in ('2','12')]
p8=[Q(z)**8 for z in P['upper8']]
coeff=list(map(Q,'.00105006 .00125120 .00355730 .010521 .079245 .155744'.split()))
N=data('paired_caps/narrow')
def v(i,p):
    return root(Q(N['flow'][str(p)])/(n[i]*(1+Q(N['cn'])*(q[i]-3))*2**(p//2-1)),p)
post=root(h*H*Q(97,500),8)

# r is a rational exponent of s in the lag-weight integral.
def lag(r):
    a=sum(q)*h/2
    exp1=up(sum(a**i/factorial(i) for i in range(1,23))+a**23/factorial(23)/(1-a/24))
    return 1/((r+1)*(r+2))+exp1/((r+2)*(r+3))

@cache
def terms(new):
    x=sum(q)*h/2
    e=up(sum(x**i/factorial(i) for i in range(1,23))+x**23/factorial(23)/(1-x/24))
    r=list(map(Q,'.115 .195 .92'.split()))
    sh=[sinhc(h*abs(sum(q)-2*u)/2) for u in q]
    def jump(k,p):
        return root(factorial(p//2)*(2*h)**(p//2),p)*lag(Q(1,2))+v(k,p)*h*lag(Q(1))
    out=[]
    # K=9,18,45 each receives Z=E|D|^(8/3), Y=E|X|^8, C=n E|v|^2.
    for i,j in combinations(I,2):
        k=3-i-j
        d=r[j]-r[i]
        b=d*(e/6+(1-1/sh[j])/2)+r[i]*(1+e)*(1-1/sh[i])/2
        dd=(r[j]-r[i]/sh[i])*post*lag(Q(1,8)) if new else d/pi_floor()+b
        if new=='motion':
            record=data('b_posterior/checked')
            assert Q(record['duration'])==h
            exact=Q(record['DD'][f'{i}{j}'])
            assert 0<exact<dd
            dd=exact
        out.extend([(dd,[(i,Q(3,8)),(j,Q(3,8)),(k+3,Q(1,8))]),
                    (r[i]*jump(k,4),[(i,Q(3,8)),(j,Q(3,8))])])
        for a,z in ((i,j),(j,i)):
            out.append(((d/2+b)*root(Q(1,n[a]),2),
                        [(z,Q(3,8)),(a+6,Q(1,2)),(k+3,Q(1,8))]))
            out.append((r[i]*jump(k,6)*root(v(a,4),6)*root(Q(1,n[a]**5),12),
                        [(z,Q(3,8)),(a+6,Q(5,12))]))
    assert len(out)==18
    return [(up(2*h*m),p) for m,p in out]

def tangent(t,p):
    # Apply AM-GM to repeated exponents in units of 1/24.
    assert min(t)>0
    count=[int(24*z) for _,z in p]
    assert sum(count)<=24 and all(24*z==k for (_,z),k in zip(p,count))
    u=root(prod(t[i]**k for (i,_),k in zip(p,count)),24)
    return [(i,u*z/t[i]) for i,z in p]+[(-1,u*(1-sum(z for i,z in p)))]

def recursion(t,i):
    # Direct forward substitution for y4, y6 followed by one scalar feedback.
    # Solve the affine system first at forcing Z_i=0, then at unit forcing.
    def row(m,indices):
        p=[(i,Q(3,8))]+[(j+i,Q(k,8)) for j,k in indices]
        assert sum(z for j,z in p if j!=i)<=Q(5,8)
        a=dict(tangent(t,p))
        if m==4:
            # The 12th moment is fixed, not a free coordinate.
            s=root(p12[i],2)
            a={j:z*s for j,z in a.items()}
        return a
    r2=row(2,[(9,3),(12,2)])
    r3=row(3,[(3,5)])
    r4=row(4,[(3,1)])
    # The third AM-GM includes 4/8 constant weight, all other weights sum to 1.
    assert r2[-1]==r3[-1]==0 and r4[-1]>0
    d2=q[i]-r2[i+9]
    d4=q[i]-r4[i+3]
    assert d2>0 and d4>0 and q[i]*d2>3*r2[i+12]
    def evaluate(y8,z):
        y6=(3*(2*p2[i]+r2[i]*z)+d2*(r3[i]*z+r3[i+3]*y8))/(q[i]*d2-3*r2[i+12])
        return (4*y6+r4[-1]+r4[i]*z)/d4
    feedback=evaluate(1,0)-evaluate(0,0)
    assert 0<=feedback<1
    return evaluate(0,0)/(1-feedback),(evaluate(0,1)-evaluate(0,0))/(1-feedback)

def fee(config,new,row):
    alpha=Q(config['a'])
    assert Q(1,4)<=alpha<=1 and Q(row['a'])==alpha
    t=[Q(z) for z in config['point']]
    c=[Q(0)]*10
    for m,p in terms(new):
        for i,a in tangent(t,p):
            c[i]+=m*a
    k,g=Q(config['k']),Q(config['r'])
    assert k>max(c[6:9])>0
    # Equivalent scalar square, with the constant hidden coefficient g^2/k.
    a0=g*g/k
    angular=max(0,k-2*g)*tau**2+a0*H
    for i in I:
        a=c[i+6]
        assert a+(a-g)**2/(k-a)-a0==(k-g)**2*a/(k*(k-a))>=0
        angular+=S[i]*(a+(a-g)**2/(k-a)-a0)
    extra=Q(0)
    for i in I:
        field=max(0,c[i+3]-alpha*coeff[i+3])
        u,z=recursion(t,i) if new else (p8[i],Q(0))
        assert u>0 and z>=0 and c[i]+z*field<=alpha*coeff[i]
        if new:
            check=row['check'][i]
            assert u<=Q(check['h_intercept']) and z<=Q(check['h_slope'])
            assert alpha*coeff[i]-c[i]-z*field>=Q(check['slack'])>0
        extra+=field*u
    for key,value in zip(('intercept','field','flow','fee'),(c[-1],extra,angular,c[-1]+extra+angular)):
        assert 0<=Q(row[key])-value<Q('1e-18'), (key,float(Q(row[key])-value))

def run():
    signs()
    result={'Bernstein_lower':show(angle_polynomial()),'posterior_upper':str(post)}
    prices=plane('certified')
    for new,tag,pname in [(False,'fees','anchors'),(True,'joint_fees','joint_params'),
                          ('motion','motion_fees','motion_params')]:
        rows=plane(tag)
        params=plane(pname)
        assert rows.keys()==params.keys()
        for x,p in params.items():
            fee(p,new,rows[x])
        out={'anchors':len(rows)}
        for name in ['archive','current']:
            def score(item):
                a=Q(item['a'])
                theta=(4*a-1)/3
                assert 0<=theta<=1 and theta+(1-theta)/4==a
                z=[Q(prices[k][name]['lower']) for k in ('1','1/4')]
                return h*(theta*z[0]+(1-theta)*z[1]-Q(item['fee']))
            value,anchor=max((score(row),k) for k,row in rows.items())
            out[name]={'alpha':str(Q(rows[anchor]['a'])),'mean_lower':show(value)}
            if new=='motion':
                table=plane('latest')
                row=table['B_comparison'][name+'_joint_motion_fees']
                assert row['best']==anchor
                assert 0<=value-Q(row['mean'])<Q('2e-24')
                if name=='current':
                    moment=Q(data('b_noise/combined')['M2'])
                    z=value**2/moment
                    kl=2*sum(z**j/(2*j-1) for j in (1,2,3))
                    assert 0<=kl-Q(table['camera_KL_nats']['B']['I_0_ss'][0])<Q('5e-24')
                    out[name]['KL_lower']=show(kl)
        result[tag]=out
    return result

if __name__=='__main__':
    print(json.dumps(run(),indent=1))
