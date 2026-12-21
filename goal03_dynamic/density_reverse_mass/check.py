"""Finite physical upper for the direct reverse norm using the exact quartic balance."""
from fractions import Fraction as F
from pathlib import Path
from math import ceil
import json,sys
base=Path(__file__).resolve().parent
source=base.parent/'density_compensate'
sys.path.insert(0,str(source))
import field as q
assert __debug__
a=F(14)
b=F(29)
t=F('.02')
j=F(405,2500)
def polys(z,a=a):
    return (b*((z*z-a)**2+24)+738*z*z-246*a-(2+a/3)*z*z*(z*z-a))/6 + ((q.m-1-a/6)*z-q.m*q.beta)**2 - (z**3-a*z)*((q.m-1-a/6)*z-q.m*q.beta)/3
def grad(z,a=a):return a/3+(j-1)*z*z+F('.04')*((q.m-1-a/6)*z-q.m*q.beta)
def terms(x):
    # Degree-four Bernstein coefficients in the original variable. For P and its G coefficient.
    l=q.lin;mul=q.mul
    s=mul(x,x);s2=mul(s,s)
    d=[(q.m-1-a/6)*z-q.m*q.beta for z in x]
    x3=mul(x,s)
    h=l((b/6,s2),((-2*b*a+738)/6,s),(b*(a*a+24)/6-41*a,1),
        (-(2+a/3)/6,s2),((2+a/3)*a/6,s),(1,mul(d,d)),(-F(1,3),mul(x3,d)),(a/3,mul(x,d)))
    w=l((a/3,1),(j-1,s),(F('.04'),d))
    assert h[0]==polys(x[0]) and w[-1]==grad(x[-1])
    return h,w
def amended():
    src=(source/'field.py').read_text(encoding='utf8')
    old='return y,base,slope'
    assert src.count(old)==1
    change='''h1_,h2_=penalty(x)
        return y, [u+2*t*v for u,v in zip(base,h1_)], [u+2*t*v for u,v in zip(slope,h2_)]'''
    space={'penalty':terms,'t':t,'__file__':str(source/'field.py'),'__name__':'amended'}
    # Avoid collision between t = x - z in terms() and the fixed price.
    change=change.replace('2*t*','2*price*')
    space['price']=t
    exec(compile(src.replace(old,change),'augmented.py','exec'),space)
    return space['check']
def upper(v):
    return str(ceil(v*10**12)//10**12)+'.'+str(ceil(v*10**12)%10**12).zfill(12)
def average(a):
    s=sum(1/(k+q.m)for k in q.Q)
    g=123-q.m*s
    y=q.beta
    m=[F(1),y]
    for n in (2,3,4):m.append(y*m[-1]+(n-1)*s*m[-2])
    def moment(z):
        # Fourth-degree forward difference, falling factorial basis.
        a0,a1,a2,a3,a4=[z(F(i))for i in range(5)]
        return a0+(a1-a0)*m[1]+(a2-2*a1+a0)*(m[2]-m[1])/2+(a3-3*a2+3*a1-a0)*(m[3]-3*m[2]+2*m[1])/6+(a4-4*a3+6*a2-4*a1+a0)*(m[4]-6*m[3]+11*m[2]-6*m[1])/24
    return moment(lambda z:polys(z,a))+g*moment(lambda z:grad(z,a))
def check(z):
    assert len(z)==2
    for p in z:assert F(p['lam'])==F('1.99')
    first=q.check(z[0]);second=amended()(z[1])
    assert F(first['I_upper'])/200<=b
    Z=1+F(json.loads((base.parent/'density_mark_center/mass_checked.json').read_bytes())['sigma2'])
    xi=36/(q.m+9)**2
    full=F(second['I_upper'])/200*Z/t
    A0,A1,A2=map(average,map(F,[0,1,2]))
    c=(A2-2*A1+A0)/2;d=A1-A0-c
    assert c>0 and average(a)==A0+a*d+a*a*c
    lower=xi*(A0-d*d/(4*c))
    assert lower>50
    return dict(params=[str(v)for v in (a,b,t,j)],first=first,second=second,Z=upper(Z),
                full=upper(full),three_shells=upper(xi*full),restricted_method_lower=str(lower),
                lower_decimal_truncated=str(int(lower*10**9)/10**9))
if __name__=='__main__':
    f=base/'splines.json'
    if '--fit'in sys.argv:
        from pilot import candidate
        z=[candidate(lambda x:0,lambda x:0,1.99,n=220,it=19)[0],
           candidate(lambda x:float(t)*((29*((x*x-14)**2+24)+738*x*x-246*14-(2+14/3)*x*x*(x*x-14))/6+((1.974-14/6)*x-2.974*.824)**2-(x**3-14*x)*((1.974-14/6)*x-2.974*.824)/3),
                 lambda x:float(t)*(14/3-.838*x*x+.04*((1.974-14/6)*x-2.974*.824)),1.99,n=220,it=19)[0]]
    else:z=json.loads(f.read_bytes())
    r=check(z)
    print(*(r[k]for k in ['full','three_shells','lower_decimal_truncated']))
    if '--store'in sys.argv:
        for path,x in [(f,z),(base/'checked.json',r)]:
            with path.open('x',encoding='ascii')as file:json.dump(x,file,indent=1);file.write('\n')
    else:assert json.loads(json.dumps(r))==json.loads((base/'checked.json').read_bytes())
