"""Long-horizon contraction and five-frame KL by explicit control on the reversed path."""
from fractions import Fraction as F
from pathlib import Path
from math import ceil,isqrt
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'damped'))
import solve as ref
assert __debug__ and ref.here==here.parent/'damped'
def read(label):return json.loads((here/(label+'.json')).read_bytes())
V,o,tau,eta=ref.V,ref.o,ref.tau,ref.eta
root,up,text=ref.root,ref.up,ref.text
st,sc=read('static'),read('combined')
P=read('rate')
L=F(st['lam'])
z=F(st['z'])
assert L==62 and z==F('.138') and st['lam']==sc['lam'] and st['z']==sc['z']
R=F(st['certificate']['upper'])
W=F(sc['certificate']['upper'])
for k,w in st['certificate']['weights'].items():
    p=1+F('.66871')*int(k)
    t=L/(z*(2*p+L)-1)
    f={9:F(1,3),18:F(1,6),45:F(1,12)}.get(int(k),0)
    assert t>0 and F(w)==(1-f)*(t-2*p)/(2*p+L)
    assert (1/t+1/L)/(2*p+L)==z/L
    assert F(sc['certificate']['weights'][k])==F(w)+2

def cap(key,y,b):
    assert 0<y<b and b>=F(1,2)
    p=P[key]
    a,h,e=map(F,p['weighted']['rates'])
    base=(F(p['sensor']['upper'])*F(p['visible']['upper']))**2*z/L
    c=b/y
    g=y/(1+L)
    r=(h+e*g)*g*g
    n=a*g+r
    score=(2*b-1)/(c-1)
    static=(b-1)**2/(c-1)
    impact=2*b*root(o)*r+c*n*n
    parts={'score':score*tau*tau,'shift':static*V,'cross':b*y*base,'response':impact}
    delta=b*y*R+sum(parts.values())
    joint=min((1+static)/2,b*y)
    absolute=joint*W+(1+static-2*joint)*V+(b*y-joint)*R+max(F(),score-1)*tau**2+b*y*base+impact
    return delta,absolute,parts

params={'A':('.4557','1.0513','1.0518',807,75,32),
        'B':('.4592','1.0519','1.0524',809,74,31)}
def run():
    ref.prices=P
    ans={}
    prior=ref.get('damped/solved')
    for key,v in params.items():
        y,b,b0=map(F,v[:3])
        gap,_,parts=cap(key,y,b)
        absrate=cap(key,F(1,2),b0)[1]
        fixed=ref.five(key,*v[3:])
        assert F(prior[key]['long']['actual_gap'])<-gap
        assert absrate<F(prior[key]['long']['absolute_cap'])
        assert F(fixed)<F(prior[key]['short_upper'])
        assert parts['score']>sum(parts.values())-parts['score']
        ans[key]=dict(relative_control=list(map(str,(y,b))),absolute_control=['1/2',str(b0)],
                      positive_costs={k:text(x) for k,x in parts.items()},
                      contraction=text(-b*y*R,True),gap_lower=text(-gap,True),
                      fraction_lower=text(-gap/V,True),rate_upper=text(absrate),
                      five_control=v[3:],five_upper=fixed)
    return ans
if __name__=='__main__':print(json.dumps(run(),indent=1))
