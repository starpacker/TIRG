"""Exact integer enclosures of all selected Wick coefficients."""
import screen as s
from screen import *
SCALE=10**55
class I:
    __slots__=('a','b')
    def __init__(self,x,y=None):
        if y is not None:self.a=x;self.b=y
        else:self.a=(x*SCALE)//1;self.b=-((-x*SCALE)//1)
        assert self.a<=self.b
    def __add__(x,y):
        if not isinstance(y,I):y=I(y)
        return I(x.a+y.a,x.b+y.b)
    __radd__=__add__
    def __neg__(x):return I(-x.b,-x.a)
    def __sub__(x,y):return x+(-y)
    def __mul__(x,y):
        if not isinstance(y,I):y=I(y)
        v=(x.a*y.a,x.a*y.b,x.b*y.a,x.b*y.b)
        return I(min(v)//SCALE,-((-max(v))//SCALE))
    __rmul__=__mul__

@cache
def exact(x):
    a,b=exp(x)
    return I((a*SCALE)//1,-((-b*SCALE)//1))
@cache
def exactrate(T):return rate(T)
@cache
def exactvertex(x,C,U):return vertex(x,C,U)
def run():
    s.decimal=I
    s.decay=exact
    s.rate=exactrate
    s.vertex=exactvertex
    p=target()
    d=data(p)
    raw=json.loads((here/'screen.json').read_bytes())
    out={}
    for label in sorted(set(p.values())):
        a,b=d[label].a,d[label].b
        assert b-a<10**25
        t=F(raw['rows'][label]['raw'])
        assert F(a,SCALE)-F('1e-22')<=t<=F(b,SCALE)+F('1e-22')
        out[label]=[end(F(a,SCALE),False,31),end(F(b,SCALE),True,31)]
    for key,file,path in [('H4','top',['sum','finite_minus_zero']),
                          ('constant','reduced',['cutoff_to_second_Gaussian'])]:
        r=json.loads((here/(file+'.json')).read_bytes())
        for x in path:r=r[x]
        assert F(r[0])<=F(out[key][0])<=F(out[key][1])<=F(r[1])
    return out
if __name__=='__main__':print(json.dumps(run(),indent=1))
