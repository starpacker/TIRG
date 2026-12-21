"""Ordered quadratic field Q(sqrt(6)); no approximate arithmetic in the checks."""
from fractions import Fraction as F
class E:
    __slots__='a','b'
    def __init__(self,a=0,b=0):self.a=F(a);self.b=F(b)
    def __add__(self,v):
        if not isinstance(v,E):v=E(v)
        return E(self.a+v.a,self.b+v.b)
    __radd__=__add__
    def __neg__(self):return E(-self.a,-self.b)
    def __sub__(self,v):return self+(-v)
    def __rsub__(self,v):return -self+v
    def __mul__(self,v):
        if not isinstance(v,E):return E(self.a*v,self.b*v)
        return E(self.a*v.a+6*self.b*v.b,self.b*v.a+self.a*v.b)
    __rmul__=__mul__
    def __truediv__(self,v):
        if not isinstance(v,E):return E(self.a/v,self.b/v)
        w=v.a*v.a-6*v.b*v.b
        return self*E(v.a/w,-v.b/w)
    def __rtruediv__(self,v):return E(v)/self
    def __bool__(self):return bool(self.a or self.b)
    def __eq__(self,v):return not (self-v)
    def __gt__(self,v):
        w=self-v
        if w.a>=0 and w.b>=0:return bool(w)
        if w.a<=0 and w.b<=0:return False
        return (w.a*w.a>6*w.b*w.b)==(w.a>0)
    def as_pair(self):return [str(self.a),str(self.b)]
X=E('3/10','1/5')
C=E('54/5','24/5')
