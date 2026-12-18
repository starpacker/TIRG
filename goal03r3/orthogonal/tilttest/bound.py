"""Reversible passive single-triangle fourth moment."""
from pathlib import Path
import sys
parent=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(parent/'capacity'))
sys.path.insert(0,str(parent/'powerloss'))
from price_b import mass,W
from mass import R,iv,sqrt,gate,addenda,rows,eighth,J,comb
iv.dps=44
def fourth(g):
    X,Y=g[:3],g[3:]
    x,y=sum(X),sum(Y)
    p2=2*x*x+2*sum(z*z for z in X)
    b2=y*y+sum(z*z for z in Y)
    pb=x*y+sum(X[i]*(y-Y[i]) for i in J)
    diag=(p2+2*pb+b2)/4
    var=(2*p2+16*pb+5*b2)/4
    return diag,var

def once(y,i,t):
    r,hit=gate(str(y),i,str(t),False)
    hit=4*hit
    w=[comb(4,k)*r**(4-k) for k in range(1,5)]
    s=sum(w)
    assert s>1
    W=[rows(k) for k in range(1,5)]
    V=[sum(a*x for a,x in zip(w,row)) for row in zip(*W)]
    d=R('.42')
    A=1+(1/d-1)/s
    B=((1-d)*(s-1)+1/d-1)/s**2
    for j in range(6):
        for l in range(6):
            assert A*sum(a*x[j]*x[l] for a,x in zip(w,W))-B*V[j]*V[l]>0
    price=A*sum(a*sum(fourth(x)) for a,x in zip(w,W))-B*fourth(V)[0]
    charge=sum(comb(4,k)*eighth(rows(k)) for k in range(1,5))
    residual=addenda(r,hit,False)
    eps=sqrt(hit*charge)
    la=R('.85')
    def lift(j):
        cut=R('.31')*V[j]
        return cut+sum(z*mass.plus(x[j],la*cut) for z,x in zip(w,W))
    G=[lift(j) for j in J]+[x/(2*(1-la)) for x in V[3:]]
    a=((price+eps)**R('.25')+residual)**2
    b=(sqrt(sqrt(fourth(G)[0])+sqrt(eps))+residual)**2
    ans=(1+sqrt(R(2)))*sqrt(a*a+b*b)/8
    print('point, single triangle E0 second L2',y,i,t,ans.b)
    return ans.b

if __name__=='__main__':
    assert __debug__
    points=[(5,235,2.4),(5.2,245,2.3),(5.4,250,2.2),(5.5,255,2.1),
            (5.6,265,2.2),(5.7,275,1.9),(5.8,285,1.7),(5.9,295,1.4)]
    values=[once(*entry) for entry in points]
    assert values[4]<R('4.17842e-5')
    W.M.rebase.guard()
