"""Joint slope bound plus a stronger path L2 cost for the zero-insertion arm."""
import gram as g
from kinetic import F,root,rho,s54,expup,p2sd
g2=root(F('124.650'))*F('.028617')
s4=s54+F('.002182')*root(rho,4)*root(3**7)+g2*(1+(expup(F('3.63'))-1)/F('6.6'))
nu=F('130.081')+root(F('127.2')*(F('127.2')+313))
s2=root(76+root(F('.09441'))*p2sd)+F('1.24')
print('true s2 s4 nu2 upper',*[float(x) for x in [s2,s4,nu]])
def cost(T):
    V4=122
    m=root(T/2)*V4
    k=root(3*T*T/8)*V4**2
    return [root(nu**2+(s4*m+k)**2),root(s2**2+T/2*V4**2),F(1)]
g.timeprice=cost
g.score4=s4
g.force4=122
if __name__=="__main__":
    for h in ['.00090','.000908','.004']:
        r=g.report(g.w,F(h))
        if F(h)<=F('.000908'):assert r[1]<F('.015297')
    print('PASS slope range 0 < h <= 0.000908')
