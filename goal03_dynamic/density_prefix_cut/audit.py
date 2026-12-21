"""Independent scalar diagnostics. No trajectories or empirical inputs."""
from pathlib import Path
from math import exp, erfc, pi, sqrt, fsum
import json
here=Path(__file__).resolve().parent
def heat(a,L,T):
    # Evaluate R_{LT} F_a(0) by its terminal logit density, without time integration.
    # For x >= sqrt(a), F_a is the Taylor remainder of f-4j/(1-a) about sqrt(a).
    if not L:return 0.
    from math import atanh, tanh, log, cosh
    y0=atanh(sqrt(a))
    def g(y):
        return 2*y*tanh(y)-4*(y*tanh(y)-log(cosh(y)))/(1-a)
    d=2*sqrt(a)/(1-a)+2*y0-4*y0/(1-a)
    def F(y):return g(y)-g(y0)-d*(tanh(y)-sqrt(a))
    mean=L*T/2
    h=(2-y0)/4096
    def term(j):
        y=y0+(j+.5)*h
        return F(y)*(exp(-(y-mean)**2/(2*mean))+exp(-(y+mean)**2/(2*mean)))
    return h*fsum(map(term,range(4096)))/(sqrt(2*pi*mean)*T)
def audit():
    table=json.loads((here/'checked.json').read_bytes())
    T=float(table['T'])
    m=1.054841076764200501
    for s in table['specs']:
        L,M,y,d,C=[float(s[k])for k in ('ell','M','lam','d','C')]
        # At a fixed tangent slope maximize over |U| and |T_rem| successively.
        def margin(slope,offset):
            a=slope*y/(y-slope)
            return C+offset-a*(m+a/(4*d))
        c=T/4
        high=margin(1+c*M,M+(1-c*M)*L)
        assert abs(high-float(s['high_margin_lower']))<1e-11
        mid=min(margin(2*c*u,c*(u*u+L*L))for u in ((M+L)*j/50000 for j in range(50001)))
        assert mid>0
    ratios=[]
    for key,v in table['rates'].items():
        if float(key)==0:continue
        s=table['specs'][1]
        x=heat(float(key),float(s['ell']),T)
        y=float(v)-float(s['rate'])
        assert 0<x<y
        ratios.append(x/y)
    print('checked',len(ratios),'positive thresholds; max heat / upper', max(ratios))
if __name__=='__main__':audit()
