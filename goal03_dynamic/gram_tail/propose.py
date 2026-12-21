"""Choose candidate constants only. Certify using cert.py."""
import numpy as np
from scipy.optimize import differential_evolution, minimize
Q=2.974
chi=.24
m=.33624
def support(t, bp,br,b):
    c=3/4*(t/(4*bp))**(1/3)
    e=5/6*(t/(6*br))**.2/Q**1.2
    j=b/Q-chi
    y=np.maximum(4.,(e*.9/(m/Q))**2.5)
    for _ in range(16):
        y=np.sqrt((c/3*y**(-2/3)+e*.9*y**1.6+j*.5)/(m/Q))
    val=c*y**(4/3)+e*y**3.6+j*y*y-m/Q*y**4
    return t*np.maximum(t/(4*.96**2*bp),val)
def search(P4=.400854,R6=.000832):
    def evaluate(param,show=False):
        a,bp,br,p=param
        bp/=1000
        t=np.linspace(a,1,201)
        price=support(t-a,bp,br,9.5)
        credit=359*(t-1+1/p+(1-1/p)*(1-t)**(p/(p-1)))
        gap=(price-credit)/credit
        val=(.0062355+.007853125/p+bp*P4+br*R6)/(1-a)
        if show:
            print('critical',t[np.argmax(gap)],'gap',gap.max(),'value',val, 'K',.72*.00165*(.022483276-val))
        return val*1000+100*np.maximum(0,gap.max())
    res=differential_evolution(evaluate,[(.003,.22),(.2,15),(.02,2),(1.1,10)],seed=287,maxiter=96,popsize=8)
    print(res.x)
    evaluate(res.x,True)
if __name__=='__main__':
    search()
    search(.1)
    search(.025)
