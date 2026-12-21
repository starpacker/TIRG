"""Direct first price for comparison, before the two semigroup transfers."""
from main import *
def straight():
    m=J(2*alpha)*g+J(2*beta)*mixed(C,H)
    p,r1,_=drift_new()
    r2=J(beta)*root((C**6).upper(),12)*(La*root((D**6).upper(),6)+2*Ld*root(((A*D)**3).upper(),6))
    y=(root(m.upper()/4)+p+r1+r2)**2
    z=sensor()
    return y+(z['near']+3*z['middle']+4*z['both'])/16
if __name__=='__main__':
    x=straight()
    assert x>R(run()['all']['M2'])
    print(out(x))
