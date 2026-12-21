"""Surrogate diagnostic, not a bound for the active accepted path."""
from orbit import *
from collections import defaultdict
from math import factorial
def score():
    var4=Counter(); cubic=defaultdict(Counter); projected=defaultdict(Counter)
    # Use exact momentum closure of two ordered pairs.
    pair=defaultdict(Counter)
    direct=Counter()
    for p,q in product(K,repeat=2):
        k=add(p,q)
        pair[k][tag(p,q)]+=F(1,modes[p]*modes[q])
        if k not in modes:continue
        i=neg(k)
        j=7^tag(i,p,q)
        z=sum(modes[r]*dot(s,t)for r,s,t in ((i,p,q),(p,q,i),(q,i,p)))
        den=modes[p]*modes[q]*modes[i]
        lam=modes[i]+modes[p]+modes[q]
        cubic[j][lam]+=6*F(3*z,50)**2/den
        if i!=O and p!=O and q!=O:projected[j][lam]+=6*F(3*z,50)**2/den
    for k,z in pair.items():
        for i,u in z.items():
            for j,v in pair[neg(k)].items():var4[i^j]+=u*v/24
    def expminus(t):
        # Alternating series through order 15 on [0,1], then 16th power (lower).
        y=t/16
        assert 0<=y<=1
        return sum((-y)**n/factorial(n)for n in range(16))**16
    def h2(z):
        return sum(c*((1-expminus(F('0.056')*n))/n)**2 for n,c in z.items())
    one=(123-tau)/50*(1-expminus(F('0.056')))
    return {str(k):dict(quartic=fmt(root(var4[k])),cubic=fmt(root(h2(cubic[k]))),
                        nozero_cubic=fmt(root(h2(projected[k]))),linear=fmt(one if k==7 else F()))
            for k in range(1,8)}
if __name__=='__main__':
    data=score()
    print(json.dumps(data,indent=1))
    out=here/'screen.json'
    if '--write' in sys.argv:
        with out.open('x')as fp:json.dump(data,fp,indent=1);fp.write('\n')
    else:assert json.loads(out.read_bytes())==data
