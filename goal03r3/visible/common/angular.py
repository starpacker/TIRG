"""Exact reversible two-point comparison, with interval arithmetic."""
from mpmath import iv
iv.dps=48
R=iv.mpf
def compare(delta='0.02',c='1.10'):
    d=R(delta);c=R(c)
    lo,hi=1-d,1+d
    assert c>hi
    sym=(iv.sqrt(lo*hi)+iv.sqrt((c-lo)*(c-hi)))/c
    def Q(u):return (1+u*u)*iv.log((1+u*u)/(2*u))/2
    old=-iv.log(1-d*d)/2
    remainder=(Q(lo)+Q(hi)-d*d)/2
    assert remainder>0 and remainder<d**4/(4*lo)
    print("lambda, exact, startup, angle, product, surcharge allowed")
    for s in ["0",".5",".90",".95",".97",".98",".99",".999",".9999"]:
        p=(1-R(s)**16)/2
        exact=p*(1-iv.sqrt(1-d*d))
        angular=-p*c*iv.log(sym)
        product=remainder+p*d*d
        assert old>exact and angular>exact and product>exact
        print(s,*["%.10g"%float(x.b) for x in (exact,old,angular,product,(old-angular)/(c-1))])
    print("small-delta angle cutoff",(1-2*(c-1)/c)**R(".0625"))
    print("normal cost when only PSD used",c/(4*(c-1)))
if __name__=="__main__":compare()
