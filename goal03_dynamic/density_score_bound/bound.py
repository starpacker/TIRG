"""Fixed parameters, entire physical D, orientation preserved on Gaussian cross terms."""
from cross import *
def run():
    assert __debug__ and here==Path(__file__).resolve().parent
    g=gaussian()
    a=prices(1,2,F('2.2'))[0]
    b=prices(2,6,F('12'))[0]
    c=det(3,F(8))
    G=sum(comparison())
    e=price(1,F('.67'),g)
    f=price(2,F(5),g)
    # The deterministic cubic can contract against D(Z) first.
    L=F()
    for i,row in bins_det(3).items():
        cost=sum(F(x)/(1+F(8*k,3)) for k,x in row.items())/36
        mass=sum(g[j,j].get(i,0)*fac(j) for j in range(4))
        L+=cost*mass
    h=root(L*limit(6,F(8)))
    high=F(a['cost'])+F(b['cost'])+F(c['cost'])
    low=F(e['cost'])+F(f['cost'])+h
    upper=G+2*low+high**2
    known=read('feedback/budget')['V'][0]
    v=F(known)
    return dict(gamma_rank2=list(map(text,comparison())),gamma_norm2=text(G),
                first=a,second=b,third=c,transfer_norm=text(high),
                direct_D2=text((root(G)+high)**2),cross1=e,cross2=f,cross3=text(h),
                cross_sum=text(low),D2=text(upper),velocity2_lower=known,
                Fisher_upper=text(upper-v),V_upper=text((upper-v)/2))
if __name__=='__main__':print(json.dumps(run(),indent=1))
