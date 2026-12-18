"""TV of the split terminal comparison. Reuse the old protected Gibbs events."""
import contrast as Z
from contrast import F,iv,rr,R,sq
def budget(coarse=.55):
    c=F(str(coarse))
    assert F('.20')<=c<=F('.55') and (c*100).denominator==1
    # Pinsker on 16-step frozen-sign proposal records. Passive probability
    # p=Pr(D_i>k), comparison prefix action bounded by i*c/64.
    # The cap .55 bounds the KL integrand, hence no integral beyond .55.
    if c==F('.55'):
        return R(0)
    tail=Z.force.read()
    s=R(0)
    for k in range(int(c*100),55):
        p=rr(tail[k][0])
        assert p<iv.exp(-rr(c)*15/64)
        delta=(sq(R(k+1)/100)-sq(rr(c)))**2
        if k>int(c*100):
            delta-=(sq(R(k)/100)-sq(rr(c)))**2
        assert delta>0
        s+=delta*sum(iv.exp(-(sq(-iv.log(p))-sq(rr(c)*i/64))**2) for i in range(16))
    return R('.016847785')*sq(s/128)
def usable(c):
    t=budget(c)
    fee=(iv.exp(Z.t)-iv.exp(-R('1.37')))*(Z.tv+t)
    return (Z.dstar/Z.a-fee)*2/Z.c
if __name__=='__main__':
    assert __debug__
    for k in range(20,56):
        s=k/100
        print(s,float(budget(s).b),float(usable(s).a))
