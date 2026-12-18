"""Retain the cumulative score while reducing the heteroscedastic entropy charge."""
from block import static,sensor,R,iv,log,exp,sqrt,orbit
def value(j,r,ell,var):
    # Use r as a deterministic fictitious variance per step.
    # h(S|observable) >= [sum Gaussian differential entropies] - flags
    #                   - exposure to recentered proposals - perpendicular entropy.
    if j==1:return ell
    H=sum(1/R(k) for k in range(1,j+1))
    perp=r+(H-1)*(var-r)/(j-1)
    assert perp>0
    chi=exp((ell-log(r))/2)
    return j*log(r)+2*sum(log((k-1+chi)/k) for k in range(1,j+1))-(j-1)*log(perp)
def main():
    assert __debug__
    ell,eps=static()
    flag,disp,cc=sensor()
    charge=flag+cc
    floor=R('.0001')
    var=2*R('.000410521533')
    v=var+floor*eps
    best=R(0)
    for j in range(1,17):
        old=log(R(j))+j*ell-(j-1)*log(v)-2*j*charge
        equal=log(R(j))+value(j,v,ell,v)-2*j*charge
        if j>1:assert equal>old
        best_v,price=max(((r,value(j,r,ell,v).a) for r in (v,*[R(i)/10**6 for i in range(810,1301,10)])),key=lambda row:float(row[1]))
        # Any fixed admissible choice suffices for this deterministic bound.
        rms=sqrt(j*exp(price-2*j*charge))-sqrt(j*floor*eps)
        assert rms>0
        loss=rms*rms
        best=max(best.a,loss.a)
        print('length, variance, loss, best suffix, total fraction',j,*[float(x) for x in (best_v.a,loss.a,best.a,(best/(j*var)).a)])
    orbit.W.M.rebase.guard()
if __name__=='__main__':main()
