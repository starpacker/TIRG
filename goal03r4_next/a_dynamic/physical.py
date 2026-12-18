"""Unshifted physical proposal score. All flags, both cameras at every step."""
from redistribute import value
from block import static,sensor,R,iv,sqrt,exp,log,orbit
def main():
    ell,eps=static('physical_raw',24,'.0005')
    flag,_,cc=sensor()
    floor=R('.0005')
    cost=flag+cc
    A=R('.111555234')
    var=A/32
    sigma=sqrt(R('2.413e-7'))
    v=var+floor*eps
    M=R(0)
    best=R(0);lossbest=R(0)
    for j in range(1,17):
        M=M+6*((j-1)*var**2+2*sqrt(M)*sigma)+3*(var**2+4*sigma**2)
        z=max(value(j,t,ell,v).a for t in (v,*[R(i)/10**5 for i in range(300,431,5)]))
        rms=sqrt(j*exp(z-2*j*cost))-sqrt(j*floor*eps)
        assert rms>0
        loss=rms**2
        lossbest=max(lossbest.a,loss.a)
        prices=[]
        for m in range(2,13):
            y=(m-1)*loss/(2*m)-m*(m-1)*M/48
            if y>0:
                x=sqrt(y)-sqrt(R(m-1))*j*sigma/2
                if x>0:prices.append((x**2,m))
        g,k=max(prices,key=lambda t:float(t[0].a)) if prices else (R(0),0)
        best=max(best.a,g.a)
        if j==4:four=lossbest
        print('n, score residual, retained as hidden fraction, fourth charge, copies, conditional gap',j,*[float(u) for u in (loss.a,(loss/(j*var)).a,M.b,k,g.a)])
    print('best score residual, drive-relative passive KL gap and upper',lossbest.a,best.a,(A-best).b)
    print('last four score and hidden fraction',four.a,(four/(4*var)).a)
    orbit.W.M.rebase.guard()
if __name__=='__main__':
    assert __debug__
    main()
