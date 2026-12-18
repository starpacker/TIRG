"""Independent verification by a backwards Holder recursion and gamma tails."""
from intervals import grid,levels,R,F,rr,root,iv
from pathlib import Path
import sys
def holder(m,h):
    j=grid.index(m)
    k=0
    coef=R(1)
    val=R(0)
    b=rr(h)
    for i in range(1,j+1):
        if F(levels[i]-levels[i-1],10*(grid[i]-grid[i-1]))<=h*h:break
        k=i
    for i in range(k,0,-1):
        g=iv.sqrt(rr(F(levels[i]-levels[i-1],10*(grid[i]-grid[i-1]))))
        assert g>b
        val+=coef*((1-b/g)*levels[i]/10-b*(g-b)*grid[i])
        coef*=b/g
        b=g
    return val
def verify():
    sys.path.insert(0,str(root/'research214'))
    from new import radial
    iv.dps=55
    # Independently integrate (4 a U^2 - b)_+ by the half-integer gamma recurrence.
    # erfc(sqrt x) in [0,exp(-x)/sqrt(pi*x)]. One recurrence produces both Q values.
    def gamma(a,b):
        x=iv.sqrt(b/a)/2
        t=iv.exp(-x)/iv.sqrt(iv.pi*x)
        val=R([0,t.b])
        for i in range(63):
            t=t*x*2/(2*i+1)
            val+=t
            if i==60:selection=val
        return 123*125*a*val-b*selection
    angular=radial.data
    assert angular[-1][1]==0
    for m,v in zip(grid[1:],levels[1:]):
        b=R(m*1558)/10**5
        rhs=R(0)
        # Evaluating a difference of adjacent stop losses as a single unit is essential.
        vals=[gamma(R('1e-7')*x*x,b) for x,_ in angular]
        rhs=vals[0]+sum(h*(z-y) for (_,h),z,y in zip(angular[1:],vals[1:],vals))
        assert rhs.b<(R(m)/64-b)*iv.exp(-R(v)/10),(m,rhs)
    print('Gamma checks',len(grid)-1,'levels, angular rows',len(angular))
    n=350
    out=R(0)
    data=(Path(__file__).parent/'circle.txt').read_text(encoding='utf-8')
    buckets=[list(map(int,t.split()[-5:-2])) for t in data.splitlines() if t.startswith('bucket radius')]
    assert [(a,b) for a,b,r in buckets]==list(zip(grid,grid[1:]))
    for a,b,r in buckets:
        p=iv.exp(-holder(a,F(1)))
        q=F(r,100)
        v=iv.exp(-holder(a,q)+rr((q*q-1)*b/2))*rr(q**(-2*n)/(q*q-1))
        out+=v+iv.sqrt(4*v*p)
    J=holder(330,F(1))
    assert J>R('165.755')
    out+=(n+2)*iv.exp(-J)
    print('Holder cost and density error',J.a,out.b)
    assert out<R('1e-69')
    # Simpler alternative for large log: normal excess <= sd * normal density.
    e=iv.exp(-(iv.sqrt(R('92.8')-iv.log(2))-iv.sqrt(10))**2)
    u=e*R('28.4')+R('1e-18')
    t=iv.sqrt(10/iv.pi)*iv.exp(-R(41)**2/40)
    T=(u+iv.sqrt(2*e*u)+t)*4/3+4*u+iv.exp(-42)/3
    final=out*(iv.exp(122)+122)+T+iv.exp(-122)
    assert final<R('3e-16')
    print('combined transfer with a looser normal stop test',final.b)
if __name__=='__main__':
    assert __debug__
    verify()
