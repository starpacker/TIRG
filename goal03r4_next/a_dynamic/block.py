"""Information budget for the passive score of up to four proposals before frame 5."""
from pathlib import Path
from mpmath import iv
import numpy as np
import sys
here=Path(__file__).resolve().parent
root=here.parents[1]
sys.path.insert(0,str(here.parent/'b_noise'))
import orbit
iv.dps=45
R=iv.mpf
log=iv.log
exp=iv.exp
sqrt=iv.sqrt
def static(name='block_raw',first=16,floor='.0001'):
    lines=(here/(name+'.txt')).read_text('utf8').splitlines()
    rows=[r.split() for r in lines[:-1]]
    n,m,k=map(int,lines[-1].split()[1:])
    assert [int(r[0]) for r in rows]==list(range(first,first+8))
    assert len(set(r[1] for r in rows))==8 and all(len(r[1])==64 for r in rows)
    assert n==2**17 and sum(int(r[2]) for r in rows)==m and sum(int(r[3]) for r in rows)==k==0
    assert max(float(r[5]) for r in rows)<1e-10
    T=R(40)
    log_floor=log(R(floor))+R(m)/(n*10**10)-log(R(64))*sqrt(T/(2*n))
    bad=1-exp(-T/n)
    print('mean log floor, geometric floor, exception, extra failure',log_floor.a,exp(log_floor).a,bad.b,(2*exp(-T)).b)
    return log_floor.a,bad.b
def sensor():
    nu=list(map(R,('.000747','.000438','.000223')))
    z=np.load(root/'out/steady/anchor.npz')['var']
    assert len(z)==3 and all(R(float(p))>x for p,x in zip(z,nu))
    assert tuple(orbit.mass.q)==(10,19,46)
    assert all(0<a<1 for a in orbit.mass.alpha)
    f=sum(orbit.mass.cubic(i,4)**2/x for i,x in enumerate(nu))/10**6
    p=R('.008767')
    h=p+2*sqrt(p)/exp(1)
    print('one flag, displacement coefficient',h.b,f.b)
    cc=sum(orbit.mass.cubic(i,4)**2 for i in (0,1,2,2))/2000
    print('recentered 8D proposals per-step entropy upper',cc.b)
    return h.b,f.b,cc.b
def main():
    assert __debug__
    ell,eps=static()
    flag,disp,cc=sensor()
    floor=R('.0001')
    var=2*R('.000410521533')
    v=var+floor*eps
    # Entropy lower bound on the sum after subtracting the other J-1 directions.
    for j in (1,2,3,4):
        leakage=j*flag+j*j*disp
        lower=j*exp(j*ell-(j-1)*log(v)-2*leakage)
        rms=sqrt(lower)-sqrt(j*floor*eps)
        assert rms>0
        loss=rms*rms
        fraction=loss/(j*var)
        print('steps, flags+camera entropy, remaining variance, minimum fraction',j,*[float(x) for x in (leakage.b,loss.a,fraction.a)])
    assert loss>R('.0005126')
    best=R(0)
    for j in range(1,17):
        leakage=j*(flag+cc)
        lower=j*exp(j*ell-(j-1)*log(v)-2*leakage)
        rms=sqrt(lower)-sqrt(j*floor*eps)
        assert rms>0
        loss=rms*rms
        best=max(best.a,loss.a)
        print('terminal length, exact visible substeps, max suffix, minimum fraction',j,*[float(x) for x in (loss.a,best.a,(best/(j*var)).a)])
        if j==4:assert best>R('.00067') and best/(j*var)>R('.20')
    orbit.W.M.rebase.guard()
if __name__=='__main__':main()
