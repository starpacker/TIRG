"""Independent interval recomputation of the matched-direction cost bounds."""
from pathlib import Path
import ast,json,math
from fractions import Fraction as F
from mpmath import iv
iv.dps=78
R=iv.mpf
exp,log,sqrt=iv.exp,iv.log,iv.sqrt
base=Path(__file__).resolve().parents[1]
L={k:R(v['I'][0]) for k,v in json.loads((base/'fourth_bounds.json').read_text('utf8'))['joint']['channels'].items()}
data=ast.parse((base.parent/'goal03r3/stacked_clock/intervals.py').read_text('utf8'))
values={a.targets[0].id:ast.literal_eval(a.value) for a in data.body if isinstance(a,ast.Assign) and a.targets[0].id in ('grid','levels')}
grid=values['grid'];levels=values['levels']
assert len(grid)==len(levels)==30 and levels[grid.index(8)]==791
assert all((levels[k]-levels[k-1])*(grid[k+1]-grid[k]) >= (levels[k+1]-levels[k])*(grid[k]-grid[k-1]) for k in range(1,len(grid)-1))
clock={1:[R(0)],2:[R(0)]}
for a,b,i,j in zip(grid,grid[1:],levels,levels[1:]):
    for key,v in clock.items():
        s=sqrt(R(j-i)/10)-key*sqrt(R(b-a))
        v.append(v[-1]+(s*s if j-i>=10*(b-a)*key**2 else 0))
def val(a):return float(a.b)
def fmt(a):return iv.nstr(a.b,14)
def upper(a,b):return max(a.b,b.b)
def axis(T,c,b,count):
    k=sqrt(T-1)
    u=sqrt(c)
    J=R(0)
    for i in range(count):
        l,r=u*i/count,u*(i+1)/count
        h=min((6*r).b,sqrt(T*c).b,(r+k*sqrt(c-l*l)).b)
        J=upper(J,h*(c+b*b-2*b*l))
    return J/9000
def exact(T,c,b):
    # h(t)=t+sqrt(T-1)*sqrt(c-t^2) meets 6t once on [0,sqrt(c)].
    # h increases to sqrt(c/T), then decreases. The product with
    # c+b^2-2bt is concave on the increasing branch.
    c=R(c)
    left=sqrt((T-1)*c/(T+24))
    right=sqrt(c/T)
    assert left<right
    def score(t):return t+sqrt((T-1)*(c-t*t))
    def slope(t):return 1-t*sqrt((T-1)/(c-t*t))
    def price(t):return c+b*b-2*b*t
    a=left if left<(c+b*b)/(4*b) else (c+b*b)/(4*b)
    z=6*a*price(a)
    if slope(left)*price(left)-2*b*score(left)>0:
        for _ in range(84):
            t=(left+right)/2
            d=slope(t)*price(t)-2*b*score(t)
            if d>0:left=t
            else:
                assert d<0
                right=t
    else:right=left
    return upper(z,score(right)*price(left))/9000
def joint(T,s,arm):
    a=R(0);j=R(0)
    for low in range(0,82,4):
        c=24*min(82,low+4)
        z=axis(T,R(c),18,240)
        z0=exact(T,c,18)
        assert z0<z
        for k,v in enumerate(grid[1:grid.index(8)+1]):
            event=max((R(low)-R('2.172')-log(16)).a,(R(levels[k])/10).a)
            def square(p,t):
                # Complete the square around the extremum in sqrt(a).
                h=1+s*(1+p)
                x=sqrt(t)-2*p*s*sqrt(R(v))
                if x<0:x=R(0)
                assert x>=0
                charge=t/s-x*x/(s*h)
                det=48*((p+1)*log(1+s)-log(h))/p
                return (4*p-2)*v+charge+det-event*(1-1/p)
            probes=[R(p)/10 for p in (10,11,12,14,16,18,20,23,26,30)]
            a+=exp(min(square(p,z).b for p in probes))
            j+=exp(min(square(p,z0).b for p in probes))
    norm=2**16*exp(R('.54'))/R('.62632568')
    old=a*2*norm
    tight=j*norm
    assert old<(R('8.17e22') if arm=='A' else R('8.62e21'))
    print('matched pair, prior factor two, exact support w/o factor two',arm,fmt(old),fmt(tight))
    return old,tight
def core(T,arm,r,b,lam,s):
    z=axis(T,R(24*lam),b,800)
    z0=exact(T,24*lam,b)
    assert z0<z
    ref=2**16*exp(R('.54'))/R('.62632568')
    second=sum(exp(2*q-clock[2][i]) for i,q in enumerate(grid[1:grid.index(r)+1]))
    M=second*ref*(1+s)**48*exp(z/s)
    M0=second*ref*(1+s)**48*exp(z0/s)
    print('simple',arm,r,'z,z0',fmt(z),fmt(z0),'M,M0',fmt(M),fmt(M0))
    return M,M0
def cutoff(r,lam,m,M):
    c=lam-R('2.172')-log(16)
    assert c>r
    return R('1.1e-72')+exp(-clock[1][grid.index(r)])+exp(-(sqrt(c)-sqrt(r))**2)+M/(4*2**m)
def tail(n):
    assert log(R(n))<110
    assert 2+log(R(n))<121
    # Avoid low-precision tanh(61) turned to 1.
    assert 1-2*n*exp(-122)>R(123)/124
    p=exp(-R('79.1'))+exp(-R(2401)/32)
    h=2*exp(-clock[1][grid.index(8)])+exp(-R(1225)/32)+exp(-(sqrt(-log(p))-sqrt(R(8)))**2)
    rem=exp(-n*exp(-101))
    f=rem+2*h/(1-exp(-1))+(2*n-1)*R('1.1e-72')
    print('clock, h, analytic tail, 124 tail',fmt(clock[1][grid.index(8)]),fmt(h),fmt(f),fmt(124*f))
    assert f<R('5.739e-15') and 124*f<R('7.117e-13')
    return f
def costs(n,m,M,loss,arm,Ftail=0):
    assert 2+log(R(n))+124<240
    assert (248+sqrt(R(18)))**2<253**2
    assert 2*exp(-R(81)/8)<R('.000081')
    V=240**2+253**2*n*M
    w=n+(3*n*m)//2
    for target in (10,3,1,'.38'):
        D=L[arm]*(exp(R(target)/3)-1)
        e=D/8
        budget=D-4*e-2*260*n*loss-R('1.81e-16')
        assert budget>124*Ftail
        b=16*V/e**2
        k=int((b.b*(1+R('1e-24'))).b)+1
        assert R(k)>b
        print('budget',arm,m,target,'F ceiling',fmt(budget/124),'safe cap',fmt(R(648*w*k)))
def main():
    assert __debug__
    n=2**152
    h=tail(n)
    for arm,T,s,low,high in (('A',R(45)/14,R(1),R('.753'),R('14.675')),('B',R(5)/2,R('.8'),R('.689'),R('12.854'))):
        M0,_=core(T,arm,8,18,82,low)
        assert M0<(R('1.748e28') if arm=='A' else R('1.031e27'))
        M,Mnew=joint(T,s,arm)
        L=cutoff(8,82,156,M)
        assert L<R('4.781e-16')
        E,Enew=core(T,arm,300,62,1000,high)
        H=cutoff(300,1000,2048,E)
        assert H<R('9.042e-72')
        print('loss',arm,fmt(L),fmt(H))
        costs(12,156,M,L,arm)
        costs(n,2048,E,H,arm,h)
if __name__=='__main__':main()
