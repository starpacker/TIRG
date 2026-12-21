"""Independent scalar check with reserved kinetic energy rather than unknown dual coordinates."""
from charge import *
def independently(variables):
    v,l,t,b0,tau=variables
    a=abs(tau);side=1 if tau>0 else -1
    ctrl=[F(1),v,l,t,b0]
    fixed=read('density_extra_freq/forms')
    raw=sum(x*y*F(z)for x,row in zip(ctrl,fixed['matrix'])for y,z in zip(ctrl,row))
    ref=read('density_union/join')
    AA=read('density_reprice/cross')
    AZ=read('density_spectrum/match')
    small=read('density_fenchel/compact')
    power={i:F()for i in range(6,11)}
    off={i:F()for i in power}
    def add(rate,lo,hi):
        nonlocal raw
        assert lo<=hi
        lam=F(rate,500)
        d=lam-144 if lam<144 else lam*(1+alpha)-144
        raw+=max(hi/d,lo/d)
        n=(rate*pow(1487,-1,9000))%9000
        assert 1<=n<=14
        if lam>144 and n in power:power[n]+=hi*lam/d**2
    for r,_,s2 in AA['histogram']:
        x=tau*tau*F(s2,AA['grid']**2)
        add(r,x,x)
    for r,y,gap in AZ['mixed']:
        scale=2*tau*tau/AZ['unit']
        add(r,scale*(y-gap),scale*(y+gap))
    for r,y,gap in ref['cross']:
        h0=2*tau*(1+t+l*int(r<72000))/ref['unit']
        add(r,h0*y-abs(h0)*gap,h0*y+abs(h0)*gap)
    cross0=(2*tau*t,2*tau*b0)
    raw+=sum((x*m+abs(x)*z)/small['grid']for x,m,z in zip(cross0,small['centers'][1:],small['widths'][1:]))
    for n,(qs,freqs,radius)in powers().items():
        ma=mp=F()
        for lam,y in zip(freqs,qs):
            d=lam*(1+alpha)-144 if lam>144 else lam-144
            ma=max(ma,lam/abs(d))
            if d>0:mp=max(mp,(lam/d)**2)
            add(int(lam*500),tau*tau*y,tau*tau*y)
        raw+=tau*tau*radius*ma
        power[n]+=tau*tau*radius*mp
    hist=read('density_adjoint4/fixed')['hist']
    for n in range(6,9):
        for j,_,r2 in hist[str(n)]:
            lam=n*F(1487,500)+9*j
            if lam<144:
                off[n]+=l*l*r2/(10**24*lam)
            else:
                power[n]+=(1+t)**2*r2*lam/(10**24*(lam*(1+alpha)-144)**2)
    # Reserve k delta H in each rank, then absorb the unknown with a scalar Young inequality.
    old=read('density_budget/checked')['after_returns']['negative']
    omitted=read('density_signed_check/bound18')['bounds']
    delta={};extra=F()
    for n in range(6,11):
        p=F(old[n-5]if n<9 else omitted[str(n)]['tail_norm'])
        r=power[n]+off[n]/alpha**2
        d=F((a*p*alpha*10**15)//(a*p+alpha*root(r)),10**15)
        assert 0<d<alpha
        extra+=power[n]*d*alpha/(alpha-d)+off[n]*(1/(alpha-d)-1/alpha)+tau*tau*p*p/d
        delta[n]=str(d)
    # Verify the trial form directly from the uncollapsed 8 x 8 integer Gram.
    mi=read('density_fenchel/correction')
    full=ctrl+[tau,tau,tau]
    inverse0=sum(x*y*z for x,row in zip(full,mi['matrix'])for y,z in zip(full,row))/mi['grid']
    floor=F(1,4096)-F(s.exact['row_max'],s.exact['denominator'])
    data=direct()
    residual=sum(abs(x)*F(y)for x,y in zip(full,mi['residuals']))+a*(data['dA']+data['dZ'])
    inverse=(root(inverse0)+root(1/floor)*residual)**2
    val=(F(small['centers'][0]+side*small['widths'][0],small['grid'])
         +(raw+inverse+extra)/(4*k*tau))
    return dict(reserves={str(i):d for i,d in delta.items()},objective=upward(val)if side>0 else downward(val))
def result():
    checks=read('density_fenchel/checked');out={}
    for side in ('lower','upper'):
        row=checks[side]
        x=independently([F(y,10**12) for y in row['parameters']])
        # The independent version propagates the sign of the combined R cross,
        # which can tighten the width by a small amount.
        assert abs(F(x['objective'])-F(row['objective']))<F(1,10**10)
        out[side]=x
    return out
if __name__=='__main__':
    data=result()
    print(data)
    path=here_charge/'audit.json'
    if '--write'in sys.argv:
        with path.open('x',encoding='ascii')as f:json.dump(data,f,indent=1);f.write('\n')
    else:assert json.loads(path.read_bytes())==data
