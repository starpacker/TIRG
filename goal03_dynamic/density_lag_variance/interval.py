"""Martingale, lagged drift and original Gaussian sensor terms, a single stationary law."""
from solve import *
Q=R(load('density_hodge_product/checked.json')['Q'])
proj=load('density_odd_center/center.json')
t1,t2,t3=[root(R(proj[str(k)]['mu2']))+Q/rootn for k,rootn in
          [(9,R('2.4494')),(45,R('4.8989')),(18,R('3.4641'))]]
assert all(x*x<=k for x,k in [(R('2.4494'),6),(R('4.8989'),24),(R('3.4641'),12)])
H4=load('density_history_filter/moments.json')
F04=root(R(H4['-1']['c']['norm4_squared']))
early=load('density_phase_variance/input.json')
G2,G4=(R(early[k])for k in ('G2','G4'))
G02=R(load('density_phase_reverse/exact.json')['G0']['norm'])
F02=R(load('density_phase_reverse/exact.json')['F0']['norm'])
t=2*h
@cache
def weights():
    u=json.loads((folder/'power.json').read_bytes())
    return {tag:min(R(x['corrected']),R(x['direct']))for tag,x in u.items()}
def norm(W,p=2):
    return root((W**(p//2)).upper(),p)
@cache
def mixed_c(reverse):
    w=m.marked(m.X,-1 if reverse else 1)
    S,T=scalar.neutral(scalar.move(w,m.neg(m.c)))
    b=root(S+sig*root(T-S*S))
    return b
def C_fwd():return mixed_c(False)
def C_rev():return mixed_c(True)
def bound_scalar(W):
    # |2 Re E cbar F^- P W|, all lags.
    return 2*(C_rev()*norm(W**2,2)+2*t2*norm(C,4)*norm(W**2,4))
def martingale():
    base=weights()['weighted']
    j=J(2*beta)
    lo=(exp(2*alpha*h)[0]-exp(2*beta*h)[1])/(2*(beta-alpha))
    price=bound_scalar(H)*(j-lo)/(2*alpha)
    return base,price,base+price
@cache
def reverse_g():
    z=m.marked(m.Y,-1)
    _,bins=m.bins(z)
    v4=R(load('density_phase_reverse/exact.json')['G0']['gauss4'])
    v8=scalar.fock.rbound(bins)
    assert v4*v4*(1+sig**2)<=v8
    u4=v4+sig*root(v8-v4*v4)
    S,T=scalar.neutral(scalar.move(z,m.c))
    v=S+sig*root(T-S*S)
    fee=C_fwd()*root(u4)
    delta=max((G02**2+fee)/alpha-v,R(0))
    area=J(beta)-(exp(beta*h)[0]-exp(2*alpha*h)[1])/(2*alpha-beta)
    b=root(J(beta)*(J(beta)*v+delta*area))
    return b,root(root(u4))
def inter():
    p,f0,g0=old.drift_new()
    U=p+f0+g0
    V=p+J(alpha)*norm(g,4)*F04+reverse_g()[0]
    # Whole forward drift L^3. Interpolate for p>=6 at 1/r=1/2-1/p.
    inc=exp(alpha*h)[1]-exp(beta*h)[0]
    high=inc*norm(g*C,4)+J(alpha)*norm(g,12)*Lc+J(beta)*norm(C,12)*G4
    def tail(p):
        b=2*J(alpha)*t2*norm(g,p)
        b+=2*J(beta)*norm(C,2*p)*(t1*norm(D**2,2*p)+2*t3*norm(A*D,2*p))
        return b*root(high**6*U**(p-6),p)
    cost,k=min((tail(i),i)for i in range(6,16,2))
    return U,V,high,cost,k
def within(m0):
    p,f0,g0=old.drift_new()
    _,cap=old.mart()
    def seen(rate):
        lo=(1-exp(rate*h)[1])/rate
        return min(m0,cap*(h-lo)/(rate*lo))
    dm=2*(f0*root(seen(alpha))+g0*root(seen(beta)))
    return m0+dm+(p+f0+g0)**2,dm
def sensor():
    src=weights()
    Va=V.upper()
    V2=norm(V**2,2)
    x=2*J(2*alpha)
    e=exp(2*alpha*h)[1]
    cf=C_fwd()*V2
    cr=bound_scalar(V)/2
    sides=(e*src['VC']+x*Va+2*J(2*alpha)*max(cf,cr))+s[c]*src['P']
    # Conditional at center. Each one-sided C residual subtracts the common VC shift.
    plus=root((C*V**2).upper())*(F02+2*t2)
    minus=mixed(V**2,C).upper()
    B2=H4['1']['c']['v4']
    J2=m.cov(m.marked(m.X,1))
    direct=root(J2+sig*root(R(B2)-J2**2))
    both=x*2*Va+2*J(2*alpha)*(cf+cr)+2*J(alpha)*(exp(alpha*h)[1]*plus+direct*root(minus))
    # Integrate (d/dt + beta)^2 for real part of the g autocorrelation.
    response=G02*G2
    def err(p):
        return 2*(t1*norm(D**2,p)+2*t3*norm(A*D,p))*root(G2**(p-4)*G4**4,p)
    response+=min(err(p)for p in range(4,18,2))
    gap=2*(t*exp(beta*t)[1]*src['H']+(1-(1+beta*t)*exp(beta*t)[0])*(beta**2*src['P']+response)/beta**2)
    mid=(s[c]*gap+both)/2
    former=old.sensor()
    return dict(near=min(sides,former['near']),middle=min(mid,former['middle']),both=s[c]*Va)
def run():
    b,m0,M=martingale()
    same,dm=within(M)
    f,r,z,amount,p=inter()
    different=f*r+amount
    n=sensor()
    bill=(n['near']+3*n['middle']+4*n['both'])/16
    ans=(same+3*different)/4+bill
    report=dict(weighted=b,power_motion=m0,martingale=M,within=dm,edge=same,forward=f,backward=r,high=z,
      reverse_A=amount,cross=different,conditional_noise=bill,M2=ans,sum_M2=ans*16)
    return {k:out(v)for k,v in report.items()}|dict(p=p,sensor={k:out(v)for k,v in n.items()})
if __name__=='__main__':
    row=run()
    print(json.dumps(row,indent=1))
    path=folder/'checked.json'
    if '--write'in sys.argv:
        with path.open('x')as fp:json.dump(row,fp,indent=1);fp.write('\n')
    else:assert row==json.loads(path.read_bytes())
