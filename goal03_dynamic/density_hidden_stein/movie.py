"""Joint upper envelope, original cameras, conditional continuous steady state only."""
from pathlib import Path
import sys,json
from math import ceil
base=Path(__file__).resolve().parent
sys.path[:0]=[str(base.parent/i)for i in ('density_hist_cov','density_stationary')]
from budget import F,out,root,all_inputs,load
from assemble import dec,ratio
def gradient_fee():
    from itertools import permutations,product
    from math import prod
    tri=((1,0,0),(1,1,0),(-2,-1,0))
    orbit=set()
    for perm in permutations(range(3)):
        for s in product((1,-1),repeat=3):
            x=tuple(tuple(l*k[i]for i,l in zip(perm,s))for k in tri)
            orbit.add(min(x,tuple(tuple(-z for z in k)for k in x)))
    assert len(orbit)==12
    r=F('2.974')
    K=[9*sum(i*i for i in k) for k in tri]
    q=[i+r for i in K]
    u=[sum((j-i)*y for j,y in zip(K,q))/(25*sum(q))for i in K]
    A=load('density_hidden_stein/B')['rows']
    c=[F(A[str(i)]['removed'])for i in K]
    sig=F(load('density_prefix/tail')['sigma'])
    cross=4*abs(sum(x*y for x,y in zip(c,u)))*sig*root(1/(24*prod(q)))
    square=2*sum(a*a/b for a,b in zip(c,q))-2*sig*root(sum(a**4/b**2 for a,b in zip(c,q)))
    lo,hi=map(F,load('density_tri_visible/angle')['limits'])
    a=-4*sum(x*y for x,y in zip(c,u))
    return min(cross,max(a*lo,a*hi))-square
def integrate(k,J=512,I=2048):
    P=all_inputs(k)
    T,B,A,N,x4=[P[t]for t in ('T','B2','P','N','x4')]
    regular=root(T*A/4)*(root(N)+x4)
    nonJ=F(load('density_hidden_stein/checked')[k]['nonJ_rms'])
    jv=F(load('density_tri_visible/direct')['limits'][1])if k=='B' else F()
    j2=F(load('density_tri_visible/joint')['J2']['limits'][0])if k=='B' else F()
    fee=gradient_fee()if k=='B' else F()
    def now(z):
        a=nonJ/2+z/4
        return min((a+root(a*a+jv))**2,2*jv-j2+fee+4*a*a)
    clips=(16,12,10,8)
    m=10**19
    blocks=[]
    for i,k0 in enumerate(clips):
        r=i+1
        a,b,c=3*(r**4-i**4)*m,16*(r**3-i**3)*ceil(root(F(2))*m),48*(r*r-i*i)*m
        U=[]
        for l in range(I):
            d=ceil(m*A*root((1-F(l,I)**4)/F('14.827'))/k0)
            f=ceil(m*regular*(l+1)/I)
            U.append((a*f*f+b*f*d+c*d*d,2*a*f+b*d))
        blocks.append((k0,a,U))
    def price(j):
        d2=B*(J-j)/J
        v=ceil(m*root(T*d2/4))
        p=0
        for k0,a,U in blocks:
            s=k0*v
            p+=max(f+t*s for f,t in U)+a*s*s
        plus=F(p,3*256*m**3)
        minus=regular**2+F(4,3)*root(2*d2)*regular+d2
        current=now(root((j+1)*B/J))
        return current+(plus+minus)/2,j,current,plus,minus
    rate,j,w,p,n=max(price(j)for j in range(J))
    tail=load('density_prefix_joint/checked')
    cost=T*F(tail['tail_rate'])
    main=T*rate*F(tail['JS_coefficient'])
    hi=F(out(main+cost))
    # Independent restarts only; lower rational for log 4, via the atanh series.
    log4=4*sum(F(1,(2*i+1)*3**(2*i+1))for i in range(50))
    assert rate<F(load('density_hist_cov/joint')[k]['four_JS_rate'])
    return dict(I=I,J=J,clips=clips,nonJ_rms=out(nonJ),Jv=out(jv),J2_lower=str(j2),gradient_charge=dec(fee,24),current_only=out(now(root(B))),
             worst_cell=j,current=out(w),hist_plus=out(p),hist_minus=out(n),four_JS_rate=out(rate),
             main=out(main),tail=out(cost),KL_upper=out(hi),necessary_restarts_20pct=ceil(F(3,5)*log4/hi))
def total():
    prev=load('density_tri_lag/movie')
    ans=prev['camera_KL_nats'];cost={}
    def diff(a,b):
        x,y=map(F,a);u,v=map(F,b)
        return [dec(x-v,32,True),dec(y-u,32)]
    for cam,d in ans.items():
        step=integrate(cam);cost[cam]=step
        prev_upper=F(d['I_0_ss'][1])
        d['I_0_ss'][1]=step['KL_upper']
        assert F(d['I_0_ss'][0])<F(step['KL_upper'])<prev_upper
        d['initial']=diff(d['I_0_ss'],d['I_0_start'])
        d['direct']=diff(d['I_0_ss'],d['I_h_start'])
    a,b=[list(map(F,ans[k]['I_0_ss']))for k in 'AB']
    return json.loads(json.dumps(dict(scope=prev['scope'],fees=cost,camera_KL_nats=ans,
         ss_contrast=ratio(a,b),prior_ss=prev['ss_contrast'],startup=prev['startup'],
         risk_with_earlier_comparisons_only=prev['risk_with_earlier_comparisons_only'],
         new_draws=0,gate_D=False,reopen=False,confirmation=False,status='INCONCLUSIVE')))
if __name__=='__main__':
    z=total()
    print(json.dumps(z,indent=1))
    if (base/'movie.json').exists():assert z==load('density_hidden_stein/movie')
