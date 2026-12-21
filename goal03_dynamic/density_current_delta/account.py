"""Historical price and signed low-source price under the same E,sigma,J,N."""
from budget import *
read=s.read
up=s.up
root=s.sqrt
def floorstr(x):
    n=x*10**18//1
    return ('-'if n<0 else '')+str(abs(n)//10**18)+'.'+str(abs(n)%10**18).zfill(18)
def data():
    x=read('density_outer/combined')
    y=x['normalization']
    jmin=F(read('density_outer/credit')['credit'])
    assert jmin==F(y['constant'])>0
    budgets={F(int(k),100):F(v)for k,v in y['budgets'].items()}
    budgets.update({F(int(k),100):F(z['budget'])for k,z in read('density_small_k/checked').items()})
    return x,jmin,F(y['sigma']),budgets
def constants():
    p=read('density_multiplier_t/inputs')
    G2=F(read('hodge_force/checked')['i_(D-U) H']['total_energy_upper'])
    std=root(F(p['variance']))
    A,T,V,G=[list(map(F,q)) for q in read('density_multiplier_t/checked')['units']]
    weights=list(zip(A,T,[6,24,12],[9,45,18]))
    dual=sum(a*a/(d*s.h.xi[k]) for a,t,d,k in weights)
    M=[F(p['moments'][str(k)]['2'])for k in [(0,0,1),(0,1,2),(0,1,1)]]
    def ball(x):
        tau=root(G2+x*std)
        S=root(sum((a*a+x*t*t)/d for a,t,d,k in weights))
        return tau*S/2,(x*sum(G)+sum(a*b for a,b in zip(A,M)))/2
    return dual,ball
def anchors():
    low=read('density_reprice/checked')
    caps=read('signed_caps/checked')
    credit=F(read('free_mean/account')['six_zero_dynamic_upper'])
    return {k:(F(v['partial_lower'])+credit)*10**6+F(low['center_lo'])-F(low['r6'])
        for k,v in {'359':caps['ordinary'],**caps['additional']}.items()}
def joint(n=1200):
    x,jmin,sig,B=data()
    dual,ball=constants()
    price=get('price')
    M=F(price['J_plus_coefficient_N']);a=F(price['coefficient'])
    N=(M-jmin)/a
    y0,y1=ball(sig)
    fee=root(dual*N)
    h=fee+y0+y1
    A={};Y=F(x['metric'])
    for key in ['old','combined']:
        g=x[key]
        c=F(g['a_lower'])
        A[key]=((c-F(g['lower']))**2/Y,c-F(1,10**15)-F(g['defect']))
    worst={k:F()for k in A}
    cell={}
    r=F('1.1')
    for i in range(n):
        l=sig*i/n;v=sig*(i+1)/n
        cap=min(r*y/(1+k)+(r/(1+k)-1)*144*((v if k<=r-1 else l)**2-F('.02'))for k,y in B.items())
        Z=r*M+(r-1)*144*(v*v-F('.02'))
        assert 0<cap<Y and Z>0
        for key,(q,c)in A.items():
            z=dual/(r*a)
            peak=Z*q/(q+z)
            x0=min(cap,peak)
            q0=root(q*x0)+root((Z-x0)*z)
            q1=root(q*cap)+fee
            val=min(q0,q1)-c+sum(ball(v))
            if val>worst[key]:worst[key]=val;cell[key]=i
    return dict(unit='1e-6',sigma=up(sig),credit=str(jmin),N=up(N),joint_current=up(fee),T_ball=up(y0),
        T_center=up(y1),history=up(h),cells=n,peak_cell_0based=cell,
        upper={k:up(z)for k,z in worst.items()},partial={k:{j:floorstr(v-z)for j,v in anchors().items()}for k,z in worst.items()},
        full_sign=None,reopen=False,gate_D=False)
if __name__=='__main__':dump('account',joint())
