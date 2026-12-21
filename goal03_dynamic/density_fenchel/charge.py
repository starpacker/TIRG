"""Signed union with independent unknown leftovers included in the same stationary inequality."""
from pathlib import Path
import sys,json
here_charge=Path(__file__).resolve().parent
sys.path.insert(0,str(here_charge.parent/'density_union'))
from form import *
from scipy.optimize import minimize
from math import ceil
assert __debug__
def upward(v):
    n=ceil(v*10**20);x=str(abs(n)).zfill(21)
    return ('-' if n<0 else '')+x[:-20]+'.'+x[-20:]
def downward(v):return upward(-v).lstrip('-') if v>=0 else '-'+upward(-v)
def degree(rate):
    d=rate*pow(1487,-1,4500)%4500
    assert 1<=d<=14 and rate>=1487*d
    return d
def proxy(rate):
    lam=F(rate,500)
    return lam/diag(rate)**2 if lam>144 else F()
def power_matrices():
    # Each M_n controls sum lambda*S^2/d'^2 on positive frequencies
    # plus l^2/alpha^2 sum R^2/lambda on negative frequencies.
    matrices={i:np.zeros((6,6),dtype=object) for i in range(6,11)}
    width={i:F()for i in matrices}
    def pairs():
        return [0,3]
    for key,vals in read('density_adjoint4/fixed')['hist'].items():
        n=int(key);M=matrices[n]
        for j,_,u in vals:
            rate=1487*n+4500*j
            q=F(u,10**24)
            if rate<72000:M[2,2]+=q*500/(rate*alpha**2)
            else:
                for a in pairs():
                    for b in pairs():M[a,b]+=q*proxy(rate)
    t=read('density_reprice/cross')
    for rate,_,v in t['histogram']:
        n=degree(rate)
        if n in matrices:matrices[n][5,5]+=F(v,t['grid']**2)*proxy(rate)
    a=read('density_union/join')
    for rate,v,e in a['cross']:
        n=degree(rate)
        if n in matrices:
            assert n<=8
            M=matrices[n]
            for j in pairs():
                M[j,5]+=F(v,a['unit'])*proxy(rate)
                M[5,j]=M[j,5]
            width[n]+=F(e,a['unit'])*proxy(rate)
    m=read('density_spectrum/match')
    for rate,v,e in m['mixed']:
        n=degree(rate);assert n in (9,10)
        matrices[n][5,5]+=2*F(v+e,m['unit'])*proxy(rate)
    for n,(total,lams,e)in powers().items():
        prices=[proxy(int(lam*500))for lam in lams]
        matrices[n][5,5]+=sum(v*q for v,q in zip(total,prices))+e*max(x*q for x,q in zip(lams,prices))
    old=read('density_budget/checked')['after_returns']['negative']
    ph=read('density_signed_check/bound18')['bounds']
    cost={n:F(old[n-5]) if n<9 else F(ph[str(n)]['tail_norm']) for n in matrices}
    return matrices,width,cost
def assemble():
    data=read('density_extra_freq/forms')
    inv=read('density_fenchel/correction')
    co=read('density_fenchel/compact')
    compact,er=([[F(y,co['grid'])for y in co[key]]for key in ('centers','widths')])
    D=direct()
    low=read('density_union/join')
    lowcross,lowerr=cross([(r,v,e)for r,v,e in low['cross']if r<72000],low['unit'])
    V=np.zeros((6,6),dtype=object)
    V[:5,:5]=[[F(q)for q in row]for row in data['matrix']]
    V[5,5]=D['AA']+D['ZZ']+D['ZZ_error']+2*(D['AZ']+D['AZ_error'])
    V[5,:5]=[D['RA'],0,lowcross,D['RA']+compact[1],compact[2]]
    V[:5,5]=V[5,:5]
    shift_errors=np.asarray([D['RA_error'],0,lowerr,D['RA_error']+er[1],er[2]],dtype=object)
    W=np.array([[F(i,inv['grid'])for i in z]for z in inv['matrix']],dtype=object)
    B=np.vstack((np.eye(6,dtype=object),np.eye(6,dtype=object)[[5,5]]))
    M=B.T@W@B
    assert M.shape==(6,6) and np.array_equal(M,M.T)
    residuals=np.asarray([F(y)for y in inv['residuals']],dtype=object)@B
    residuals[5]+=D['dA']+D['dZ']
    floor=F(1,4096)-F(s.exact['row_max'],s.exact['denominator'])
    assert floor>F(1,8192)
    residuals*=root(1/floor)
    assert np.all(residuals>=0) and np.all(shift_errors>=0)
    return V,M,residuals,shift_errors,compact[0],er[0],*power_matrices()
def trial(data,side):
    V,M,eps,w,g,ge,P,U,N=data
    F0=np.array(V+M,dtype=float)
    H={i:np.array(x,dtype=float)for i,x in P.items()}
    f0=np.array([1.,-.49,-.09,-.093,.083,side*.34])
    def grad(z):
        v=np.r_[1.,z]
        t=abs(v[-1])
        value=v@F0@v/t
        dy=2*F0@v/t
        dy[-1]-=side*value/t
        for i,m in H.items():
            y=m@v
            n=float(N[i]);r=max(v@y,1.e-50)**.5
            value+=2*n*r+t*n*n/float(alpha)
            dy+=2*n*y/r
            dy[-1]+=side*n*n/float(alpha)
        return value,dy[1:]
    fit=minimize(grad,f0[1:],method='BFGS',jac=True,tol=1.e-10)
    return [round(float(x)*10**12) for x in fit.x]
def price(data,side,parameters):
    V,M,eps,w,g,ge,P,U,N=data
    assert len(parameters)==5 and all(type(z)==int for z in parameters)
    h=np.array([F(1)]+[F(z,10**12)for z in parameters],dtype=object)
    t=abs(h[-1])
    assert t*side==h[-1] and t>0
    err=np.abs(h)@eps
    direct0=h@V@h
    direct_width=2*t*(np.abs(h[:5])@w)
    inverse=(root(h@M@h)+err)**2
    base=direct0+direct_width+inverse
    bill=F();pieces={}
    for i,m in P.items():
        power=h@m@h+2*t*abs(1+h[3])*U[i]
        cost=2*t*N[i]*root(power)+t*t*N[i]**2/alpha
        bill+=cost
        pieces[str(i)]=dict(power=upward(power),negative=upward(N[i]),charge=upward(cost/(4*k*t)))
    value=g+side*((base+bill)/(4*k*t)+ge)
    proof=dict(side=side,parameters=parameters,direct=upward(direct0),direct_width=upward(direct_width),inverse=upward(inverse),
        residual=upward(err),base=upward(base/(4*k*t)),charge=upward(bill/(4*k*t)),terms=pieces,
        objective=upward(value)if side>0 else downward(value))
    return value,proof
def ledger():
    data=assemble()
    refpath=here_charge/'checked.json'
    choose='--write'in sys.argv
    if not choose:old=json.loads(refpath.read_bytes())
    xs={}
    for side,tag in [(-1,'lower'),(1,'upper')]:
        coef=trial(data,side)if choose else old[tag]['parameters']
        _,xs[tag]=price(data,side,coef)
    tiny=F(read('density_budget/checked')['after_returns']['negative'][0])*root(F(read('density_outer/combined')['normalization']['energy']))
    spread=tiny+F(read('density_reprice/checked')['amplitude_error'])+F(read('density_current_delta/account2')['history'])
    base=list(map(F,read('density_cycle/lower')['combined_center']))
    start=F(xs['lower']['objective'])+base[0]-spread
    stop=F(xs['upper']['objective'])+base[1]+spread
    caps=read('signed_caps/checked')
    credit=F(read('free_mean/account')['six_zero_dynamic_upper'])
    baseline={j:(F(r['partial_lower'])+credit)*10**6 for j,r in {'359':caps['ordinary'],**caps['additional']}.items()}
    out=dict(**xs,remaining_1_to_5=upward(tiny),external_charge=upward(spread),
             increment=[downward(start),upward(stop)],partial={j:downward(x+start)for j,x in baseline.items()},
             unpriced='histories with fewer than five ordinary uniform slots',full_sign=None,reopen=False,gate_D=False)
    if choose:
        with refpath.open('x',encoding='ascii')as f:json.dump(out,f,indent=1);f.write('\n')
    else:assert out==old
    return out
if __name__=='__main__':print(json.dumps(ledger(),indent=1))
