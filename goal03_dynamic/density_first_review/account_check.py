"""Independent q, residual-current and scalar translated-ball calculation."""
from pathlib import Path
import json,sys
from decimal import Decimal as D,getcontext
from fractions import Fraction
getcontext().prec=64
root=Path(__file__).resolve().parent
def read(s):return json.loads((root.parent/(s+'.json')).read_bytes(),parse_float=D)
def num(x):
    x=Fraction(x)
    return D(x.numerator)/D(x.denominator)
def matrix_sum(data,g):
    return [[sum(m[i][j]for m in data)for j in range(3)]+[g[i]]for i in range(3)]
def near(a,b,tol='1e-11'):
    if isinstance(a,(tuple,list)):
        assert len(a)==len(b)
        for x,y in zip(a,b):near(x,y,tol)
    else:assert abs(D(a)-D(b))<D(tol),(a,b)
def rows3(data):
    return [[sum(v[j]for t,v in data.items()if t[0]==i)for j in range(3)]for i in 'acd']
def frame_caps():
    base=read('density_mark_project/cost')['OU']
    one=read('density_lag_onepair/checked')['budgets']['all']
    two=read('density_lag_two_end/higher')
    three=read('density_move_p/move')
    explicit=read('density_lag_three_high/response')
    g=[D(read('density_multiplier_t/inputs')['moments'][t]['2'])for t in ('(0, 0, 1)','(0, 1, 2)','(0, 1, 1)')]
    shortlist=[base['terms']['matrix'],one['matrix'],two['total']['matrix'],three['all']['matrix']]
    for t in shortlist:near([u[3]for u in t],g)
    near(rows3(two['rows']),[v[:3]for v in shortlist[2]])
    near(rows3({k:v['best']for k,v in three['rows'].items()}),[v[:3]for v in three['best']['matrix']])
    assert set(explicit['parts'])=={'end','latest','middle'}
    low=matrix_sum([v['matrix']for v in explicit['parts'].values()],g)
    near(low,explicit['all']['matrix'])
    near(matrix_sum([low,three['best']['matrix']],g),shortlist[3])
    return matrix_sum(shortlist,g)
def n_compose():
    c=read('density_exact_end/bounded')
    m=read('density_mark_project/move5')
    n=[D(x)for x in c['second']['caps']]
    guard=list(n)
    raw=read('density_full_drift/check')
    for j,G in enumerate(m['gram']):
        near(G[0][0],raw[str(6+j)]['neg2'][-1])
        guard[j]-=G[0][0].sqrt()
        assert D(0)<guard[j]<(D('.000239')if j==0 else D('.000138'))
        n[j]=sum(G[a][b]for a in range(2)for b in range(2)).sqrt()
    n[2]+=read('density_mark_project/raw5')['5']['negative']['8']
    base=read('density_mark_project/cost')['OU']
    near(n,base['negative'])
    shift=m['low']['after'][0]
    near(shift,base['shift'])
    low=m['low']['delta'][0]*(D('66.09756262592730')/D('2.974')).sqrt()
    near(low,base['low_residual'],'1e-23')
    return n,shift,low,guard[:2]
def translated(q,n):
    theta=1; b=D('.9')
    sys.path.insert(0,str(root.parent/'density_shared_cam'))
    import paired
    v,t,s=map(D,['-.27539634','-.08660706','.07228191'])
    old=num(paired.camera(*map(Fraction,(v,t,s))))
    a=read('density_joint_current/response')
    J=read('density_mark_center/camera')
    k=D('106.019363906016475')/288
    ell=1-D('.6075')-k
    p=D('.675')/ell
    low=a['completion'];z=list(map(num,low['series']))
    B=old+2*b*(num(a['Rz'])+num(low['Rz'])+z[4]+t*z[5]+s*z[6])+b*b*z[-1]
    center=[]
    for i in range(6,11):
        h={}
        for shell,l,u in J['hist'].get(str(i),[]):
            r=D('2.974')*i+9*shell
            if r>144:h[shell]=D(u)*r*(1+t)**2/(4*((k+ell)*r-144*k)**2*10**24)
        original=sum(h.values())
        w=original
        for m,j,v2,*cross in a['high']:
            if m!=i:continue
            term=num(cross[1])*(1+t) if cross else (h.get(j,D(0))*num(v2)).sqrt()
            w+=b*b*num(v2)+2*b*term
        lift=num(a['raising'].get(str(i),0))+num(low['raising'].get(str(i),0))
        h1=D(w).sqrt()+b*lift
        B+=h1*h1-original
        center.append(h1)
    projected=sum(x*y for x,y in zip(n,center))+(B*(sum(x*x for x in n)+q/p)).sqrt()
    near(projected,read('density_joint_current/checked')['profiles']['260']['total']) if q==260 else None
    near(B/p,read('density_joint_current/checked')['Ncam'],'1e-13')
    return B,center,projected
def calc():
    A,T,G,g=zip(*frame_caps())
    n,shift,move_error,guards=n_compose()
    sigma=D(read('density_mark_center/camera_checked')['sigma'])
    g2=D(read('hodge_force/checked')['i_(D-U) H']['total_energy_upper'])
    variance=D(read('density_multiplier_t/inputs')['variance'])
    tau=(g2+sigma*variance.sqrt()).sqrt()
    size=(6,24,12)
    q=sum(a*a*(k+D('2.974'))**2/(4*k*m)for a,k,m in zip(A,(9,45,18),size))
    radius=tau/2*sum((a*a+sigma*t*t)/m for a,t,m in zip(A,T,size)).sqrt()
    center=(sum(a*t for a,t in zip(A,g))+sigma*sum(G))/2
    _,_,test=translated(260,n)
    B,off,project=translated(q,n)
    old=read('density_exact_end/bounded')
    old_center=D(old['center'][0]);low=D(old['low_fee'])
    fees=low+move_error+project+radius+center
    delta=old_center+shift-fees
    raised=n.copy()
    raised[0]+=D('.000239');raised[1]+=D('.000138')
    extra=translated(q,raised)[2]-project
    return dict(old_six_seven_margins=guards,guarded_comparison=delta-extra,matrix=frame_caps(),n=n,sigma=sigma,tau=tau,q=q,offsets=off,radius2=B,
        projected=project,T_radius=radius,T_center=center,shift=shift,old_center=old_center,
        move_error=move_error,low_fee=low,total_charges=fees,diagnostic_lower=delta)
if __name__=='__main__':
    print(json.dumps(calc(),indent=1,default=lambda v:str(v)))
