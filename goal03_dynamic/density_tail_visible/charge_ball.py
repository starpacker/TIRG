"""Signed centered cubic tail and an orthogonality ball on the full stationary velocity."""
from moments_ou import *
from xmat import xs,ct
sys.path.insert(0,str(here.parent/'density_tail_transport'))
from charge import heat,trial,check_js,display
from functools import cache
sigma=F(load('density_mark_center/mass_checked')['sigma'])
net=load('density_tail_visible/network')
def moment(n,z):
    def mu(j,sign):
        if j<2:return F(1-j)
        return F(net[str(j)]['central'][int(sign>0)])
    return sum(comb(n,j)*(-z)**(n-j)*mu(j,(-z)**(n-j))for j in range(n+1))
def law(z,t):
    fourth=moment(4,z-t)
    E=27*fourth/(256*t)
    D=moment(6,z)
    assert E>0 and E*E*(1+sigma*sigma)<D
    return E+sigma*upper_root(D-E*E)
def residue():
    B,N=xs()
    mass=ct.four.fourth(B,N)
    d=load('density_hodge_product/checked')
    assert [ct.fmt(x,27)for x in mass[1:]]==d['variance']
    u=ct.four.transfer(B,[ct.ur(t)for t in mass])
    g6=sum(x*x for x in u)
    mu3=upper_root(sum(mass)*F(d['gaussian2']))+sigma*upper_root(g6)
    rates=dict(A=((F(d['Q'])+F(d['PK']))/2)**2,P=F(load('density_hodge_second/checked')['P']['mu4']),X=mu3/8)
    return rates,dict(gamma_X6=text(g6),mu_X3=text(mu3),**{k:text(v)for k,v in rates.items()})
def dual(s,m,e,k,j,l):
    if not s:return F()
    h=s*l/(l-s)
    # proposal for a three-way Cauchy split
    t=1.
    for _ in range(50):
        w=(t/(3*float(e)))**.4
        for _ in range(4):w=(t/(3*float(e)*(float(m)+w)**.5))**.5
        x=(float(m)+w)**.5;y=(t/(2*float(k)))**(1/3);z=(2*t/(3*float(j)))**.5
        t=float(h)*(x+y+z)
    X,Y,Z=(F(ceil(v*10**12),10**12)for v in (x,y,z))
    assert min(X,Y,Z)>0
    p,b,c=(h*(X+Y+Z)/v for v in (X,Y,Z))
    return p*m+2*p*upper_root(p/(3*e))/3+b*b/(4*k)+4*c**3/(27*j*j)
def certify(r,J,lower,upper,z,t,e,k,j,l,C):
    assert 0<r<1 and t>0 and l>1 and min(e,k,j,C)>0
    gap=check_js(r,J,lower,upper)
    m=F(load('density_prefix/flux')['mean'])+z
    @cache
    def price(s):return dual(s,m,e,k,j,l)
    nodes=[];slacks=[]
    def test(a,b,d):
        w=trial(r,(a+b)/2)
        v=125*w*w
        slack=C-heat(r,w)+min(v*a-price(a),v*b-price(b))
        if slack>0:
            nodes.append([str(a),str(b),str(w)])
            slacks.append(slack)
            return
        assert d<35,(float(r),float(a),float(slack))
        test(a,(a+b)/2,d+1)
        test((a+b)/2,b,d+1)
    test(F(),F(1),0)
    W=law(z,t)
    fees=dict(A=l*rates['A'],P=k*rates['P'],X=j*rates['X'],U=e*W,constant=C)
    rate=sum(fees.values())
    return dict(JS_factor=text(J),tail_rate=text(rate),moment=text(W),js_gap=gap,
                fees={a:text(x)for a,x in fees.items()},min_slack=display(min(slacks),False),
                pieces=len(nodes),slopes=nodes)
cases=[
('.32','1.034248','.5324','.53244','.21','.37','.00104','.385','5.57','1.83','.0000297'),
('.34','1.040166','.57739','.57742','.35','.40','.000935','.323','5.09','1.91','.0000258'),
('.37','1.050451','.64662','.64666','.44','.44','.000747','.272','4.89','2.05','.0000075'),
('.39','1.058372','.69355','.69358','.47','.46','.000646','.249','4.80','2.15','.00000278'),
('.30','1.028998','.48856','.48858','.12','.37','.001216','.463','5.820','1.74','.000057'),
('.33','1.03713','.5547','.5548','.25','.38','.000965','.352','5.37','1.87','.0000206'),
('.35','1.043396','.60027','.60030','.4','.42','.000873','.303','4.99','1.96','.0000198'),
('.36','1.046822','.62335','.62338','.4','.42','.0008','.286','4.96','2.01','.0000102'),
('.38','1.054298','.67003','.67007','.45','.45','.000694','.259','4.85','2.10','.0000043'),
('.40','1.06270','.7170','.7171','.48','.46','.000605','.239','4.75','2.2','.0000017'),
('.44','1.082644','.81052','.81056','.52','.49','.000477','.207','4.5','2.41','.00000022')]
if __name__=='__main__':
    rates,info=residue()
    print(info)
    out={}
    for row in sorted(cases):
        res=certify(*map(F,row))
        print(row[0],res['tail_rate'],res['pieces'],res['min_slack'])
        out[row[0]]=res
    out['residual']=info
    f=here/'checked.json'
    if '--write'in sys.argv:
        with f.open('x')as fp:json.dump(out,fp,indent=1);fp.write('\n')
    else:assert json.loads(f.read_bytes())==out
