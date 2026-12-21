"""Directional backward certifier and interface. No random inputs.
price(B,kappa,arm,affine=True) returns a Fraction in physical units.
"""
from fractions import Fraction as F
from pathlib import Path
import runpy,json,sys,math,functools
here=Path(__file__).resolve().parent
parent=here.parent
prev=runpy.run_path(str(parent/'density_mh_prepcheck/verify.py'))
linear=runpy.run_path(str(parent/'density_mh_visible/support.py'))
R,C,K,up,angles,EX,RESP,source,A=(prev[k] for k in ['R','C','K','up','angles','EX','RESP','source','A'])
def ivq(x):return R(x.numerator)/x.denominator
@functools.lru_cache(None)
def tail(n,arm):
    d=json.loads((parent/'density_mh_visible/checked.json').read_bytes())
    m=[F(1)]+[F(d[arm]['gaussian'][str(i)])*10000**i for i in range(1,5)]
    a=(m[3]-m[1]*m[2])/(m[2]-m[1]**2)
    b=a*m[1]-m[2]
    p=lambda t:t*t-a*t+b
    s=F(n,10)
    assert s>a/2 and p(s)>0
    # Tangency p(t)^2 >= 2*p'(w)*p(w)*(t-s) for t>=s.
    rad=(4*s+a)**2-12*(2*a*s-b)
    w=(4*s+a+F(math.isqrt(10**28*rad.numerator//rad.denominator),10**14))/6
    assert w>s and p(w)>=2*(2*w-a)*(w-s)
    lam=2*(2*w-a)*p(w)
    sq=m[4]-a*m[3]+b*m[2]
    assert sq>0 and lam>0
    return F('2.74')*sq/(10000*lam)
def verify(row):
    u=R(row['u'])/10**8
    gb=R(row['complement'])/100
    gv=R(row['visible'])/100
    assert u>0 and gv>=gb>C
    m=[[R(i)/10**8 for i in a]for a in row['m']]
    cap=row['cap']
    bounds=row['qlimit']
    assert len(m)==48 and m[0]==[0,0] and len(cap)==64 and len(bounds)==16
    assert all(len(v)==2 and min(v)>0 for v in m[1:])
    assert all(len(v)==2 and all(type(x)==int and 20<=x<=55 for x in v)for v in cap)
    assert all(type(x)==int and x>0 for x in bounds)
    ga=C*(1+A/u)
    first=C*(A*A+A*u)
    plain=12000*C/(1-C/ga)
    tax=[[R(0),R(0)]for _ in range(2)]
    src=[R(0),R(0)]
    w=[R(0),R(0)]
    clock=R(0)
    for j in range(63,-1,-1):
        if j==47:w[0]+=ga
        if j<48:
            for i in (0,1):
                src[i]=max(src[i].b,(w[i]*(1+m[j][i])).b)
            if not j:break
            w=[w[i]*(1+1/m[j][i])for i in (0,1)]
        else:
            w[0]+=gb
        nxt=[]
        for i in (0,1):
            a,b=w[i],w[1-i]
            k=cap[j][i]
            c,s=angles[k]
            y=a*c+b*s-(gb if j>=48 and i==0 else R(0))
            if j>=48 and i==1:
                lim=bounds[j-48]
                y+=(gv-gb)*(R(lim)/100000)
                tx=max(tail(lim,arm)for arm in 'AB')
                clock+=RESP[j][i]*(gv-gb)*ivq(tx)/(y*y)
            assert y>0 and min(a,b)>=0
            c,s=angles[55]
            tax[int(j>=48)][i]+=RESP[j][i]*EX[k]*(a*s+b*c)/(32*y*y)
            nxt.append(y)
        w=nxt
    firstpen=tax[0][0]
    assert 1>4*C*firstpen/10**6
    tax[0][0]=firstpen/(1-4*C*firstpen/10**6)
    cost=sum(t*x for t,x in zip(src,source))
    subtotal=cost+sum(sum(t)for t in tax)+clock
    return dict(g_visible=row['visible'],g_complement=row['complement'],
                projection=up(C/(1-C/gv)),complement=up(C/(1-C/gb)),
                affine_micro=up(subtotal+first),plain_micro=up(subtotal+plain),
                source_micro=up(cost),direction_micro=up(clock),static_micro=[[up(t)for t in a]for a in tax])
def tables():
    return [verify(r)for r in json.loads((here/'trials.json').read_bytes())]
def weighted(B,kappa,arm,a,b,affine=True):
    # a,b are the squared-norm prices of P Z, (I-P) Z.
    assert arm in ('A','B') and min(B,kappa)>=0 and min(a,b)>0
    L,V,G,T=linear['inputs'](arm,affine)
    T=min(G,T)
    u=b*T/(a*(G-T)+b*T)
    x=[F(),b*V,b*B]
    y=[a*L,-b*V,B*(a/(1+kappa)-b)]
    line=linear['line']
    m=line(x+[G*b],y+[G*(a-b)],F(),u)
    if u<1:m=max(m,line(x+[F(),(G-T)*b],y+[T*a,-(G-T)*b],u,F(1)))
    return m*m
def bound(row,B,kappa,arm,affine=True):
    const=F(row['affine_micro' if affine else 'plain_micro'])/10**6
    return const+weighted(F(str(B)),F(str(kappa)),arm,F(row['projection']),F(row['complement']),affine)
@functools.lru_cache(None)
def checked():
    t=tables()
    assert t==json.loads((here/'prices.json').read_bytes())['rows']
    return t
def price(B,kappa,arm,affine=True):
    return min(bound(t,B,kappa,arm,affine)for t in checked())
if __name__=='__main__':
    assert __debug__
    data=dict(rows=tables(),K=up(K),law="H(.55), both signs of whole film, no augmentation by Tstar or labels")
    case={'B':'0.0001751','kappa':'4','diagnostic':True}
    for arm in 'AB':
        s=min(bound(t,case['B'],case['kappa'],arm)for t in data['rows'])
        case[f'{arm}_upper']=linear['fmt'](s)
    data['example']=case
    p=here/'prices.json'
    if p.exists():assert data==json.loads(p.read_bytes())
    elif '--save' in sys.argv:
        with p.open('x') as f:json.dump(data,f,indent=1);f.write('\n')
    if p.exists():
        for arm in 'AB':
            assert price(F(1751,10**7),F(4),arm)<=F(case[f'{arm}_upper'])
    print(case)
