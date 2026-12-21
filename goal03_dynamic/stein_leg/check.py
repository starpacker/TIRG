"""Single-pair generator tests for the fixed Stein coupling. No trajectory input."""
from terms import *
from goal03_dynamic.stein_diss.price import maximum,exc
from goal03_dynamic.coupling.products import power
from math import comb,sqrt
from itertools import product
records=read('stein_leg/terms')
base=records['transfer']
coeff=records['coefficients']
src=read('stein/signed')['bounds']
op=read('stein_op/checked')['order']
orders=range(2,29,2)


@cache
def rad(p):
    # Retain T V^2, where V is the length of the entire nonzero displacement.
    H=F(base[str(p)]['root']['H'])
    beta=F(base[str(p)]['root']['beta'])
    h=H/50
    c=1-F('.03058')*H-F('.0486')/(1-beta)
    eta=1-h*h/c
    assert c>0 and eta>0
    a=src[str(p)]
    s=min(F(a['op']),F(op[str(p)]['op']),F(src['4']['op']) if p==2 else F(10))
    C=F(a['HS'])**2+(p-2)*s*s+F('.1944')*exc(p,H)/beta
    return F(out(maximum(p,eta,C)/c))


@cache
def old(p):
    return F(base[str(p)]['0']['upper'])


@cache
def pw(x,t):
    return power(F(x),F(t),10**22)


def gmoment(w):
    # Orbits {j,-j} carry the mean of the two signed weights per real direction.
    weights=[(w.get(i,0)+w.get(neg(i),0))/(2*q(i)) for i in S]
    moment=[F(1)]
    cumulant=[]
    for j in range(1,15):
        cumulant.append(2**(j-1)*factorial(j-1)*sum(x**j for x in weights))
        moment.append(sum(comb(j-1,k)*moment[j-1-k]*cumulant[k] for k in range(j)))
    return {2*j:root(x,2*j) for j,x in enumerate(moment) if j}


@cache
def prepare(k):
    i=reps[k]
    V=modes(i)
    df={name:{int(p):F(x) for p,x in table.items()} for name,table in coeff[str(k)].items()}
    for w in (0,1):
        df['g'+str(w)]=gmoment({sub(i,v):F(1,K(v)**w) for v in V if sub(i,v) in st})
    df['a']={2*j:root(F(factorial(j),q(i)**j),2*j) for j in range(1,15)}
    for w in (0,1,2):
        # Hermitian dilation of the complex symmetric matrix
        # G_{i-j-l}/(K_j K_l)^(w/4). Its two variance blocks are diagonal.
        var=[sum(pw(F(1,K(u)*K(v)),F(w,2))/q(sub(i,add(u,v)))
                 for u in V if sub(i,add(u,v)) in st) for v in V]
        raw={2*j:root(prod(range(1,2*j,2))*max(var)**(j-2)*2*sum(x*x for x in var),2*j)
             for j in range(2,15)}
        df['op'+str(w)]=raw
    allow=[(K(u),K(v)) for u,v in pairs[i] if u in V and v in V]
    idx={v:K(v) for v in V}
    constants={}
    for w in [1,2]:
        r=max(sum(pw(F(1,idx[u]*idx[v]),F(w,2))
                  for u,v in row if u in idx and v in idx) for row in pairs.values())
        constants[w]=root(r,2)/6
    # (power of |W0|, power of ||V_perp||, power of sqrt(T_V), random key, factor)
    terms={
        'zero':[(1,0,0,'zero',1)],
        'D':[(0,1-w,w,'D'+str(w),1) for w in [0,1]],
        'a':[(2,0,0,'a',F(1,2))],
        'g':[(1,1-w,w,'g'+str(w),1) for w in [0,1]],
        'op':[(0,2-w,w,'op'+str(w),F(1,2)) for w in [0,1,2]],
        'b':[(0,2-w,w,'',max(abs(-b/2+F(u+v-k,100))*pw(F(1,u*v),F(w,4))
                              for u,v in allow)) for w in [0,1,2]],
        'c':[(1,2-w,w,'',max(pw(F(1,u*v),F(w,4)) for u,v in allow)/2) for w in [0,1,2]],
        'e':[(0,3-w,w,'',constants[w]) for w in [1,2]]
    }
    return terms,df


def am(t,u):
    assert min(t,u)>=0
    return pw(t/(t+u),t/2)*pw(u/(t+u),u/2) if min(t,u)>0 else F(1)


def cand(h,a,b0,c,E):
    for x in {F(0),min(F(h-1,2),E),min(F(h-1,2),E/2),max(0,E-F(c,2))}:
        for y in {F(0),min(F(c,2),E-x)}:
            if min(x,y)<0:continue
            z=E-x-y
            if min(z,h-1-2*x,c-2*y,b0+c-2*y-2*z)<0:continue
            for nv in [2,4]:
                if h-1+b0+c>=nv*E:
                    yield x,y,z,nv


def score(k,h,a,b0,c,R,E,pick,trial=False):
    x,y,z,nv=pick
    B=old(R) if nv==2 else rad(R)
    if trial:
        x,y,z,E,B=map(float,(x,y,z,E,B))
        def ang(t,u):
            return (t/(t+u))**(t/2)*(u/(t+u))**(u/2) if min(t,u)>1e-10 else 1.
        return (9**(c-2*y)*B**E/(n[k]*k/2)**x/9**z *
                ang(h-1-2*x,b0+c-2*y-2*z)*ang(a,h-1+b0+c-nv*E))
    assert x+y+z==E and min(x,y,z,c-2*y)>=0
    return (pw(9,c-2*y)*pw(B,E)*pw(F(2,k*n[k]),x)*pw(F(1,9),z)*
            am(h-1-2*x,b0+c-2*y-2*z)*am(F(a),h-1+b0+c-nv*E))


@cache
def bestdir(k,h,a,b0,c,R):
    E=F(h-1+a+b0+c,R)
    choices=list(cand(h,a,b0,c,E))
    if not choices:return None
    pick=min(choices,key=lambda x:score(k,h,a,b0,c,R,E,x,True))
    return pick,score(k,h,a,b0,c,R,E,pick)


def table(p,k):
    terms,df=prepare(k)
    costs={}
    for name,rows in terms.items():
        costs[name]=[]
        for a,b0,c,t,d in rows:
            for h in range(1,p+1):
                best=None
                for R in orders:
                    theta=F(h,p)-F(h-1+a+b0+c,R)
                    if theta<0:continue
                    q=0
                    if t:
                        opts=[j for j in df[t] if F(1,j)<=theta]
                        if not opts:continue
                        q=min(opts,key=lambda j:df[t][j])
                    res=bestdir(k,h,a,b0,c,R)
                    if res is None:continue
                    (x,y,z,nv),val=res
                    price=root(F(2),2)*d*(df[t][q] if q else 1)*val
                    if best is None or price<best[0]:
                        best=(price,h,[a,b0,c,t,R,q,str(x),str(y),str(z),nv])
                if best:costs[name].append(best)
        assert costs[name]
    costs['noise']=[(2*(p-1)*(df['row'][p]/F('1.539'))**2,2,[])]
    return costs


def check(p,k):
    costs=table(p,k)
    lam=1+k-(F('.0032')*k*k if k<45 else F())
    # All h strictly positive. If the divided drift at u is less than lambda
    # then a larger moment would violate the same inequality.
    a=F(); b1=F(5)
    for _ in range(45):
        z=(a+b1)/2
        if sum(min(x/z**h for x,h,_ in v) for v in costs.values())<=lam:b1=z
        else:a=z
    choices={}
    for t,values in costs.items():
        x,h,tag=min(values,key=lambda v:v[0]/b1**v[1])
        choices[t]=dict(h=h,choice=tag,part=out(x/b1**h))
    assert sum(F(v['part']) for v in choices.values())<=lam
    assert b1>0
    price=root(b1*b1/2,2)
    normal=n[k]*k*2**(p//2-1)
    prior=root(old(p)/normal,p)
    current=root(rad(p)/normal,p)
    return dict(prior=out(prior),radial=out(current),direct=out(price),
                upper=out(min(prior,current,price)),pair_test=str(b1),rows=choices)


def report():
    return {'TV2':{p:out(rad(p)) for p in orders},
            'leg':{k:{p:check(p,k) for p in [4,6,8,10,12,14]} for k in n}}


if __name__=='__main__':
    print(json.dumps(report(),indent=2))
