"""Fourth-order circular moment estimates at each terminal coefficient, with a single conditional cost."""
from prepare import *
sys.path.insert(0,str(here.parent/'density_peak'))
import join
pr=join.pr
assert pr.basepath==here.parent/'density_five'
@cache
def times(i,j):
    return [(i+j-2*l,comb(i,l)*comb(j,l)*fac(l))for l in range(min(i,j)+1)]
def fourth(vec):
    v={d:int(pr.root(x/(2*fac(d)))*pr.grid) for d,x in vec.items() if x}
    z=Counter()
    for i,y in v.items():
        for j,x in v.items():
            if j>i:continue
            c=y*x*(2 if j<i else 1)
            for d,t in times(i,j):z[d]+=c*t
    return pr.root(F(8,3*pr.grid**4)*sum(x*x*fac(d) for d,x in z.items()),4)
@cache
def interp(p):
    assert p>=2
    if p>=4:return F(1),F(0),(p-1)/3
    th=2-4/p
    a,b=th.numerator,th.denominator
    return th,pr.root(F(3)**a,b),pr.root(F(1,3)**(b-a),b)
def terminal(data,p):
    th,s,r=interp(p)
    M=max(data)
    lo=[s**n for n in range(M+1)]
    hi=[r**n for n in range(M+1)]
    vals=[]
    for j in range(33):
        if th<1:
            a=root(sum(lo[d]*v[j] for d,v in data.items()))
            if th==0:
                vals.append(a);continue
        b=fourth({d:hi[d]*v[j]for d,v in data.items()})
        if th==1:vals.append(b)
        else:vals.append(pr.root(a**(th.denominator-th.numerator)*b**th.numerator,th.denominator))
    return sum(vals)/33
def records():
    old=read('density_peak/checked')['proposal']['pieces']
    src=read('density_nine/packet')
    table=join.both.tables()
    for a,b in zip(table,src['pieces'],strict=True):
        assert a[0]==b[0];a[1].extend(b[1])
    mats={(r['early'][0],tuple(r['early'][1])):r for r in read('density_peak/matrices')}
    pr.factor=join.cn
    for (tag,rows),(q,cost) in zip(table,old,strict=True):
        assert tag==q
        i,w,j=tag
        e=tuple(map(tuple,w))
        raw=mats[i,tuple(z for z,t in e)]
        X=pr.norms(raw,rows)
        yield i,e,j,X,cost

def fresh():
    program=read('density_multiplier_t/inputs')
    U=read('density_propagate/checked')['U']
    units=[Counter() for _ in range(4)]
    ledger=[]
    for i,e,j,data,cost in records():
        typ=pr.K.index(i)
        H=program['moments'][str(modes[typ])]
        plans=[]
        for rate,(z,l) in cost:
            plans.append((F(z),l))
        plans.append((F(3,8),32))
        assert plans[0][0]==F(1,2) and plans[1][0]==F(1,4)
        entry=[]
        for m,(z,l) in enumerate(plans):
            gamma=F(1)
            if m>=2:
                s=1/(F(1,2)-z)
                assert s.denominator==1 and s>=4
                gamma=F((H if m==3 else U[typ])[str(s)])
            A=z-F(len(e),l)
            base=gamma*pr.shifts(i,e,j,z,l)
            raw=base*terminal(data,1/A)
            if m<3:raw=min(raw,F(cost[m][0]))
            units[m][typ]+=F(up(raw))
            entry.append(up(raw))
        ledger.append([[i,e,j],entry])
    return dict(units=[[up(z[i])for i in range(3)]for z in units],pieces=ledger)
def price(x):
    program=read('density_multiplier_t/inputs')
    U=read('density_propagate/checked')['U']
    H=[program['moments'][str(k)]for k in modes]
    sig,E,Z,M=pr.rate_bounds(144)
    assert F(read('density_high/summary')['bands']['144']['sigma'])>=sig
    A,T,V,G=[list(map(F,z))for z in x['units']]
    nabla=pr.mark([A,T,V],144)['nabla']
    cost=F(program['tau'])*root(sum((a*a+sig*t*t)/d for a,t,d in zip(A,T,[6,24,12])))
    g=sig*sum(G)+sum(a*F(p['2'])for a,p in zip(A,H))
    u=sig*sum(V)+sum(a*F(p['2'])for a,p in zip(A,U))
    return {k:up(v) for k,v in dict(nabla=nabla,T_ball=cost/2,T_center=g/2,U=u,total=nabla+(cost+g)/2+u).items()}
if __name__=='__main__':
    x=fresh()
    x['result']=price(x)
    print(json.dumps(x['result'],indent=1))
    print(x['units'])
    record('checked',x)
