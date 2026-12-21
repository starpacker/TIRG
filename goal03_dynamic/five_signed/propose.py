"""LP proposal only. verify.py independently recomputes the price with rational coefficients."""
from verify import *
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
assert __debug__
def propose(detailed=False):
    a,b=basis_table(True)
    tariff=load('prepared')
    _,old=measure(b)
    s,data=collect(b)
    objective=[]
    bounds=[]
    def var(c,lo=0,hi=None):
        objective.append(float(c));bounds.append((lo,hi))
        return len(bounds)-1
    I=[];J=[];V=[];rhs=[]
    def row(t,ex,c=0.):
        for sign in [-1,1]:
            for j,z in ex:
                I.append(len(rhs));J.append(j);V.append(sign*z)
            I.append(len(rhs));J.append(t);V.append(-1)
            rhs.append(-sign*c)
    Y=defaultdict(list)
    S=defaultdict(list)
    pars={}
    for tag in sorted(b):
        if detailed:
            x={d:var(0,-2,3) for d in b[tag]}
            pars.update({(tag,d):j for d,j in x.items()})
            co={d:g.coeff(ar) for d,ar in b[tag].items()}
            for j in range(g.N+1):
                w=var(float(tariff['old'][str(tag[-1])])/(g.N+1))
                for d,v in co.items():
                    row(w,[(x[d],-float(v[j])*1e6)],float(v[j])*1e6)
        else:
            pars[tag]=var(-1e6*float(old[tag]*F(tariff['old'][str(tag[-1])])),0,1)
            x={d:pars[tag] for d in b[tag]}
        sp,y=collect({tag:b[tag]})
        for (k,i),rr in sp.items():
            for d,t in rr.items():
                S[k,i,d].append((x[d],1e6*float(midpoint(enclose(t)))))
        for key,rr in y.items():
            for d,ar in rr.items():
                coeffs=[0]*(g.N+1)
                for (t,z,l),v in ar.items():
                    u=g.down(v)*g.exp0(t)
                    for j,c in enumerate(g.basis(z,l)):coeffs[j]+=u*c
                for j,v in enumerate(coeffs):
                    Y[key,d,j].append((x[d],1e9*v/g.den))
    for tag,rr in data.items():
        charge=sum(map(F,tariff['fresh'][str(tag[-1])].values()))
        for j in range(g.N+1):
            z=var(charge/(1000*(g.N+1)))
            for d in rr:row(z,Y[tag,d,j])
    L={}
    rel=defaultdict(list)
    con=defaultdict(list)
    for (k,i),rr in sorted(s.items()):
        p=tariff['projection'][str((k,i))]
        fw=var(F(p['forward']))
        rv=var(F(p['reverse']))
        for d in sorted(rr):
            v=L[k,i,d]=var(0,-500,500)
            row(fw,[(v,1)])
            row(rv,S[k,i,d]+[(v,-1)])
            rel[k,d].append((v,i/500))
            if p.get('delta')==d:
                con[tuple(sorted((k,i)))].append((v,float(p['contact'])))
    for k,rr in sbasis(a).items():
        p=next(tariff['projection'][str(key)] for key in sorted(s) if key[0]==k)
        z=var(F(p['common']))
        for d,cc in rr.items():row(z,rel[k,d],1e6*float(midpoint(cc)))
    for ex in con.values():row(var(1),ex)
    A=coo_matrix((V,(I,J)),shape=(len(rhs),len(bounds))).tocsr()
    res=linprog(np.array(objective),A_ub=A,b_ub=rhs,bounds=bounds,method='highs')
    assert res.success,res.message
    return dict(weights={str(t):str(F(round(res.x[i]*10**8),10**8)) for t,i in pars.items()},
                control={str(t):str(F(round(res.x[i]*10**8),10**14)) for t,i in L.items()})
if __name__=='__main__':print(json.dumps(propose('--detuning' in sys.argv),indent=1))
