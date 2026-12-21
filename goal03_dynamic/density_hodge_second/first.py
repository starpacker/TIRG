"""First explicit C=D-U and antisymmetric H. Norm of H is full Frobenius."""
from forms import *
import mass,four
sig=F(read('density_mark_center/mass_checked')['sigma'])
def transfer(data):
    v2,v4,v8=data
    m2=v2+sig*ur(v4-v2*v2)
    m4=v4+sig*ur(v8-v4*v4)
    return dict(gaussian2=fmt(v2),gaussian4=fmt(v4),gaussian8=fmt(v8),
                mu2=fmt(m2),mu4=fmt(m4),L2=fmt(ur(m2)),L4=fmt(ur(ur(m4))))
def hodge():
    A=Counter();B=Counter()
    for k in vectors:
        for a,b in hd.pairs(k):
            A[b]+=hd.h(a,k)**2/hd.q[b]
            B[k]+=hd.h(a,k)**2/hd.q[b]
    assert not A[hd.O] and all(A[i]==A[neg(i)] for i in vectors)
    cumulant=[F()]+[2**(j-1)*fac(j-1)*sum(x**j for x in A.values()) for j in range(1,5)]
    m=[F(1)]
    for n in range(4):
        m.append(sum(comb(n,j)*cumulant[j+1]*m[n-j] for j in range(n+1)))
    obj=transfer((m[1],m[2],m[4]))
    g4=F(read('hodge_flow/checked')['g4'])
    assert g4<=3*sum(x*x for x in B.values())
    var=40*max(A.values())*max(B.values())*g4
    value=(g4+sig*ur(var))/2
    return dict(**obj,op_L4=fmt(ur(ur(value))),op_mu4=fmt(value),
                trace_var=fmt(var),A_max=fmt(max(A.values())),B_max=fmt(max(B.values())))
def explicit():
    acc=[[Counter()for _ in range(d+1)] for d in range(4)]
    N=Counter()
    for W,size in reps():
        d=len(W)-1
        if d>3:continue
        b=[hd.e0,hd.e1,hd.sym(tuple(sorted(hd.K[x]for x in W))) if d==2 else F(),F(-1,6)][d]
        den=prod(hd.q[i]for i in W)
        for a in set(W):
            s=list(W);s.remove(a)
            u=F(fac(d)*size,mass.multi(tuple(s)))*hd.q[a]*b*b/den
            for l,p,t in mass.hist(tuple(s)):
                N[p]=mass.orbits(p)
                acc[d][l][p]+=u*t/(12*N[p])
    v2=sum(fac(d)*s[0][hd.O] for d,s in enumerate(acc))
    y=four.fourth(acc,N)
    assert y[0]>=v2*v2
    c=four.transfer(acc,four.transfer(acc,[ur(t)for t in y]))
    assert (1+sig*sig)*sum(y)**2<=sum(t*t for t in c)
    return transfer((v2,sum(y),sum(t*t for t in c)))
if __name__=='__main__':
    out=dict(C=explicit(),H=hodge())
    print(json.dumps(out,indent=1))
    p=here/'first.json'
    if '--store' in sys.argv:
        with p.open('x')as t:json.dump(out,t,indent=1);t.write('\n')
    else:assert out==json.loads(p.read_bytes())
