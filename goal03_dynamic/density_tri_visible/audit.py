"""Independent oriented current source and inverse high-slot splitting."""
from proof import *
from itertools import combinations
sys.path.insert(0,str(here.parent/'density_phase_audit'))
import expand as ex
from math import factorial
assert ex.V==list(z.X)and list(ex.Q)==Q
def orient():
    # Derive U by subtracting the OU gradient, with no formula for the output vertex.
    def b(i,j):
        return -F('.412')-F('.18')*sum(x*y for x,y in zip(ex.V[i],ex.V[j]))
    u=defaultdict(list)
    for i,j in product(range(123),repeat=2):
        k=ex.idx.get(ex.add(ex.V[i],ex.V[j]))
        if k not in O:continue
        c=b(i,j)-(Q[k]*b(i,j)+Q[i]*b(122-k,j)+Q[j]*b(122-k,i))/(Q[i]+Q[j]+Q[k])
        if c:u[k].append((i,j,c))
    A=Counter();B=Counter()
    for k in O:
        for a,d,v in u[k]:
            if a not in O or d not in O:continue
            for p,q,w in u[122-k]:
                ok=p in O and q in O
                c=Counter({ex.least(bytes([a,d,p,q])):F(1)})
                for l,i in ((a,d),(d,a)):
                    for r,j in ((p,q),(q,p)):
                        if l+r==122:
                            c[ex.least(bytes([i,j]))]+=1/Q[l]
                            assert i+j==122
                            c[b'']+=1/(2*Q[l]*Q[i])
                for h,x in c.items():
                    A[h]+=v*w*x*(1 if ok else 2)
                    if ok:B[h]+=v*w*x
    return dict(P=A,J2=B)
def backward(H,duals,orb):
    # Reverse the 3->5, 4->5, 4->6 raises. All amplitudes use the
    # coefficient of one oriented input before multiplying by the output orbit size.
    e=f=0;seen=set()
    for d in ([3]if len(H)==6 else [2,3]):
        for P in combinations(H,d):
            if P in seen:continue
            seen.add(P)
            a=z.ix.get(sum(z.w[i]for i in P))
            if a is None:continue
            J=H
            for i in P:J=J.replace(bytes([i]),b'',1)
            m=1+J.count(a)
            X=bytes(sorted(J+bytes([a])))
            p,q=duals[X]
            y=-50000 if d==3 else 2*(z.q[P[0]]+z.q[P[1]]-z.q[a]-22087)
            v=y*m*6//prod(factorial(t)for t in Counter(P).values())
            e+=p*v;f+=q*v
    return e*orb,f*orb
def audit(src,data,A,B):
    assert orient()==src
    assert A.keys()==B.keys()
    duals={}
    one=Counter();two=Counter()
    for title,p,q in data:
        H=bytes.fromhex(title)
        for L in ex.orbit(H):
            assert L not in duals
            m=48//z.orbit(H)
            duals[L]=(m*p,m*q)
        for L,v in ex.column(H,4).items():
            one[L]+=p*v;two[L]+=q*v
    count=Counter();oriented=Counter()
    for H in A:
        n=len(H)
        images=ex.orbit(H)
        assert H==min(images)and z.orbit(H)==len(images)
        count[n]+=1;oriented[n]+=len(images)
        assert all(sum(ex.V[i][j]for i in H)==0 for j in range(3))
        if n<=4:
            assert one[H]*z.B==A[H] and two[H]*z.B==B[H]
        else:
            p,q=backward(H,duals,len(images))
            assert p*z.B==A[H]*(6*50000*48)
            assert q*z.B==B[H]*(6*50000*48)
    ans=dict(orbit=[count[i]for i in range(7)],oriented=[oriented[i]for i in range(7)])
    assert all(v==read('density_phase_audit/counts')[k][:7]for k,v in ans.items())
    print(ans,flush=True)
    if '--store'in sys.argv:
        with (here/'audit.json').open('x')as t:json.dump(ans,t,indent=1);t.write('\n')
    else:assert ans==read('density_tri_visible/audit')
if __name__=='__main__':
    res=check(audit)
    assert res==read('density_tri_visible/joint')
