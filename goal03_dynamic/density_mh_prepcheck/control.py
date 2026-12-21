"""Tiny exact check of the two-block pullback, including a three-point conditional law.
Uses rational finite integration only, not the Gaussian clock evaluation.
"""
from fractions import Fraction as R
from itertools import product
def quad(x,p):
    return sum(u*u/v if v else 0 for u,v in zip(x,p))
def mul(m,t):
    return [m[0]*t[i]+m[1]*t[1-i]for i in (0,1)]
def test(word):
    # likelihood half sum and half difference, state-dependent, positive both signs
    c=R(1+sum(x for x in word)%4,12)
    b=c+R(1,9)
    rng=(-1,0,1)
    L=[(1+c*(2*x*x-1),b*x) for x in rng]
    assert all(u>abs(v)for u,v in L)
    p=[R(1,4),R(1,2),R(1,4)]
    def avg(row):return sum(q*y for q,y in zip(p,row))
    assert avg([x for x,y in L])==1 and avg([y for x,y in L])==0
    ans=0
    for bits in product((-1,1),repeat=3):
        g=avg(bits)
        z=[t-g for t in bits]
        assert avg(z)==0
        # conditional expectation in the two sign channels before subtracting the center
        for budget in [(R(),R()),(R(7,13),R(6,17))]:
            gb=R(5,3)
            vs=[[k*(i+1)*budget[0],(k-1)*(3-i)*budget[1]] for i,k in enumerate(bits)]
            f=[[u+t,v] for (u,v),t in zip(vs,bits)]
            direct=[avg([mul(m,t)[i]for m,t in zip(L,f)]) for i in (0,1)]
            direct[0]-=g
            post=[[mul(m,y)[i]+(m[i]-int(not i))*x for i in (0,1)] for y,x,m in zip(vs,z,L)]
            assert direct==[avg([t[i]for t in post])for i in (0,1)]
            # Weighted Gram of the two rows on three input coordinates.
            coeff=[[[u,v,u-1],[v,u,v]] for u,v in L]
            gram=[[avg([sum(s*a[i][l]*a[j][l]for l,s in enumerate((*budget,gb)))for a in coeff])for j in (0,1)]for i in (0,1)]
            D=mul([1+c*c,b*b/2],[budget[0]+gb,budget[1]])
            D[0]-=gb
            assert gram==[[D[0],0],[0,D[1]]]
            rhs=avg([quad(y,budget)+x*x/gb for y,x in zip(vs,z)])
            assert quad(direct,D)<=rhs
            # Anisotropic smaller row denominators, the excess is paid on each row.
            q=[D[0]*R(4,5),D[1]*R(6,7)]
            upper=rhs+sum(x*x*(1/i-1/j)for x,i,j in zip(direct,q,D))
            assert quad(direct,q)<=upper
            ans+=1
    return ans
if __name__=='__main__':
    print(sum(test(w)for w in product((-1,0,1),repeat=3)), 'exact Gram and centered-response checks')
