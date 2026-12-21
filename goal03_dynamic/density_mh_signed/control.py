"""Non-normalized T4 surrogate in an exact finite hidden MH experiment."""
from fractions import Fraction as F
import itertools, json, sys
from pathlib import Path
here=Path(__file__).resolve().parent
S=range(4)
def run():
    p=[F(2,10),F(2,10),F(3,10),F(3,10)]
    proposal=[[0,3,7,1],[3,0,1,7],[1,4,0,6],[4,1,6,0]]
    alt=[[0,3,2,5],[4,0,5,1],[4,3,0,3],[2,2,6,0]]
    def row(q):return [[F(y,sum(x))for y in x]for x in q]
    P,A=row(proposal),row(alt)
    def step(k,sign):
        v=[[((10-k)*P[i][j]+k*A[i^sign][j^sign])/10*min(1,p[j]*P[j][i]/(p[i]*P[i][j])) if j!=i else F() for j in S]for i in S]
        for i in S:v[i][i]=1-sum(v[i])
        assert all(v[i][i]>0 for i in S)
        return v
    def add(x,y):return [a+b for a,b in zip(x,y)]
    def sub(x,y):return [a-b for a,b in zip(x,y)]
    def push(x,T):return [sum(z*q[j] for z,q in zip(x,T)) for j in S]
    def tv(x):return sum(map(abs,x))/2
    def prep(s):
        H=step(10,s)
        K=[step(5+j%5,s) for j in range(64)]
        w=lambda j:[p[i]*(1+F(j*((i^s)-2),21)) for i in S]
        assert sum(w(48))!=1 and min(w(48))<0
        r=p;x=[F()]*4
        account=F();e=x
        for j in range(48):
            r=push(r,H)
            inj=sub(push(w(j),H),w(j+1))
            change=sub(push(x,H),push(x,K[j]))
            e=add(push(e,H),change)
            account+=tv(change)
            x=add(push(x,K[j]),inj)
            assert sub(sub(r,w(j+1)),x)==e and tv(e)<=account
        assert sum(e)==0
        return H,K,r,x,w(48),account
    def photo(v,b,arm):
        return [z*F(1+3*int(b==(i//2 if arm=='A' else i%2)),5) for i,z in enumerate(v)]
    def law(s,arm):
        H,K,r,x,w,charge=prep(s)
        states=[(r,x,w)]
        for j in range(48,65):
            if j%4==0:
                states=[tuple(photo(z,b,arm)for z in y) for y in states for b in [0,1]]
            if j==64:break
            charge+=sum(tv(sub(push(x,H),push(x,K[j])))for r,x,w in states)
            states=[(push(r,H),push(x,K[j]),push(w,H))for r,x,w in states]
        a=[sum(r)for r,x,w in states]
        c=[sum(x)+sum(w) for r,x,w in states]
        assert len(states)==32 and sum(a)==sum(c)==1 and 0<tv(sub(a,c))<=charge
        return a,c
    for arm in 'AB':
        a,c=law(0,arm)
        b,d=law(1,arm)
        if arm=='A':assert a==b and c==d
        else:assert a!=b and c!=d
    P0=step(0,0)
    assert push(p,P0)==p and all(p[i]*P0[i][j]==p[j]*P0[j][i]for i in S for j in S)
    print('4 states, 64 true gates, signed injections, A parity, B odd, 32 noisy words per camera and sign: PASS')
if __name__=='__main__':
    assert __debug__
    run()
