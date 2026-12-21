"""Nonuniform splitting of three displacement slots and a Gaussian matrix recurrence."""
from control import F,K,q,DEN,Counter,factorial,prod,fmt,lru_cache
from bound import Z,T,shell,size,root,unit
from math import ceil

@lru_cache(None)
def guide(s):
    # The rounded positive function itself defines the split, with exact normalization.
    return root((F('.3')+sum(v*v for v in s))**3,4)

def oriented(rows):
    r=8
    e=F('.03')
    A,B=Counter(),Counter()
    for w,o,l,u in rows:
        if len(w)!=4:continue
        C=F(max(l*l,u*u)*10**12*prod(factorial(v) for v in Counter(w).values()),
            DEN**2*o*factorial(3)*3)
        for g in range(4):
            slots=[]
            for i in range(4):
                if i==g:continue
                b=tuple(v for t,v in enumerate(w) if t not in (i,g))
                slots.append((w[i],b,guide(shell(b))))
            den=sum(z for a,b,z in slots)
            for a,b,z in slots:
                alpha=root((1/(K[a]+e))**(r-1),r)
                mass=C*(3*z/den)**2*alpha/((sum(K[j] for j in b)/F(2)+e)*q[w[g]])
                v=ceil(mass*unit)
                A[shell((a,))]+=v
                B[shell(b)]+=v
    assert sum(A.values())==sum(B.values())
    def top(a):return max(F(v,size(k)*unit) for k,v in a.items())
    x,y=top(A),top(B)
    total=F(sum(A.values()),unit)
    moment=total
    for n in range(2,r+1):
        m=x+2*sum(root(x**(n-1-i)*y**i,n-1) for i in range(1,n))
        moment*=m
    def R(p):return T[p]+e*Z[p]
    price=root(moment*R(2)**(r-2)*R(4)**(r+1),2*r)
    return dict(left=fmt(x,-1),right=fmt(y,-1),trace2=fmt(total,-1),r=r,
                trace2r=fmt(moment,-1),upper=fmt(price,-1),eps=str(e))
