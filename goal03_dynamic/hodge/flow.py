"""Static polynomial of the Gaussian solenoidal representative in the true box.
Assemble the Wick orbit table and reuse the joint generator mixed and fourth trace bounds."""
import sys,json,math
from fractions import Fraction as F
from itertools import combinations_with_replacement,combinations
from collections import Counter,defaultdict
from math import factorial,prod,ceil
from functools import lru_cache
from pathlib import Path

here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'mixed'))
import check as adj
sys.path.insert(0,str(here.parent/'triangle2'))
import cross
from static_price import ball,idof,q,K,sums,fmt,DEN,rotations
from moments import budgets,unit,shell,root,size
group=rotations()

@lru_cache(None)
def u(i,j):
    k=sums[i][j]
    if k is None:return F()
    return ((K[i]-K[k])*q[i]+(K[j]-K[k])*q[j])/(50*(q[i]+q[j]+q[k]))

def rep(t):return min(tuple(sorted(A[i] for i in t)) for A in group)
def make(weight=(F(1),)*123):
    assert all(weight[A[i]]==weight[i] for A in group for i in range(123))
    d0=F()
    d2=Counter()
    w=Counter()
    for i in range(123):
        for j in range(123):
            h=sums[i][j]
            if h is None:continue
            x=u(i,j)
            d0+=2*weight[h]*x*x/(q[i]*q[j])
            d2[rep((i,122-i))]+=4*weight[h]*x*x/q[j]
            w[h]+=F((K[i]-K[j])**2,1250)/(q[i]+q[j]+q[h])
    if all(t==1 for t in weight):assert d0==sum(w[k]/q[k] for k in w)
    def pair(i,j,k,l):
        h=sums[i][j]
        return F() if h is None else weight[h]*u(i,j)*u(k,l)
    tab={():d0,**d2}
    # enumerate the unordered zero momentum quadruples only once
    for i,j,k in combinations_with_replacement(range(123),3):
        l=idof.get(tuple(-a-b-c for a,b,c in zip(ball[i],ball[j],ball[k])))
        if l is None or l<k:continue
        word=(i,j,k,l)
        if word!=rep(word):continue
        mult=prod(factorial(n) for n in Counter(word).values())
        o=len({tuple(sorted(A[h] for h in word)) for A in group})
        z=8*(pair(i,j,k,l)+pair(i,k,j,l)+pair(i,l,j,k))/mult
        if z:tab[word]=z*o
    rows=[]
    for word,val in tab.items():
        n=len({tuple(sorted(A[h] for h in word)) for A in group})
        # price 1e-6 times the target to stay inside the inherited unit scale
        x=val*DEN/10**6
        rows.append([list(word),n,x//1,ceil(x)])
    return rows,w,d0

def charge(rows):
    adj.cols=(0,)
    adj.table={'rows':rows}
    x=adj.price()
    cross.cols=(0,)
    cross.coeff=adj.table
    D=cross.sums()
    field,T=budgets()
    field[2]=F('.247')**2
    costs={2:[],3:[],4:[]}
    fixed=Counter()
    for M,o,l,h in rows:
        j=len(M)
        if j<2:continue
        n=j//2
        base=F(prod(factorial(v) for v in Counter(M).values())*max(l*l,h*h),
               DEN**2*o*factorial(j)*math.comb(j,n))
        for ix in combinations(range(j),n):
            a=tuple(M[i] for i in ix)
            b=tuple(M[i] for i in range(j) if i not in ix)
            p=shell(a)
            for eps in [F('.03'),F('.1'),F('.3'),F(1),F(3),F(9)]:
                alpha=sum(K[i] for i in a)/F(n)+eps
                beta=sum(K[i] for i in b)/F(n)+eps
                fixed[j,eps,p]+=ceil(unit*base/(size(p)*alpha*beta))
    for eps in [F('.03'),F('.1'),F('.3'),F(1),F(3),F(9)]:
        def R(p):return T[p]+eps*field[p]
        blocks=Counter()
        for (j,m,g,v,k,p),b in D.items():
            blocks[j,m,v,k,p]+=ceil(b*cross.weight(j,g,eps))
        for j in (2,3):
            m=4-j
            b=Counter()
            for (h,n,v,k,p),val in blocks.items():
                if h==j and n==m:b[v,k]+=size(p)*val*val
            val=0
            for a in range(m+1):
                for l in range(m+1-a):
                    z=m-l-a
                    val+=(math.comb(m,a)*math.comb(m-a,l))**2*min(b[0,a],b[0,m-l],b[1,z])
            assert val>0
            factor=R(4)*R(2)**2 if j==2 else R(4)**3
            costs[j].append((root(F(val,unit**2)*factor,4),eps))
        for j in (2,4):
            d=max(t for (n,e,p),t in fixed.items() if j==n and e==eps)
            costs.setdefault(-j,[]).append((root(F(d,unit))*R(j),eps))
    by={str(j):[fmt(min(v)[0]*10**6,-1),str(min(v)[1])] for j,v in costs.items() if v}
    return [F(t)*10**6 for t in x['first_order_interval']],by

def main():
    assert __debug__
    rows,w,d0=make()
    a,b=charge(rows)
    other=sum(F(x[0]) for x in b.values())
    cmin=sum(w[i]/(1+K[i]+F('4.313')/2) for i in w)
    cmin-=F('1.631')/4*max(w[i]/(1+K[i]+F('4.313')/2)**2 for i in w)
    return dict(terms=len(rows),c_lower=fmt(cmin),gamma=fmt(d0,-1),
          first=[fmt(a[0]),fmt(a[1],-1)],higher=b,
          mu_U_squared_upper=fmt(d0+a[1]+other,-1),mu_U_squared_lower=fmt(d0+a[0]-other))
if __name__=='__main__':
    print(json.dumps(main(),indent=2))
