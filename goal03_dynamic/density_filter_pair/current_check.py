"""Confirm the leading static current using the scalar first density coefficient."""
from fractions import Fraction as F
from pathlib import Path
from math import factorial,prod
from itertools import combinations_with_replacement,product
from collections import Counter
import json
def neg(k):return tuple(-v for v in k)
def momentum(W):return tuple(sum(i[t]for i in W)for t in range(3))
L={k:9*sum(x*x for x in k)for k in product(range(-3,4),repeat=3)if sum(x*x for x in k)<=9}
q={k:F('2.974')+r for k,r in L.items()}
def multi(W):return prod(factorial(t)for t in Counter(W).values())
b=F('.824')
def mean(W):
    if len(W)==1:return F('.02')*sum(L[k]/q[k]for k in L)-b*(1+sum(1/q[k]for k in q)/2)-b**3/6
    if len(W)==2:return F('1.974')-(b*b+sum(1/q[k]for k in q))/2
    if len(W)==3:
        weights=sum(L[i]for i in W)
        return sum(q[i]*F(weights-2*L[i],100)for i in W)/sum(q[i]for i in W)-b/2
    if len(W)==4:return -F(1,6)
    raise AssertionError
def density(W):
    assert momentum(W)==(0,0,0)
    return mean(W)*factorial(len(W)-1)/multi(W)
def projected(k,vis,c):
    V=Counter()
    choices={}
    for n in range(4):
        for W in combinations_with_replacement(vis,n):choices.setdefault(momentum(W),[]).append(W)
    for i in q:
        j=momentum((k,neg(i)))
        if j not in q:continue
        pair=(i,j)
        weight=-b/2-F('.18')*sum(x*y for x,y in zip(i,j))-mean((neg(k),i,j))
        O=tuple(i for i in pair if i in vis)
        H=tuple(i for i in pair if i not in vis)
        if c=='B':
            if not H:V[tuple(sorted(O))]+=weight
            continue
        if not H:
            assert weight==0
            continue
        C=tuple(neg(t)for t in H)
        for W in choices.get(momentum(H),[]):
            if len(W)+len(H)>4:continue
            y=weight*density(W+C)*multi(H)/prod(q[k]for k in H)
            V[tuple(sorted(W+O))]+=y
            if O and neg(O[0])in W:
                D=list(W);D.remove(neg(O[0]))
                V[tuple(sorted(D))]+=y*W.count(neg(O[0]))/q[O[0]]
    return V
def run(c):
    axes=((1,0,0),(1,1,0),{'A':(1,2,0),'B':(2,1,0)}[c])
    vis=tuple(sorted(axes+tuple(neg(i)for i in axes)))
    v={k:projected(k,vis,c)for k in vis}
    w={};result={}
    for k,D in v.items():
        for H,x in D.items():w.setdefault(tuple(sorted(H+(neg(k),))),{})[k]=x
    for W,X in w.items():
        weighted=F()
        for i in W:
            H=list(W);H.remove(i)
            weighted+=q[i]*multi(H)*X.get(neg(i),0)
        avg=weighted/sum(q[i]for i in W)
        for i in W:
            H=list(W);H.remove(i)
            p=X.get(neg(i),0)-avg/multi(H)
            if p:result[neg(i),tuple(H)]=p
    ref=json.loads((Path(__file__).resolve().parent/'current.json').read_bytes())[c]
    assert result=={(tuple(k),tuple(map(tuple,H))):F(x)for k,H,x in ref['rows']}
    print(c,'checked potential contraction, terms',len(result))
if __name__=='__main__':
    for c in 'AB':run(c)
