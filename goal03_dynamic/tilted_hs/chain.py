"""Exact diagram counts for scalar kernels of orders zero, two, three and four."""
from functools import cache
from math import factorial as f,comb
from collections import Counter

@cache
def multiply(n,p):
    return [(n+p-2*j,comb(n,j)*comb(p,j)*f(j)) for j in range(min(n,p)+1)]

@cache
def graphs(i,j):
    # He_3^i (He_4 + 6 t He_2 + 3 t^2)^j
    if not i+j:return {(0,0):1}
    selected=[(3,0,1)] if i else [(4,0,1),(2,1,6),(0,2,3)]
    ans=Counter()
    for (p,h),value in (graphs(i-1,j) if i else graphs(i,j-1)).items():
        for l,u,v in selected:
            for n,w in multiply(l,p):
                ans[n,h+u]+=v*w*value
    return dict(ans)

@cache
def groups(s):
    vals=Counter()
    for i in range(0,s+1,2):
        for j in range(s+1-i):
            e=3*i//2+2*j
            for (d,h),w in graphs(i,j).items():
                k=s-i-j-h
                if not d and k>=0:
                    assert f(s)%(f(i)*f(j)*f(k))==0
                    vals[e,k,i,j,h]+=w*f(s)//(f(i)*f(j)*f(k))
    return tuple((*key,v) for key,v in vals.items())

def costs(row,b):
    a0,_,a2,a3,a4=row
    assert all(x>=0 for x in row) and 0<=b<=a2
    d=[1,a0]
    for n in range(1,14):
        d.append((a0+2*n*b)*d[-1]+2*n*(a2*a2-a0*b)*d[-2])
    assert min(d)>=0
    M=[d]
    for e in range(1,29):
        v=[1]
        for n in range(1,15-e//2):
            v.append(M[-1][n]+2*b*n*v[-1])
        M.append(v)
    A=[a3**i for i in range(15)]
    B=[a4**i for i in range(15)]
    C=[(2*a2)**i for i in range(15)]
    return [sum(v*M[e][k]*A[i]*B[j]*C[h] for e,k,i,j,h,v in groups(s)) for s in range(15)]
