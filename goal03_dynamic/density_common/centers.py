"""Compute gamma B^2 of ranks 6 to 8, without expanding the 7.7M top paths."""
from common_fit import src,q,base,F,json,prod,cache,gzip
from itertools import combinations
from math import lcm
from collections import defaultdict,Counter
import sys
Q=q.q
W=q.w
S=tuple(x*x for x in Q)
L=q.L
D=tuple(500*L//x for x in Q)
M=lcm(*(q.rate(U) for U,n in q.replacement(0,3)))
R=25000*M
V=lcm(L,R*R,q.S.lin.denominator)
lin=int(V*q.S.lin)
assert V*q.S.lin==lin
def triple(x,z,m=1):
    # Sum over a zero-momentum triple with fixed rate x=500 lambda,
    # m total mass and z weighted sum of squared integer rates.
    assert M%x==0
    return (x-22087)*M*m-2*(M//x)*z

@cache
def stats(p,n):
    a=defaultdict(lambda:[0,0])
    for H,m in q.replacement(p,n):
        x=q.rate(H)
        w=m*prod(D[i]for i in H)
        a[x][0]+=w
        a[x][1]+=w*sum(S[i]for i in H)
    return dict(a)

@cache
def plans(B,n):
    # Keep <=1 fresh leg on the selected side, breaking 1+1 ties in favor of triples.
    r=n-len(B)
    assert (n,r) in ((7,2),(7,3),(8,3))
    P=-sum(W[i]for i in B)
    L0=q.rate(B)
    Z0=sum(S[i]for i in B)
    choices=[]
    for a in ((3,4) if n==7 else (4,)):
        for f in range(2):
            if r==2 and f==1 and a==4:continue
            for C in combinations(B,a-f):
                p=-sum(W[i] for i in C)
                if not f and p!=0:continue
                if f and p not in q.ix:continue
                i=q.ix[p]
                x=Q[i]*f
                u=q.rate(C)+x
                d=r*D[i] if f else 1
                if n==8:
                    wt=0
                elif a==3:
                    wt=triple(u,sum(S[j]for j in C)+x*x)
                else:
                    wt=None
                z=Z0-sum(S[j]for j in C)
                choices.append((stats(P-p,r-f),d,x,L0-u,z,wt))
    return choices,prod(D[i]for i in B)

def packed(B,t,n):
    choices,common=plans(B,n)
    val=0
    for st,d,x,l,z,wt in choices:
        cell=st.get(t-x)
        if cell is None:continue
        mass,s2=cell
        if n==8:val+=d*mass
        elif wt is None:val-=d*triple(l+t,z*mass+s2,mass)
        else:val-=d*mass*wt
    return common*val

def six(H):
    # Scalars in units of (L^6 V)^(-1).
    val=-lin*sum(W[i]+W[j]==0 for i,j in combinations(H,2))
    x=q.rate(H)
    z=sum(S[i]for i in H)
    i=H[0]
    for j,k in combinations(H[1:],2):
        p=W[i]+W[j]+W[k]
        if p in q.ix:val+=D[q.ix[p]]*(V//L)
        if not p:
            u=Q[i]+Q[j]+Q[k]
            v=S[i]+S[j]+S[k]
            val+=triple(u,v)*triple(x-u,z-v)*(V//(R*R))
    return prod(D[i]for i in H)*val

def raw(H):
    # Independent, uncompressed evaluation of the partition formula on a single word.
    n=len(H)
    if n==6:return F(six(H),L**6*V)
    cov=F(prod(D[i] for i in H),L**n)
    if n==7:
        return -cov*F(sum(triple(q.rate(A),sum(S[i]for i in A))
                      for A in combinations(H,3) if sum(W[i]for i in A)==0),R)
    assert n==8
    return cov*sum(W[H[0]]+sum(W[i] for i in A)==0 for A in combinations(H[1:],3))
def one(n,old):
    count=nonzero=lo=hi=total_abs=0
    if n==6:
        scale=10**25*L**6*V
        with gzip.open(base.parent/'density_six'/'words6.json.gz','rt',encoding='ascii') as fp:
            rows=json.load(fp)
        def endpoint(x):
            assert x.count('.')==1 and len(x.split('.')[1])==31
            return int(x.replace('.',''))
        it=((six(bytes.fromhex(H)),endpoint(a),endpoint(b))for prev,H,a,b in rows)
    else:
        scale=10**49*L**n*(R if n==7 else 1)
        it=((packed(B,t,n),a,b)for B,t,a,b in src.load_terms(n))
    for weight,a,b in it:
        count+=1
        if not weight:continue
        nonzero+=1
        assert a<=b
        lo+=weight*(a if weight>0 else b)
        hi+=weight*(b if weight>0 else a)
        total_abs+=abs(weight)*max(abs(a),abs(b))
    plans.cache_clear()
    lo=F(lo,scale)
    hi=F(hi,scale)
    l=u=F()
    for H,(a,b) in old.items():
        if len(H)!=n:continue
        y=raw(H)*10**6
        l+=min(a*y,b*y)
        u+=max(a*y,b*y)
    return dict(input_rows=count,nonzero_kernels=nonzero,full=display(lo,hi),
        absolute_after_grouping=src.s.end(F(total_abs,scale),True,24),
        old=display(l,u),excluding_old=display(lo-u,hi-l)),(lo,hi,l,u)
def display(a,b):
    assert a<=b
    return [src.s.end(a,False,24),src.s.end(b,True,24)]
def run():
    old=q.assemble_input()[1]
    rows={}
    data=[]
    for n in (6,7,8):
        row,values=one(n,old)
        rows[n]=row
        data.append(values)
        print(n,row,file=sys.stderr,flush=True)
    a,b,l,u=map(sum,zip(*data))
    return dict(unit='1e-6',scope='gamma B^2. The physical remainder is not included.',
        layers=rows,all=display(a,b),excluding_old=display(a-u,b-l))
if __name__=='__main__':print(json.dumps(run(),indent=1))
