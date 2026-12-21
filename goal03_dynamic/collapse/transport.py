"""Endpoint identity on fixed-lag faces. Floating proposals have no evidential role."""
from second import *
from kernel2 import k as kk
from estimate import load,out,rt,Q,number
from collections import defaultdict
from fractions import Fraction as F
from math import prod
from functools import cache
M=8
unit=10**33
@cache
def q(i):return sum(rates)-rates['acd'.index(i)]
@cache
def one(C,n):
    # Bernstein coefficients for exp(C u/D) truncated to exactly n.
    return [sum(F(comb(j,i)*factorial(n-i),factorial(n))*F(C,D)**i for i in range(j+1)) for j in range(n+1)]
@cache
def matrix(a,y,hx):
    # rows A of multiplication by h exp(Q h (y+rho)), b is a Bernstein series of lambda
    c=q(a)
    assert 2*c<D
    t=F(kk.exp0(c*y),kk.S)
    assert 0<t<9
    s=one(c,N-M)
    result={}
    for i in range(N+1):
        for j in range(N+1-i):
            v=[F()]*(M+1)
            for g in range(min(M,i)+1):
                for b in range(min(M-g,j)+1):
                    if M-g-b>N-i-j:continue
                    r=F(comb(i,g)*comb(j,b)*comb(N-i-j,M-g-b),comb(N,M))
                    v[g+b if hx else g]+=r*h*t*s[i-g if hx else i+j-g-b]
            result[i,j]=[F(z*unit//1,unit) for z in v]
    # Taylor remainder below times sup norm of b. Include constant and coefficient cuts.
    err=F(M+1,unit)+h*(18*F(c,D)**(N-M+1)/factorial(N-M+1)+F(4,kk.S))
    return result,err

@cache
def base_block():
    a=two(raw())
    res={}
    for i,k in enumerate('acd'):
        for p in range(4):
            coeff,e=kk.powers(a[i,p])
            vals=[F(sum(x*y for x,y in zip(coeff,row)),kk.S*kk.M) for row in kk.C]
            res[k,p]=vals,e
    return res
@cache
def base_cost(a,p):
    t=load('collapse/estimate')
    Dm=number(t['Dminus2'][a])
    m=F(t['main'][a][p]['history'])
    u=load('orbit_new/prices')
    terminal=min(rt(Q(l,Dm,p+1)*F(u[a+str(12-2*l)]['upper'])) for l in (2,3))
    return m,terminal
@cache
def elev():
    return [[F(comb(i,g)*comb(kk.N-i,M-g),comb(kk.N,M)) for g in range(M+1)] for i in range(kk.N+1)]
def base(a,p,b):
    v,e=base_block()[a,p]
    m,t=base_cost(a,p)
    x=sum(abs(u-sum(r*z for r,z in zip(row,b))) for u,row in zip(v,elev()))/(kk.N+1)+e
    y=(F(kk.exp0(q(a)*(p+1))+2,kk.S))*sum(map(abs,b))/(M+1)
    return dict(early_variation=out(x),late_variation=out(y),early_cost=out(m*x),late_cost=out(t*y))
def batches():
    kernels=faces(pieces()[0])
    info=load('collapse/two')['rows']
    groups=defaultdict(list)
    for idx,t in enumerate(info):
        if any(x!= -1 for j,x in t['rem']):continue
        a=t['pair'][0]
        p=t['x']
        if p==3:continue
        hx=t['kind']=='x_high'
        assert t['kind'] in ('x_high','t_high')
        idxkey=t['pair'],tuple(map(tuple,t['rem'])),p,t['t'],hx
        v,d,e=coefficients(kernels[idxkey])
        A,err=matrix(a,t['t'],hx)
        groups[a,p].append((idx,t['pair'],{k:F(v[k],d) for k in A},e,A,err))
    assert len(info)==344
    for a in 'ad':
        for p in range(3):
            expected={x for x in ('a','c','d') if x!=a or x=='d'}
            gp=groups[a,p]
            assert len(gp)==(2*p+1)*len(expected)
            assert {s[1] for _,s,*_ in gp}==expected
            for s in expected:
                assert {(info[j]['t'],info[j]['kind']) for j,pair,*_ in gp if pair[1]==s}==(
                         {(q,'x_high') for q in range(p+1)}|{(q,'t_high') for q in range(p)})
    return groups
def solve(a,p,group,W):
    import numpy as np
    from scipy.optimize import linprog
    from scipy.sparse import hstack,vstack,eye,csr_matrix
    v,e=base_block()[a,p]
    m,t=map(float,base_cost(a,p))
    A=[np.array(elev(),float),np.identity(M+1)]
    V=[np.array(v,float)*1e6,np.zeros(M+1)]
    C=[np.full(kk.N+1,m/(kk.N+1)),np.full(M+1,t*np.exp(q(a)*(p+1)/D)/(M+1))]
    for idx,pair,u,_,mat,_ in group:
        mult=2 if pair[1]=='d' and a!='d' else 1
        x=np.array([mat[k] for k in u],float)*mult
        V.append(np.array(list(u.values()),float)*1e6)
        C.append(np.full(len(u),W[idx]/(2*len(u))))
        A.append(x)
    A=csr_matrix(np.vstack(A))
    y=np.hstack(V)
    B=hstack([vstack([A,-A]),vstack([-eye(len(y))]*2)])
    c=np.r_[np.zeros(M+1),np.hstack(C)]
    sol=linprog(c,A_ub=B,b_ub=np.r_[y,-y],bounds=[(None,None)]*(M+1)+[(0,None)]*len(y))
    assert sol.success
    return [round(z*1e9) for z in sol.x[:M+1]]
def proposal():
    groups=batches()
    W=[float(r['history']) for r in load('collapse/estimate')['rows']]
    return {a+str(p):solve(a,p,group,W) for (a,p),group in groups.items()}
def run():
    params=load('collapse/params')
    groups=batches()
    info=load('collapse/two')['rows']
    V=[F(t['variation'][1]) for t in info]
    base_rows={}
    for a in 'acd':
        for p in range(4):
            name=a+str(p)
            b=[F(v,10**15) for v in params.get(name,[0]*(M+1))]
            assert len(b)==M+1 and ((a,p) in groups or not any(b))
            base_rows[name]=base(a,p,b)
            for idx,pair,u,e,A,err in groups.get((a,p),[]):
                mult=2 if pair[1]=='d' and a!='d' else 1
                norm=sum(abs(v-mult*sum(z*w for z,w in zip(A[key],b))) for key,v in u.items())
                V[idx]=(norm/len(u)+e+mult*err*max(map(abs,b)))/2
    old=load('collapse/estimate')
    total=sum(F(t['late_cost'])+F(t['early_cost']) for t in base_rows.values())
    drift=sum(w*F(t['history']) for w,t in zip(V,old['rows'],strict=True))
    return dict(base=base_rows,common_upper=out(total),drift_upper=out(drift),
             uniform_variation=out(sum(V)),variation=[out(w) for w in V],
             excluded=old['excluded'])
if __name__=='__main__':
    print(json.dumps(proposal() if '--propose' in sys.argv else run(),indent=2))
