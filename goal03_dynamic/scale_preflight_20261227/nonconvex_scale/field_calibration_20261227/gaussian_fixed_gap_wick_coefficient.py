"""Formal finite-gap Gaussian reference coefficients at frozen physical camera geometry.
Exact Wick algebra and deterministic exponential quadrature; not actual interacting TIRG.
"""
from gaussian_camera_neutral_coefficient import *
from numpy.polynomial.legendre import leggauss
from collections import Counter
def model(R,order=24):
 M=FieldStrang(R,0.,0.,H).model;k=M.keys;K=M.K;N=M.N;opp=N-1-np.arange(N);a=K+M.m[0];cov=1/a;T=.004
 pair={}
 for p in range(N):
    ls=[M.idx.get(tuple(k[p]-q),-1)for q in k]
    pair[p]=[(q,l,float((K[q]+K[l]-K[p])/2))for q,l in enumerate(ls)if l>=0]
 def add(out,key,v):
    if v:out[tuple(sorted(key))]+=v
 @lru_cache(None)
 def rate(m):return sum(a[list(m)])
 @lru_cache(None)
 def prod(m,n,cap=8):
    # Wick product cross contractions only.
    if not m:return {n:1.} if len(n)<=cap else {}
    x=m[0];rest=m[1:];out=defaultdict(float)
    for t,v in prod(rest,n,cap).items():
        if len(t)<cap:add(out,(x,)+t,v)
    for i,y in enumerate(n):
        if y==opp[x]:
            for t,v in prod(rest,n[:i]+n[i+1:],cap).items():add(out,t,cov[x]*v)
    return dict(out)
 @lru_cache(None)
 def V(m,cap=8):
    # centered quadratic active force, E0 Bp=0. Order ≥1.
    out=defaultdict(float)
    for i,p in enumerate(m):
        r=m[:i]+m[i+1:]
        if len(r)+2<=cap:
            for q,l,c in pair[p]:add(out,r+(q,l),c)
        if len(r)<=cap:
            for j,u in enumerate(r):
                q=int(opp[u]);l=M.idx.get(tuple(k[p]-k[q]),-1)
                if l>=0:add(out,r[:j]+r[j+1:]+(l,),2*(K[q]+K[l]-K[p])/2*cov[u])
        if len(r)-2<=cap:
            for j,u in enumerate(r):
                for h,v in enumerate(r):
                    if h==j:continue
                    q=int(opp[u]);l=int(opp[v])
                    if not np.all(k[q]+k[l]==k[p]):continue
                    rem=tuple(z for b,z in enumerate(r)if b not in (j,h))
                    add(out,rem,(K[q]+K[l]-K[p])/2*cov[u]*cov[v])
    return dict(out)
 @lru_cache(None)
 def vc(target,m):
    # direct single V matrix element; sparse target for second insertion.
    deg=len(target);out=0.
    for i,p in enumerate(m):
        r=m[:i]+m[i+1:]
        if deg==len(r)+2:
            ct=Counter(target);cr=Counter(r)
            if cr<=ct:
                missing=list((ct-cr).elements())
                if len(missing)==2:
                    q,l=missing
                    if np.all(k[q]+k[l]==k[p]):out+=(1 if q==l else 2)*(K[q]+K[l]-K[p])/2
        if deg==len(r):
            for j,u in enumerate(r):
                q=int(opp[u]);l=M.idx.get(tuple(k[p]-k[q]),-1)
                if l>=0 and tuple(sorted(r[:j]+r[j+1:]+(l,)))==target:out+=2*(K[q]+K[l]-K[p])/2*cov[u]
        if deg==len(r)-2:
            for j,u in enumerate(r):
                for h,v in enumerate(r):
                    if h==j:continue
                    q=int(opp[u]);l=int(opp[v])
                    if np.all(k[q]+k[l]==k[p]) and tuple(z for b,z in enumerate(r)if b not in(j,h))==target:out+=(K[q]+K[l]-K[p])/2*cov[u]*cov[v]
    return out
 @lru_cache(None)
 def nu1(m):
    return vc((),m)/rate(m) if len(m)==3 else 0.
 @lru_cache(None)
 def nu2(m):
    if not m or len(m)>6 or len(m)%2:return 0.
    return sum(c*nu1(n)for n,c in V(m,3).items())/rate(m)
 q,w=leggauss(order);s=T*(q+1)/2;ws=w*T/2
 @lru_cache(None)
 def ker1(am,an):
    return np.dot(ws,np.exp(-an*(T-s)-am*s))
 @lru_cache(None)
 def ker2(am,ak,an):
    u=s[:,None]*(q[None,:]+1)/2
    return np.sum(ws[:,None]*(s[:,None]*w[None,:]/2)*np.exp(-an*(T-s[:,None])-ak*(s[:,None]-u)-am*u))
 def pairings(m,n):
    return prod(m,n,0).get((),0.)
 def expectation_coeff(F,C,degree):
    e0=0.;e1=0.;e2=0.;am=rate(C)
    # stationary correction to passive term
    P=prod(F,C,6)
    if degree==1:e1+=np.exp(-am*T)*sum(v*nu1(n)for n,v in P.items())
    else:e2+=np.exp(-am*T)*sum(v*nu2(n)for n,v in P.items())
    # propagated first insertion: expectation or one invariant perturbation
    for n,v in V(C,6).items():
        c=v*ker1(am,rate(n))
        if degree==1:e1+=c*pairings(F,n)
        else:e2+=c*sum(vv*nu1(zz)for zz,vv in prod(F,n,3).items())
    if degree==2:
        # second insertion target uniquely determined by expectation (opposite Wick multiset)
        target=tuple(sorted(int(opp[x])for x in F));weight=pairings(F,target);at=rate(target)
        for n,v in V(C,7).items():
            e2+=weight*v*vc(target,n)*ker2(am,rate(n),at)
    return e1 if degree==1 else e2
 result={}
 for cam,degree in [('A',2),('B',1)]:
    ids=[M.idx[p]for p in CAM[cam]];n=CLOSURE[cam];k0=abs(n)
    rep=tuple(sorted([ids[j]if n[j]>0 else int(opp[ids[j]])for j in range(3)for _ in range(k0[j])]))
    neg=tuple(sorted(int(opp[p])for p in rep));norm=1/np.prod(S**k0)
    vals=[]
    for i in range(3):
        F=tuple(sorted((ids[i],int(opp[ids[i]]))))
        coef=sum(expectation_coeff(F,C,degree)-expectation_coeff(C,F,degree)for C in (rep,neg))*norm/(2*S[i]**2)
        vals.append(float(coef*M.g**degree))
    result[cam]=vals
 # deterministic check projected Vcoef equals enumerated V for sample all low/camera targets
 test=tuple(sorted(M.idx[p]for p in CAM['A']))
 for n,v in V(test,7).items():assert abs(vc(n,test)-v)<1e-10
 return result
def main():
 out=[]
 for R in (3,4,5):
    a=model(R,16);b=model(R,24);err=max(abs(x-y)for c in a for x,y in zip(a[c],b[c]));assert err<1e-10
    ratio=np.linalg.norm(b['A'])/np.linalg.norm(b['B'])**2
    print(R,b,'quadrature difference',err,'norm ratio',ratio,flush=True);out.append(dict(R=R,values=b,quadrature_difference=err,ratio=float(ratio)))
 (HERE/'GAUSSIAN_FIXED_GAP_WICK_COEFFICIENT.json').write_text(json.dumps(dict(scope='formal centered Gaussian OU reference at original .004 gap; NOT actual 3D interacting physics or new data',results=out),indent=2)+'\n')
if __name__=='__main__':main()
