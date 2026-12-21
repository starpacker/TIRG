"""Independent symmetric kernel reconstruction and positive-part verification."""
from flow import *
from math import factorial
from itertools import combinations_with_replacement as cw
from functools import lru_cache
def independent(cam,k):
    obs={i for v in view(cam)for i in (v,neg(v))}
    b=F(103,125)
    V=F(1487,500)
    s=sum(1/g for g in q.values())
    b0=sum(F(K[j],50)/q[j]for j in K)-b*(1+s/2)-b**3/6
    b1=V-1-(b*b+s)/2
    @lru_cache(None)
    def h(i):
        j=diff(k,i)
        return (q[i]-q[k])/(25*(q[i]+q[j]+q[k]))if i in q and j in q else F()
    c=Counter()
    m,L=Counter(),Counter()
    for i,j in cw(q,2):
        if diff(k,i)!=j:continue
        if i in obs and j in obs:
            u=0
        else:
            den=q[k]+q[i]+q[j]
            u=((q[i]-q[k])*q[i]+(q[j]-q[k])*q[j])/(25*den)
            for r,t in {(i,j),(j,i)}:
                if r in obs:continue
                m[r]=u/q[r] if t in obs else (h(r)+u/(q[r]+q[t]))/2
                L[code(t)]+=2*m[r]**2/q[t]
        assert q[i]*m[i]+q[j]*m[j]==u
        c[i]=m[i]-h(i)/2;c[j]=m[j]-h(j)/2
    @lru_cache(None)
    def g(i,t,r):
        u,v,w=q[i],q[t],q[r]
        return (u*(K[t]+K[r]-K[i])+v*(K[r]+K[i]-K[t])+w*(K[i]+K[t]-K[r]))/(100*(u+v+w))-b/2
    trace=sum(c[i]/q[diff(k,i)]for i in c)
    linear=c[O]*b0+2*sum(c[i]*g(i,k,diff(k,i))/q[diff(k,i)]for i in c)
    out=Counter()
    for d in (2,3,4):
        for T in cw(q,d-1):
            r=k
            for i in T:r=diff(r,i)
            if r not in q or r<T[-1]:continue
            w=T+(r,)
            if d==2:y=(b1*sum(c[i]for i in w)-trace)/2
            if d==3:y=sum(c[diff(k,t)]*g(diff(k,t),w[j-1],w[j-2])for j,t in enumerate(w)if diff(k,t)in q)/3
            if d==4:y=-sum(c[diff(k,t)]for t in w)/24
            if y:out[w]=y*fac(d)/prod(fac(v)for v in Counter(w).values())
    return out,linear,L
def test(cam):
    ans=load('density_hidden_stein/'+cam+'.json')
    check=load('density_hidden_stein/checked.json')[cam]
    v=view(cam);obs=set(v+[neg(i)for i in v])
    L=Counter()
    for k in v:
        V,c,b=independent(cam,k);L.update(b)
        z,l=contraction(k,stencil(k,obs,F(1,2))[0],F(1,2))
        assert c==l==F(ans['rows'][str(K[k])]['removed'])
        assert V==z
        assert fmt(cov(V))==ans['rows'][str(K[k])]['gamma2']
        print(cam,k,len(V),'symmetric kernels match',flush=True)
    assert ans['L']=={str(k):fmt(v)for k,v in L.items()if v}
    r=F(check['slope_percent'],100)/max(L.values())
    a=check['cut']
    b=F(check['b'])
    assert 0<a/r<=b
    mg=prod(1/(1-x*r)for x in L.values())
    def excess(i):
        s=F(1)
        for j in reversed(range(1,204)):s=1+s*F(a+i,j)
        return mg*(i/r)**i/s
    t=F(check['tail2_norm'])
    assert t*t>excess(2) and (t*t-excess(2))**2>sigma**2*excess(4)
    w=F(check['nonJ_rms']);u=F(ans['rms'])
    # Reviewer uses the original rational b; display rounding is not used in the optimization.
    assert w>u and (w-u)**2>tau2*(a/r+F(ans['test4_sq'])*t/(w*w))
if __name__=='__main__':
    for i in 'AB':test(i)
