"""Independent full 123-coordinate trace replay for second leading Hodge potential."""
from passive_second_mehler import *
S=SecondLead();rng=np.random.default_rng(202612270625);X,p=sample(rng,2);tt=.016;u=np.exp(-9*tt);z=np.exp(-S.m*tt);eps=.001
dirs=[]
for i in range(i0):
 v=np.zeros(N,complex);v[i]=v[N-1-i]=1/np.sqrt(2);dirs.append(v)
 v=np.zeros(N,complex);v[i]=1j/np.sqrt(2);v[N-1-i]=-1j/np.sqrt(2);dirs.append(v)
v=np.zeros(N,complex);v[i0]=1;dirs.append(v);dirs=np.array(dirs)
def fieldW(x):
 e,Y,g,beta,A=S.makecomp(x,u,2);e4,Y4,g4,b4,A4=S.makecomp(x,u,4)
 return -e*(z*z*A+z**4*A4)
rows=[]
for x in X:
 xx=x[None];W=fieldW(xx);# fourth-order directional derivative exactly for cubic
 d=(8*(fieldW(xx+eps*dirs)-fieldW(xx-eps*dirs))-(fieldW(xx+2*eps*dirs)-fieldW(xx-2*eps*dirs)))/(12*eps)
 exact=dot(S.q*xx,W)[0]-dot(dirs,d).sum()
 predicted=0.
 for pp in [2,4]:
    e,Y,g,beta,A=S.makecomp(xx,u,pp);e2=e*e;c0=0.
    for i,(j,k,f) in enumerate(S.sk.terms):
        ind=np.flatnonzero(j==i0)
        if len(ind):c0+=e2[i]*f[ind[0]]
    div=c0*g[:,i0].real+np.dot(e2,beta)
    if pp==4:
        T=np.zeros(N)
        for k,(i,j,f) in enumerate(S.adjterms):T[k]=np.dot(e2[i],f*S.gc[k])
        div+=2*dot(T*Y,Y)
    predicted+=z**pp*(-dot(S.q*Y,A)+div)[0]
 err=abs(exact-predicted);assert err<1e-7;rows.append(dict(trace_potential=float(exact),formula=float(predicted),absolute_error=err))
out=dict(scope='actual passive Gibbs field full-coordinate finite-difference trace audit, not physical KL',seed=202612270625,proposals=p,rows=rows,maximum_error=max(r['absolute_error']for r in rows))
(here/'audit_second_mehler_trace.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
