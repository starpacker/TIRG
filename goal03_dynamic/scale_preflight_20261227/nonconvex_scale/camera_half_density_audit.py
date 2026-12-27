import numpy as np,json
from scipy.linalg import expm
from pathlib import Path
rng=np.random.default_rng(202612270610);n=6
def sym(x):return (x+x.T)/2
def skew(x):return (x-x.T)/2
X=rng.normal(size=(n,n));L=-X@X.T/10
A=skew(rng.normal(size=(n,n)))/3;B=sym(rng.normal(size=(n,n)))/3
C=skew(rng.normal(size=(n,n)))/5;D=sym(rng.normal(size=(n,n)))/5
ts=[.11,.19,.31,.07];Ms=[np.diag(np.exp(-rng.uniform(size=n)))for _ in range(5)]
e=np.ones(n);h=rng.normal(size=n)/3;k=rng.normal(size=n)/7
# Frechet integrals via block exponential
def u(t,V):
    o=np.zeros_like(L);return expm(t*np.block([[L,V],[o,L]]))[:n,n:]
def w(t,V,W):
    o=np.zeros_like(L);return expm(t*np.block([[L,V,o],[o,L,W],[o,o,L]]))[:n,2*n:]
P=[expm(t*L)for t in ts];UA=[u(t,A)for t in ts];UB=[u(t,B)for t in ts];W=[u(t,C)+w(t,A,B)+w(t,B,A)for t in ts]
def f(T,x=e,y=e):
    v=x@Ms[0]
    for a,m in zip(T,Ms[1:]):v=v@a@m
    return v@y
def insert(z):
    T=P.copy()
    for i,V in z.items():T[i]=V
    return T
NB=2*sum(f(insert({i:UA[i]}))for i in range(4))
NA=2*(sum(f(insert({i:W[i]}))for i in range(4))+sum(f(insert({i:UA[i],j:UB[j]}))for i in range(4)for j in range(4)if i!=j)+sum(f(insert({i:UA[i]}),h,e)+f(insert({i:UA[i]}),e,h)for i in range(4)))
def signed(g):
    U=e+g*h+g*g*k
    K=[expm(t*(L+g*(A+B)+g*g*(C+D)))for t in ts]
    return f(K,U,U)-f([v.T for v in K],U,U)
row=[]
for g in [.08,.04,.02,.01,.005]:
    row.append(dict(g=g,first=(signed(g)-signed(-g))/(2*g),second=(signed(g)+signed(-g))/(2*g*g),first_error=abs((signed(g)-signed(-g))/(2*g)-NB),second_error=abs((signed(g)+signed(-g))/(2*g*g)-NA)))
out=dict(scope='synthetic matrix coefficient order audit, not physical camera',NB=NB,NA=NA,rows=row,max_skew_U=float(max(np.linalg.norm(a+a.T)for a in UA)),max_skew_W=float(max(np.linalg.norm(a+a.T)for a in W)))
assert row[-1]['second_error']<row[0]['second_error']/200 and row[-1]['first_error']<row[0]['first_error']/200
Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
