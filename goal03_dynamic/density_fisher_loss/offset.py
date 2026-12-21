"""Absorb the pure zero-mode Gibbs score by a finite primitive. Deterministic screen."""
from baseline import *
import runpy
hd=runpy.run_path(str(here.parent/'hodge_force/check.py'))
zprec=qN[61]
def herm(x,n):
    h=[x*0+1,x]
    for j in range(1,n):h.append(x*h[-1]-j/zprec*h[-2])
    return np.vstack(h[:n+1])
def screen(x,k,widen,ridge):
    z,v=np.polynomial.hermite_e.hermegauss(k+9)
    y=z*sqrt(widen/zprec);t=np.sqrt(v)
    H=herm(y,k+4)
    g=float(hd['e0'])+float(hd['e1'])*H[1]-.412*H[2]-H[3]/6
    w=H[:k]
    mat=(zprec*H[1:k+1]-g*w)
    lhs=(mat*(t*t))@mat.T+ridge*(w*(t*t))@w.T
    rhs=mat@(H[:5]*(t*t)).T
    c=np.linalg.solve(lhs,rhs)
    u=herm(x,max(k+4,4))
    g=float(hd['e0'])+float(hd['e1'])*u[1]-.412*u[2]-u[3]/6
    return u[:5]-c.T@(zprec*u[1:k+1]-g*u[:k]),c.T@u[:k]
def cov(V,M):
    sig=.425192
    b=Counter()
    for (i,j),v in V.items():
        t=Counter()
        for w,k in v.items():
            h=tuple(n for n in w if n!=61)
            t[h]+=k*M[len(w)-len(h)]
        b.update({w:2*r for w,r in combine(t,{tuple(sorted(122-u for u in w)):x for w,x in t.items()}).items()})
    g=norm(b)
    return b[()],g
def calc(V):
    z,v=np.polynomial.hermite_e.hermegauss(32)
    x=z/sqrt(zprec);v=v/sqrt(2*np.pi)
    vals=[]
    for k,w,r in [(1,1,1),(2,1.5,0),(3,2.,0),(4,2.,0),(6,2.,0),(6,2.,.5),(6,2.,2),(6,2.,4),(8,2.,1),(10,2.,.5),(10,2.,.1),(12,2.,0)]:
        a,b=screen(x,k,w,r)
        out=[]
        for t in a,b:
            u,y=cov(V,t)
            m=u@v; sd=sqrt(y@v-m*m)
            out.append([m,sd,m+.425192*sd])
        vals.append([k,w,r]+out)
    return vals
if __name__=='__main__':
    table={}
    with engine()as dll:
        for s in [1,-1]:
            d,r=forward('A',s,dll)
            t=calc(r)
            print(s,flush=True)
            for k,w,p,u,v in t:print(k,p,*[round(i,5)for i in u+v],flush=True)
            table[str(s)]=t
    if '--store'in sys.argv:
        with (here/'offset.json').open('x')as fp:json.dump(table,fp,indent=1);fp.write('\n')
