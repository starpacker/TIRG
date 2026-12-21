"""Add exact stationary controls to the shifted Gaussian resolvent."""
from resolve import *
M={k:F(v) for k,v in json.loads((here/'marks.json').read_text()).items()}
def j1(i,p):
    if len(p)==0:return moment((1,i))
    if len(p)==1:return M['30'+str(i)+str(p[0])]
    assert len(p)==2 and p[0]==1
    return M['40'+str(i)+str(p[1])]
def j2(i,j):return M['41'+str(min(i,j))+str(max(i,j))]
def extended():
    a,d,e=matrices()
    size=len(a)
    for i in range(3):
        a.append(j1(i,()))
        d.append([F(0)]*size)
        seq=[]
        for j in range(-1,3):
            p=phi(j)
            seq.append(sum(z*(j1(i,k)-moment(k+(i+1,))) for k,z in p.items())-a[-1]*a[j+1])
        for j in range(i+1):
            seq.append(j2(i,j)-j1(i,(j+1,))-j1(j,(i+1,))+moment((i+1,j+1))-a[-1]*a[size+j])
        for row,w in zip(e,seq[:-1]):row.append(w)
        e.append(seq)
    for row in d:row.extend([F(0)]*3)
    return a,d,e
def search():
    import numpy as np
    from scipy.optimize import minimize
    a,d,e=[np.array(m,dtype=float) for m in extended()]
    factors=np.array([1,1,.01,.0001,1,.01,.0001])
    a=a*factors
    d=d*factors*factors[:,None]
    e=e*factors*factors[:,None]
    print(a,d,e, np.linalg.eigvalsh(e))
    for n in range(4,8):
        def marginal(u):
            v=np.zeros(7)
            v[0]=1
            v[1:n]=u
            return a@v,v@d@v,np.sqrt(v@e@v)
        def f(u):
            a0,d0,p=marginal(u)
            ch=float(C-1)
            z=float(ell*R)
            y=float(b*C)
            A=z+p*p/d0
            B=a0*p/d0
            C0=a0*a0/d0-y-z*ch
            s=(B+np.sqrt(B*B-A*C0))/A
            if a0-p*s<=0:return float(b*C/ell)
            return float(R)*(s*s-ch)
        y=-np.linalg.solve(e[1:n,1:n],e[1:n,0])
        x=minimize(f,y,method='BFGS').x
        print('trial',x,marginal(x),f(x))
if __name__=='__main__':search()
