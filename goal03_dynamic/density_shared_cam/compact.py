"""Exact shifts for the camera certificate with two affine controls."""
from charge import *
from os import environ
environ['OPENBLAS_NUM_THREADS']='1'
sys.path[:0]=[str(root.parent/p)for p in ('density_mark_center','density_extra_freq')]
import low as prefix
from project import raw1
from low import ce
from math import prod
def low_rows():
    H,g,R,a,w=ce.low()
    J=list(raw1())
    prefix.xi=[v if prefix.q[i]-prefix.q[61]in(9,18,45)else F() for i,v in enumerate(prefix.xi)]
    h=H[:848];a=a[:848];w=w[:848]
    assert h==list(g)
    z,P,ng=prefix.low(h,g,a,w)
    assert ce.up(ng)==cam['N_g']
    out=[]
    for i,(k,u,mass,p0) in enumerate(zip(h,a,w,P)):
        lam=F(ce.c.rate(k),500)
        zz=z[k]/prod(prefix.q[j]for j in k)
        out.append((lam,mass,u,J[i],R[i],p0,zz))
    return out,ng
W=F('1.35')
b1=144*k1
def qform(n):return [[F()for i in range(n)]for j in range(n)]
def outer(A,v,w):
    for i,x in enumerate(v):
        if x:
            for j,y in enumerate(v):A[i][j]+=x*y*w
def exact():
    rows,ng=low_rows()
    # Source coefficients in basis (1,v,t,s), and parallel compact-center difference versus Q0.
    D=qform(4);q=qform(4);gap=qform(7)
    D[0][0]=F(cam['direct']);D[0][2]=D[2][0]=D[2][2]=D[0][0]
    q[0][0]=W*ng/2
    for lam,m,g,j,r,pg,z in rows:
        d=lam-144 if lam else F('2.88')
        d0=d+(ell0/k0*lam if lam>144 else 0)
        d1=d+(ell1/k1*lam if lam>144 else 0)
        one=int(not lam)
        # Explicit target S and coefficient z chosen before applying the inverse.
        a=r+W*pg if lam else F(cam['constant'])
        u=2*((k1+ell1)*lam-b1)*g if lam else F()
        xi=[a,one,a+u,j+W*z if lam else F()]
        proxy=[a/d1,one/d1,(a+u)/d1,j/d0]
        outer(D,proxy,d/m)
        if lam:
            y=[b-d*c for b,c in zip(xi,proxy)]
            outer(D,y,k1/(ell1*lam*m))
            base_y=(r*(1-d/d0))
            shift_g=2*((k0+ell0)*lam-b0)*g
            c0=[base_y,-r if lam<144 else F(),(r+shift_g)*(1-d/d0),j*(1-d/d0)]
            delta=[c0[0]/(2*ell0)-y[0]/(2*ell1)]+[u0/(2*ell0)for u0 in c0[1:]]+[-u0/(2*ell1)for u0 in y[1:]]
            outer(gap,delta,1/(lam*m))
        outer(D,[1,0,1,0],-a*a/(d1*m))
        q[0][2]-=g*r/(2*m)
        q[2][2]+=((b1-(ell1+k1)*lam)*g*g-g*r-W*g*pg/2)/m
        q[2][3]+=(b1*g*one-j*g/2-W*one*pg/2)/m
        q[3][3]+=(b1-W*z/2)*one/m
    q[2][0]=q[0][2];q[3][2]=q[2][3]
    assert q[2][3]==b1-sum(j*g/(2*m) for lam,m,g,j,r,pg,z in rows)-W*rows[0][5]/2
    assert q[3][3]==b1-W*rows[0][6]/2
    return {k:[[str(v)for v in row]for row in a]for k,a in zip(('direct','Q','gap'),(D,q,gap))}
if __name__=='__main__':
    out=exact()
    path=root/'compact.json'
    if '--write'in sys.argv:
        with path.open('x',encoding='ascii')as g:json.dump(out,g,indent=1);g.write('\n')
    else:assert out==json.loads(path.read_bytes())
    print('Compact source and gap verified')
