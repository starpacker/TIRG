"""A complete integer/rational verifier. Requires a C++17 compiler."""
from pathlib import Path
import subprocess, tempfile
from check_terminal import a,C,pi,n,I,F,shells,root

S=1<<21
angles=192
rho=F('.68')
t1=F('-.35')
t2=F('-.5')
beta=F('.234')
gamma=F('.21')
b=F('.46')
zs=F(3)

def trial():
    J,g,B,H,_=shells(beta,0,zs,F(16))
    r=(B[3]-18*a*b-162*gamma)/(1-H[3])
    assert (r+162*gamma).hi<0
    p=[18*beta*b-18*a*gamma*g,
       -B[1]-18*beta*gamma-r*H[1]+2*C*gamma*zs,
       I(-b),-B[2]+(1-C)*gamma-r*H[2]]
    E0=B[0]+18*n*gamma+r*H[0]+C*gamma*zs**2
    assert E0.hi<F('-.96165')
    print('E0 upper',float(E0.hi),flush=True)
    return p,E0.hi

def trig(j):
    # Reduced to [0,pi/2]. Cosine is sine with reversed argument.
    q,l=divmod(j,angles//4)
    def sin(l):
        u=(2*l*pi)/angles
        assert u.hi<2
        z=w=u
        for i in range(1,15):
            w=-w*u*u/((2*i)*(2*i+1))
            z=z+w
        # Taylor remainder 2^30 / 30! is smaller than 1e-16.
        eps=F(1,10**16)
        return z+I(-eps,eps)
    c,s=sin(angles//4-l),sin(l)
    c,s=[(c,s),(-s,c),(-c,-s),(s,-c)][q]
    rt=I(root(F(2)),root(F(2))+F(1,10**12))
    return c*rt,s*rt

def records(p):
    ts=[trig(j) for j in range(angles)]
    # Component intervals over the (c,d)-grid. Coefficients affine in c,d.
    basis=[(p[0],p[1]+rho*v*v,(t1-rho*v*v)*v,(t2-rho*v*v)*u) for v,u in ts]
    def encode(t):
        k=(S*t.lo).__floor__()
        assert abs(t.hi-F(k,S))<=F(2,S)
        return k
    rows=[]
    for i in range(12):
        for j in range(12):
            c,d=F(i,4),F(j,4)
            for l,t,u,v in basis:
                row=[encode(w) for w in (l+c*u+d*v,t,p[2],p[3])]
                rows.append(' '.join(map(str,row)))
    return '\n'.join(rows)+'\n'

def verify(code):
    with tempfile.TemporaryDirectory() as td:
        exe=Path(td)/'check_pair'
        cpp=Path(__file__).with_name('pair_riccati.cpp')
        cmd=['g++','-std=c++17','-O3',str(cpp),'-o',str(exe)]
        try:
            subprocess.run(cmd+['-fopenmp'],check=True)
        except subprocess.CalledProcessError:
            subprocess.run(cmd,check=True)
        text=subprocess.run([str(exe)],input=code,text=True,check=True,capture_output=True).stdout
    return list(map(int,text.split()))

def main():
    if not __debug__:
        raise RuntimeError('Do not disable assertions')
    p,E0=trial()
    nodes=records(p)
    data=verify(nodes)
    assert len(data)==angles*12*12
    low=[]
    for i in range(12):
        for j in range(12):
            c,d=F(i,4),F(j,4)
            pos=(12*i+j)*angles
            val=F(sum(data[pos:pos+angles]),1024*angles)
            val+=(rho/2-t1)*c*c+(rho/6-t2)*d*d
            low.append((val,i,j))
    val,i,j=min(low)
    # Maximal mesh errors: integer rounding on X in [-8,8],
    # angular interpolation in the first two coefficients (L1,L2),
    # amplitude interpolation in two convex quadratic terms.
    coefficient=F(2,S)*sum(8**k for k in range(1,5))
    A,F2=F(33),4*rho
    assert (abs(t1)+6*rho+abs(t2)+5*rho)*F('1.415')*F('2.75')<A
    angular=(2*pi.hi/angles)**2/8*(A*F('2.7')+F2*F('7.25'))
    amplitude=(2*rho/3-t1-t2)/64
    full=(val-coefficient-angular-amplitude-E0)/rho
    print('grid',len(data),'worst amplitude indices',i,j,'E',float(val))
    print('errors',*[float(t) for t in (coefficient,angular,amplitude)])
    print('lower bound',float(full))
    assert full>F('1.42')>6*beta
    print('Conjugate pair verified.')
if __name__=='__main__':
    main()
