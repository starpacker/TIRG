"""Fixed radial secants in the full seven-dimensional block. Python 3, numpy, scipy, g++."""
from pathlib import Path
from check_terminal import F
from check_static import a,b,gamma,C,n,beta,zstar,shells,I
import subprocess,tempfile
import numpy as np
from scipy.optimize import linprog
R=10
M=40
K=106
from scipy.linalg import eigvalsh_tridiagonal
from scipy.optimize import minimize_scalar
x=np.arange(-16,16.01,.16)
off=np.full(len(x)-1,-4/.16**2)
def choose(v,r):
    f=x*(.541116-.556*r*v**3+x*(-1.064712+.556*v*v+x*(-.216+.141122*x)))+8/.16**2
    g=x*(4.212+x*(-.078+x*(-1-.0011*x)))
    def objective(a):
        return -eigvalsh_tridiagonal(f+a*g,off,select='i',select_range=(0,0))[0]-2.67*a
    return F(round(minimize_scalar(objective,bounds=(0,1.6),method='bounded',options={'xatol':.01}).x*1000),1000)
def trial():
    out=[]; bonus=[]
    for i in range(R+1):
        r=F(i,16)
        for j in range(-K,K+1):
            v=F(j,M)
            eta=choose(float(v),float(r))
            assert 0<=eta<=F("1.6")
            p=[F('.541116')-F('.556')*r*v**3+F('4.212')*eta,
               F('-1.064712')+F('.556')*v*v-F('.078')*eta,
               F('-.216')-eta,F('.141122')-F('.0011')*eta]
            out.append(' '.join(str((a*2**21).__floor__()) for a in p))
            bonus.append(F('2.67')*eta+F('.556')*r*r*v**4/3)
    with tempfile.TemporaryDirectory() as td:
        exe=Path(td)/'check'
        cpp=Path(__file__).with_name('radial_riccati.cpp')
        subprocess.run(['g++','-O3','-std=c++17','-fopenmp',str(cpp),'-o',str(exe)],check=True)
        values=subprocess.run([str(exe)],input='\n'.join(out),text=True,capture_output=True,check=True)
    vals=[(F(int(k),1024)+q+F('.171276'))/F('.556') for k,q in zip(values.stdout.split(),bonus)]
    return np.array([(val*10**6).__floor__() for val in vals],dtype=np.int64).reshape(R+1,2*K+1)
def angular(J):
    nodes=np.arange(-K,K+1)/M
    dx=np.arange(0,246)*.01
    def angularrow(d):return np.array([np.ones_like(d),d*d,d**4,d**6-95*d**4/9])
    A=angularrow(dx)
    vals=[]
    for i,row in enumerate(J):
        line=[]
        for j in range(-200,201):
            t=j/200
            c=2*t/(1+t*t);s=(1-t*t)/(1+t*t)
            y=(np.interp(c+s*dx,nodes,row)+np.interp(c-s*dx,nodes,row))/2
            opt=linprog([-1,-1,-2.5,160/9],A_ub=A.T,b_ub=y,bounds=[(None,None)]*2+[(None,0),(0,None)])
            line.append(opt.x)
        line=np.array(line)
        vals.append(line)

    return np.array(vals)
def certify(J,V):
    S=10**6; N=600; U=400
    d=np.arange(981,dtype=np.int64)[None,:]
    t=np.arange(-N,N+1,dtype=np.int64)[:,None]
    den=(N*N+t*t)*U
    def index(sign):
        num=M*(2*N*t*U+sign*(N*N-t*t)*d)
        i=num//den
        assert i.max()<K and i.min()>=-K
        return i+K,num%den
    d1=index(1);d2=index(-1)
    def values(data,k):
        i,b=k
        return (data[i]*(den-b)+data[i+1]*b)//den
    best=10*S
    for row,dual in zip(J,V):
        data=row
        assert np.max(abs(data))<16*S
        assert np.abs(np.diff(data)).max()*M<10*S
        y=(values(data,d1)+values(data,d2))//2
        w=np.rint(dual*S).astype(np.int64)
        assert np.max(abs(w))<5*S and np.max(w[:,3])<=S//5 and np.min(w[:,2])>=-S and np.max(w[:,2])<=0 and np.min(w[:,3])>=0
        a,b,c,e=[w[(t+601)//3,j] for j in range(4)]
        # round polynomial evaluations up
        up=lambda z: -((-z*d*d)//(U*U))
        poly=a+up(b+up(c-(95*e)//9+up(e)))
        low=a+b+(5*c)//2-(160*e+8)//9
        best=min(best,int(np.min(low-np.max(poly-y,axis=1,keepdims=True))))
    print('grid lower',best/S)
    return best/S

if __name__=='__main__':
    if not __debug__: raise RuntimeError
    _,g,B,H,_=shells(beta,0,zstar,F(16))
    k=(B[3]-18*a*b-162*gamma)/(1-H[3])
    p=[18*beta*b-18*a*gamma*g,-B[1]-18*beta*gamma-k*H[1]+2*C*gamma*zstar,I(-b),-B[2]+(1-C)*gamma-k*H[2]]
    E0=B[0]+18*n*gamma+k*H[0]+C*gamma*zstar**2
    assert E0.hi<F('-.171276') and (k+162*gamma).hi<0
    assert all((v-F(t)).norm()<F('0.0000002') for v,t in zip(p,['.541116','-1.064712','-.216','.141122']))
    heat=[(18*a*h).lo for h in shells(beta,0,F(3),F(40))[3]]
    assert all(v>F(t) for v,t in zip(heat,['2.67','-.078','-.0011','-.0017']))
    J=trial()
    V=angular(J/1e6)
    lo=certify(J,V)
    assert lo>1.49
