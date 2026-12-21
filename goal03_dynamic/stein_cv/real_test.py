"""Fixed real Fourier directions and a spatial grid cross-check. No random inputs."""
import os
for env in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[env]='1'
import numpy as np
from verify import S,neg,R,C,d,base,K,ell,o,q,b,e0,e1,m,pairs,json
assert __debug__

n=len(S)
position={v:j for j,v in enumerate(S)}
origin=position[o]
U=np.zeros((n,n),complex)
U[origin,origin]=1
for i,s in enumerate(S):
    j=position[neg(s)]
    if i<j:
        U[i,i]=U[j,i]=1/np.sqrt(2)
        U[i,j]=1j/np.sqrt(2)
        U[j,j]=-U[i,j]
assert abs(U.conj().T@U-np.eye(n)).max()<1e-14
rates=np.array([float(q(k)) for k in S])
assert abs(rates[:,None]*U-U*rates[None,:]).max()<1e-13

def exact_data():
    out=list(pairs)
    labels={k:i for i,k in enumerate(out)}
    rows=[(position[i],position[j],labels[k],float(R(i,j)),float(C(i,j)),
           position.get(k,origin),float(C(i,j)*(base(k)-d(i,j))) if k in position else 0.)
          for k in out for i,j in pairs[k]]
    a,j,t,r,c,z,w=zip(*rows)
    return list(map(np.array,(a,j,t,r,c,z,w))),np.array([float(ell(i)) if i!=o else 0. for i in out])


(I,J,T,r,c,F,w),ls=exact_data()
l0=float(ell(o))
shift=np.bincount(I,(l0*r+c*c*ls[T])/rates[J],minlength=n)
def value(p,x):
    # Signed complex Fourier coordinates of two real fields.
    u=p[I]*x[J]
    g=c*u
    h=np.bincount(T,g.real)+1j*np.bincount(T,g.imag)
    p2=abs(p)**2
    m0=-float(e1)*sum(p2/rates)
    m1=np.dot(w,(np.conj(p[F])*u).real)
    m2=ls@(abs(h)**2)+l0*(r@(abs(u)**2))-shift@p2
    return m0+m1+m2


def second_divergence():
    # G in real coordinates gives |p^T G x|^2. Mixed derivatives leave
    # |sum G_aa|^2 and sum conj(G_ab) G_ba.
    ans=0.
    rows=[[(k,y[k]) for k in np.flatnonzero(y)] for y in U]
    ptr=0
    for label,L in enumerate(ls):
        G=np.zeros((n,n),complex)
        while ptr<len(T) and T[ptr]==label:
            for i,v in rows[I[ptr]]:
                for j,u in rows[J[ptr]]:G[i,j]+=v*u*c[ptr]
            ptr+=1
        ans+=L*(abs(np.trace(G))**2+np.vdot(G,G.T).real)
    assert ptr==n*n
    # The auxiliary term is diagonal also in the real basis, because r is radial.
    return ans+2*l0*sum(r[I==J])


N=13
id3=tuple(np.array(S).T%N)
wave=np.array(S).T
def spatial(y):
    a=np.zeros((N,)*3,complex)
    a[id3]=y
    f=np.fft.ifftn(a)*N**3
    assert abs(f.imag).max()<1e-10
    return f.real


def drift(x):
    # Use physical gradients and B; no Wick kernels on the right.
    z=x.copy()
    z[origin]+=float(b)
    f=spatial(z)
    energy=sum(spatial(3j*k*z)**2 for k in wave)
    B=-(1+rates-float(m))*z+np.fft.fftn(.02*energy-f**3/6)[id3]/N**3
    B[origin]-=float(e0)
    return B+rates*x


def compare(field,dd):
    x=U@field
    a=rates*x
    left=value(a,x)+dd
    right=-np.vdot(a,drift(x)).real
    for j,u in enumerate(U.T):
        left-=rates[j]*value(u,x)
        # Exact central differences and quadratic polarization with a held fixed.
        left-=(value(a+u,x+u)-value(a-u,x+u)-value(a+u,x-u)+value(a-u,x-u))/4
        # Richardson cancels the cubic term exactly in real arithmetic.
        D=8*(drift(x+u)-drift(x-u))-(drift(x+2*u)-drift(x-2*u))
        right+=np.vdot(u,D).real/12
    assert abs(left-right)<1e-9
    return [round(float(x),7) for x in (left,right)]


def run():
    k=np.arange(n)
    dd=second_divergence()
    fields=[np.zeros(n),(k==origin)*1.1,((37*k+3)%23-11)/160,((k*k+7*k+4)%17-8)/93]
    return dict(real_directions=n,grid_side=N,double_divergence=round(float(dd),7),
                fixed_checks=[compare(z,dd) for z in fields],abs_difference_lt='1e-9')


if __name__=='__main__':print(json.dumps(run(),indent=1))
