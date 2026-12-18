"""Deterministic Gaussian contractions for 117-dimensional hidden directions."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'atom_lift'))
from coarea import Fiber, h, s, B, C, n, norm, dot, inverse, four, floor_r
from points import cases
import numpy as np
from scipy.linalg import eigvalsh, cholesky, solve_triangular
from scipy.special import ndtr

def sy(a):return (a+a.T)/2
def sq(a):return np.outer(a,a) if a.ndim==1 else sy(a.T@a)
def peak(a):return eigvalsh(sy(a),subset_by_index=[len(a)-1]*2)[0]
def root(a):return np.sqrt(np.maximum(0,a))
def inner(a,wt,b):return (a.conj().T@(np.ravel(wt)[:,None]*b)).real
def mul(a,b):return np.ravel(a)[:,None]*b
def major(parts,scale=None):
    """Young majorant of squared sum of directional seminorms."""
    if scale is None:scale=np.eye(len(parts[0]))
    r=np.array([max(1e-26,(a*scale).sum()) for a in parts])**.5
    return sum(a/t for a,t in zip(parts,r/r.sum()))

class Basis(Fiber):
    def __init__(self,size=13):
        super().__init__(size)
        k=self.wave[:,self.P>0].T
        k=np.array([v for v in k if tuple(v)>tuple(-v)])
        self.keys=np.vstack(([0,0,0],k,k))
        a=(self.wave.reshape(3,-1).T@k.T)*(2*np.pi/size)
        self.U=np.column_stack((np.ones(len(a)),np.sqrt(2)*np.cos(a),np.sqrt(2)*np.sin(a)))
        self.ids=tuple(self.keys.T)
        self.q=self.Q[self.ids]
        self.R=np.diag(self.q)
        self.eye=np.eye(n)
        assert np.max(abs(self.U.T@self.U/len(a)-self.eye))<2e-14
        self.T=[self.K2.copy()]
        for j in [1,2]:
            w=np.zeros_like(self.Q)
            np.add.at(w,self.sums,self.addq**j)
            self.T.append(w)
    def to(self,v):return self.U.T@v.ravel()/len(self.U)
    def grid(self,c):return (self.U@c).reshape(self.P.shape)
    def spec(self,v):
        return np.fft.fftn(v.reshape(*self.P.shape,-1),axes=(0,1,2),norm='forward').reshape(v.shape)
    def M(self,f):return sy(inner(self.U,f,self.U))/len(self.U)
    def camera(self,arm):
        axes=[[1,0,0],[1,1,0],[1,2,0] if arm=='A' else [2,1,0]]
        self.vis_idx=np.any((self.keys[:,None]==np.array(axes)).all(-1),axis=1)
        assert self.vis_idx.sum()==6
        self.E=self.eye[:,~self.vis_idx]
        self.J0=self.J@self.E
        self.Pv=self.vis_idx[:,None]*self.J0/s
        self.W=self.J0-s*self.Pv
        self.K=sy(np.eye(self.E.shape[1])-sq(self.W))
        self.Ki=np.linalg.inv(self.K)
        self.Ch=solve_triangular(cholesky(self.K,lower=True),np.eye(len(self.K)),lower=True)
    def prepare(self,x):
        self.m0=m=x-h*self.G(x)
        self.local(x,m)
        c0,c,_,_=self.moments(x,m,0*x,0*x)
        self.a=norm(c)
        self.c=self.to(c)
        self.u=self.c/self.a if self.a>0 else self.eye[:,0]
        self.d0=norm(c0)
        self.mu0,mu6=self.Dmean(x,m)
        self.muD=self.mu0+mu6
        self.rem=self.nonlinear()
        herm=None if self.d0<=1e-13 else self.hermite(x,m,c0/self.d0)
        self.herm=herm
        self.rlo=floor_r(self.mu0,self.d0,self.rem,herm)
        self.beta=self.rem+self.h6/np.sqrt(2)
        self.rhi=min(1,(self.muD+np.sqrt(self.muD**2+self.a**2+self.beta**2))/2)
        t=self.t
        R=self.R
        self.Hx=R+self.M(x*x)*.5
        self.J=self.eye-h*self.Hx
        self.gx=-h/2*self.Hx@self.to(self.G(x))+self.to((m**3+3*B*m-3*m*x*x+2*x**3)/12)
        self.Mt=Mt=self.M(t)
        self.XZ=self.M((t-x*x)/4)
        self.H0=h/2*(R@R+sy(R@Mt)+self.M(m*self.lin(m)+C))-self.M(t-m*x)*.5
        v=self.proj(m**3+3*m*B)
        self.Fm=Fm=self.spec(mul(m,self.U))
        self.Hm=self.H0+h/24*(2*self.M(m*v)+3*Mt@Mt+6*s*s*self.M(inverse(self.K2*four(t)))
                      +12*s*s*inner(Fm,self.K2,Fm)+6*s**4*np.diag(self.K3[self.ids]))
        self.D2=sy(s*s*self.Hm)
        self.hfl=self.fluct()
        # Three terms from the sixth-degree piece of D.
        t8=m**8+28*B*m**6+210*B**2*m**4+420*B**3*m*m+105*B**4
        k2=lambda t:inverse(self.K2*four(t))
        a1=self.M(np.sqrt(self.t4)*k2(np.sqrt(t8)))
        a2=n*self.M(v*v+9*s*s*k2(t*t)+18*s**4*n*k2(m*m)+6*s**6*self.K4)
        a3=n*np.sqrt(n)*np.sqrt(self.t4.mean())*self.M(np.sqrt(t8))
        self.high=[a1,a2/36,a3/4]
    def fluct(self):
        """Exact E[(H_P0−E H_P0)^2] in real Fourier coordinates."""
        Fm=self.Fm
        Ff=self.spec(mul(self.f,self.U))
        K0=inverse(self.P)
        KL=inverse(h*h*self.Q-h*self.P)
        KLL=inverse((h*h*self.Q-h*self.P)**2)
        def pair(d,first,second):
            k=inverse(self.P*self.Q**d)
            return sum(inner(a,four(k*l).real,b) for a,l,b in first)*s*s+np.diag(four(k*second).real[self.ids])*s**4
        def aa(d):return pair(d,[(Fm,4*K0,Fm)],2*K0*K0)
        def ab(d):return pair(d,[(Fm,2*KL,Fm),(Fm,2*K0,Ff)],2*K0*KL)
        bb=pair(0,[(Ff,K0,Ff),(Fm,KL,Ff),(Ff,KL,Fm),(Fm,KLL,Fm)],K0*KLL+KL*KL)
        R=self.R
        return sy(bb+h*h*sy(R@ab(0)+ab(1))+h**4/4*(R@aa(0)@R+2*sy(R@aa(1))+aa(2)))
    def gram(self,W):
        m=self.m0
        b=self.E
        mu=self.gx@b+self.c@W/s
        Y=s*(self.XZ@b+self.Hm@W)
        r=h*h*self.R@W-h*(W-b)
        mw=mul(m,self.U@W)
        psi=mul(self.f,self.U@W)+mul(m,self.U@r)
        A=self.spec(mw);D=self.spec(psi)
        t0,t1,t2=self.T
        G2=sy(inner(D,t0,D)+2*h*h*sy(inner(D,t1,A))+h**4*inner(A,t2,A))/2
        F=r-h*W
        G3=s*s*sy(inner(F,self.K3[self.ids],F)+2*h*h*sy(inner(W,self.L3[self.ids],F))+
                  h**4*inner(W,self.M3[self.ids],W))/6
        self.A2=(mw,psi)
        hi=[h**4*sy(W.T@T@W)/2 for T in self.high]
        return mu,Y,G2,G3,hi
    def act(self,v):
        mw,psi=self.A2
        return (self.U.T@(mul(self.U@v,psi)+h*h*mul(self.U@(self.R@v),mw))
               +h*h*self.R@(self.U.T@mul(self.U@v,mw)))/len(self.U)
    def tangent(self,Y,G2,G3,hi):
        """Tangent-flow correction includes the complete second chaos before bounding."""
        u,M=self.u,self.D2
        Z=(Y-np.outer(u,u@Y))/self.a
        A=M@u
        Lam=M@M+(A@A)*self.eye-2*(A@u)*M+2*sq(A)
        second=sy(G2+Z.T@Lam@Z+2*Z.T@(M@self.act(u)-self.act(A)))
        hfl=self.hfl
        third=1.5*sy(Z.T@(hfl+(u@hfl@u)*self.eye)@Z)
        tail=1.5*self.h6**2*sq(Z)
        return [major([second+major([G3,third],self.Ki)]+hi+[tail],self.Ki),second,third,tail]
