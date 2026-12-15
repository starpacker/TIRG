"""Independent identities at static arguments only. No transition samples."""
import math
from fractions import Fraction as Rat
import tail as t
from tail import k,Q,h,index,aux,q,tri,force,wave
from pilot import space,spec
import numpy as np
def constants():
    den=math.lcm(*map(int,Q))
    W={tuple(w%14):den//int(v) for w,v in zip(wave,Q)}
    T={tuple(w%14):1 for w in wave[force.vis]}
    U={tuple(w%14):(den//int(v))*(int(v)-1)**2 for w,v in zip(wave,Q)}
    def conv(A,B):
        out={}
        for (a,b,c),v in A.items():
            for (d,e,f),u in B.items():
                r=((a+d)%14,(b+e)%14,(c+f)%14)
                out[r]=out.get(r,0)+v*u
        return out
    M2=Rat(max(conv(W,W).values()),den**2)
    M3=Rat(max(conv(conv(W,W),W).values()),den**3)
    H=Rat(max(conv(W,T).values()),den)
    J=Rat(max(conv(U,T).values()),den)
    assert M2==sum(Rat(1,int(r)**2) for r in Q)
    assert M3<Rat(697,1000)**2 and M3<Rat(786,1000)**3
    assert H<Rat(1348,1000)**2 and J<Rat(3845,100)**2
    print('M2 M3 H J',*map(float,(M2,M3,H,J)))
    assert len(index)==len(set(index[:,2]))==24
    low=set()
    for i,j,l in index:
        assert not (wave[i]+wave[j]+wave[l]).any()
        assert wave[i]@wave[j]>0
        assert (i,j) not in low and (i,122-j) not in low
        low.add((i,j))
    assert len(low)==24 and np.array_equal(force.wave,wave)
def check():
    constants()
    tmp,moment=force.prepare()
    rng=np.random.default_rng(445270613)
    m=64
    x=aux(rng,m)/np.sqrt(Q)
    y=(1-h*Q)*x+np.sqrt(2*h)*aux(rng,m)
    ux,uy,ell,gx,gy,F,g,sq=moment(x,y,True)
    X=space(x);Y=space(y);D=Y-X
    def compare(key,a,b,err=1e-11):
        e=abs(a-b).max();print(key,float(e));assert e<err
    J=spec((X/2+D/3)*D*D-h*space(gy)*Y*Y/2)-h*(k+1)*gy
    compare('g',g[:,t.I],J[:,t.I])
    compare('U',ux,(X**4).mean((1,2,3))/24)
    compare('grid',ux,(t.grid(x)**4).mean((1,2,3))/24)
    compare('d',Q*x-gx+F,x-spec(X**3)/6+.01*(2*spec(X*space(k*x))-k*spec(X*X)))
    hs=-.5*sq;hs[:,t.W4[61]]+=1
    D1=np.sqrt(abs(hs)**2@t.M+abs(x)**2@t.S+2*(hs[:,t.W4].conj()*x).real@t.H)
    r=aux(rng,m); r[:,~force.vis]=0
    R=space(r)
    adj=r-.5*spec(R*X*X)+.02*(spec(R*space(k*x))+k*spec(R*X)-spec(space(k*r)*X))
    v=t.adj(r,hs,np.column_stack((x,np.zeros(len(x)))))
    compare('adjoint',v,adj)
    d1=0
    for i in range(123):
        u=np.zeros_like(x[:8])
        if i<61:u[:,i]=u[:,122-i]=1/np.sqrt(2*Q[i])
        elif i>61:u[:,i]=1j/np.sqrt(2*Q[i]);u[:,122-i]=-u[:,i]
        else:u[:,i]=1/np.sqrt(Q[i])
        w=space(u)
        delta=u-.5*spec(X[:8]**2*w)+.02*(spec(space(k*x[:8])*w+X[:8]*space(k*u))-k*spec(w*X[:8]))
        d1+=t.norm(delta[:,t.I])
    compare('shell-HS',D1[:8],np.sqrt(d1))
    # Reconstruct both possible accepted endpoints at the arbitrary static y.
    p=-gx+F; d=p+Q*x
    X=x[:,index]; Y=y[:,index]; b=p[:,index]; j=g[:,index]
    A=t.pair(X,X)
    Z=d[:,index]
    R=(h*d+y-(1-h*Q)*x)[:,index]/2
    for u in (0,1):
        U=b+u*j+t.U*X
        V=t.two(X,b)+h*t.pair(b,b)+u*t.two(j,(X+h*b+Y)/2)+t.V*A
        direct=(A*U).real.mean(1)@t.s.T-(X*V).real.mean(1)@t.t.T
        cap=t.rho*(X*A).real.mean(1)[:,0,None]+(A*(Z+u*j)).real.mean(1)@t.alpha.T-(X*(h*t.pair(Z,Z)+u*t.two(j,R))).real.mean(1)@t.t.T
        compare('accepted '+str(u),direct,cap)
    compare('offset',t.L.sum(),0,1e-10)
    # Integrated first derivatives in arbitrary real directions.
    r=aux(rng,m)/np.sqrt(Q)
    y=t.alpha.mean(0)
    m0=t.rho.mean()
    p=t.grad1(y*A)
    w=t.grad1(m0*A+t.two(X,y*(Z+j)))+t.adj(p,hs,np.column_stack((x,np.zeros(len(x)))))
    predicted=(w.conj()*r).real.sum(-1)
    def fun(l):
        L=space(l)
        d=l-spec(L**3)/6+.01*(2*spec(L*space(k*l))-k*spec(L*L))
        B=l[:,index]
        return (t.pair(B,B)*(B*m0/3+y*(d[:,index]+j))).real.mean(1).sum(-1)
    a=1e-5
    compare('first variation',predicted,(fun(x+a*r)-fun(x-a*r))/(2*a),1e-9)
if __name__=='__main__':check()
