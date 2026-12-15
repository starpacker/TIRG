"""Integer film probabilities. Passive MH acceptance + actual rejection + sign change."""
import itertools
from fractions import Fraction as Q
from mpmath import iv
import numpy as np
iv.dps=45
def ivq(q):return iv.mpf(q.numerator)/q.denominator
def power(K,j):return np.linalg.matrix_power(K,j)
def chain(g):
    # Passive proposal row-stochastic, doubly stochastic, not symmetric.
    # Uniform passive target. L corresponds to the shifted proposal ratio.
    R=np.zeros((6,6),dtype=object)
    S=R.copy()
    for i in range(6):
        a=i%3; h=i//3
        for j in range(6):
            b=j%3; k=j//3
            R[i,j]=[9,12,4][(b-a)%3] if k==h else 3
            S[i,j]=R[i,j]*(6+g*(1-2*h)*(a+1)*[0,1,-3][(b-a)%3]) if k==h else 6*R[i,j]
    # Use 12 as the reference multiplier to keep strict positive proposals
    S+=6*R
    assert min(S.flat)>0 and all(x==408 for x in S.sum(1))
    flow=np.minimum(R,R.T)*(S//R)
    reject=408-flow.sum(1)
    K=flow+np.diag(reject)
    assert min(reject)>0 and all(K.sum(1)==408)
    return K,flow
def read(arm):
    # Field sign swap i<->i+3 leaves A invariant, conjugates B by a label involution.
    return np.array([[1+7*int(k==((i if i<3 or arm=='A' else -i)%3)) for k in range(3)] for i in range(6)],dtype=object)
one=np.ones(6,dtype=object)
def fold(g,arm):
    K,C=chain(g)
    Delta=C-C.T
    assert np.array_equal(Delta,K-K.T)
    b=[one]
    for i in range(64):
        b.append(K.T@b[-1])
    assert np.array_equal(b[48]-408**48*one,-sum(408**(47-i)*power(K.T,i)@Delta@one for i in range(48)))
    P=power(K,4)
    assert np.array_equal(P-P.T,sum(power(K,i)@Delta@power(K.T,3-i) for i in range(4)))
    bp=[b[48+min(i,16-i)] for i in range(17)]
    D=[408*bp[i][:,None]*K-K.T*bp[i+1][None,:] for i in range(8)]
    assert all((one@d==0).all() for d in D)
    E=read(arm)
    def right(movie):
        z=[None]*17
        z[-1]=E[:,movie[4]]
        for j in range(15,-1,-1):
            z[j]=K@z[j+1]
            if j%4==0:z[j]*=E[:,movie[j//4]]
        return z
    def wings(movie):
        l=P.T@(E[:,movie[1]]*(P.T@(E[:,movie[0]]*b[48])))
        r=P@(E[:,movie[3]]*(P@E[:,movie[4]]))
        return l,r
    mass={}
    atoms={}
    wing={}
    for y in itertools.product(range(3),repeat=5):
        z=right(y)
        mass[y]=b[48]@z[0]
        a,r=wings(y)
        wing[y]=a*E[:,y[2]]*r
        assert mass[y]==sum(wing[y])
        L=right(y[::-1])
        atoms[y]=[]
        for i,d in enumerate(D):
            l=L[16-i]
            v=l@d@z[i+1]
            assert v==((l[:,None]-l[None,:])*d).sum(0)@z[i+1]
            atoms[y].append(v)
    total=6*408**64*10**5
    assert sum(mass.values())==total
    for y,p in mass.items():
        a=atoms[y];c=atoms[y[::-1]]
        # Each column-centered defect has denominator 408^(50+i)
        assert 408**8*(p-mass[y[::-1]])==sum((u-v)*408**(7-i) for i,(u,v) in enumerate(zip(a,c)))
    return mass,wing,total
def block(arm):
    K,_=chain(1);T,_=chain(-1)
    Be=K+T;Bo=K-T
    V=np.block([[Be,Bo],[Bo,Be]])
    def propagate(j):
        b=np.r_[one,0*one]@power(V,j)
        assert (b[:6]+b[6:]==2**j*(one@power(K,j))).all()
        assert (b[:6]-b[6:]==2**j*(one@power(T,j))).all()
        return b
    b=propagate(48)
    E=read(arm)
    pp,parts,Z=fold(1,arm);pm,_,_=fold(-1,arm);p0,_,_=fold(0,arm)
    P=power(V,4)
    qsum=Q(0);norm=Q(0);loss=Q(0);centerloss=Q(0);trial=Q(0);gap=Q(0)
    I=iv.mpf(0)
    for y,p in pp.items():
        a=b.copy()
        for j,readout in enumerate(y):
            if j:a=a@P
            a*=np.tile(E[:,readout],2)
        assert sum(a)==2**64*p and sum(a[:6])-sum(a[6:])==2**64*pm[y]
        z=y[::-1]
        assert p0[y]==p0[z]
        q=pp[z];m=Q(p+q,2*Z);x=Q(p-q,p+q)
        # Dominant density B(y) constant over the film alphabet.
        u=Q(p-q,8*max(pp.values()))
        qsum+=m;norm+=m*x*x
        I+=ivq(m*x)*iv.log(ivq(Q(p,q)))
        loss+=m*(x-u)**2
        trial+=m*(2*x*u-u*u)
        for j,k in zip(parts[y],parts[z]):
            w=Q(j+k,2*Z)
            h=Q(j-k,j+k)
            centerloss+=w*(h-u)**2
            gap+=w*(h-x)**2
    assert (pp==pm)==(arm=='A') and qsum==1 and loss+trial==norm
    assert centerloss==loss+gap and gap>0
    assert I>2*ivq(norm)>0 and trial>0
    # Ratio-free centered wedge. B=2*integral c_L c_R, c=(past+future)/2.
    cc={}
    for h in range(6):
        for j in range(3):
            T=sum(parts[y][h] for y in pp if y[2]==j)
            for a in range(3):
                for b in range(3):
                    l=sum(parts[y][h] for y in pp if y[:3]==(a,b,j))
                    r=sum(parts[y][h] for y in pp if y[2:]==(j,b,a))
                    cc[h,j,a,b]=(l+r,T)
    Bsum=Q(0);approx=Q(0);n=12
    for y,p in pp.items():
        q=pp[y[::-1]];m=Q(p+q,2*Z);x=Q(p-q,p+q);u=Q(p-q,8*max(pp.values()))
        B=Q(0)
        for h in range(6):
            l,T=cc[h,y[2],y[0],y[1]];r,_=cc[h,y[2],y[4],y[3]]
            B+=Q(l*r,2*T*Z)
        assert m<=B
        Bsum+=B
        z=1-2*m/B;v=Q(1);w=z
        for j in range(2,n+1):v,w=w,2*z*w-v
        term=m*(x-u)**2*(1-(1-w)*B/(2*n*n*m))
        assert 0<=m*(x-u)**2-term<=B/(n*n)
        approx+=Q((term*10**40).__floor__(),10**40)
    assert Bsum==2 and 0<=loss-approx<=Q(2,n*n)+Q(243,10**40)
    print('exact positive residual partial',float(approx),'remainder',float(loss-approx))
    print(arm,'KL',I)
    print('Q, trial, E, center-conditioned E, projection gain',*[float(t) for t in (norm,trial,loss,centerloss,gap)])
if __name__=='__main__':
    for arm in 'AB':block(arm)
