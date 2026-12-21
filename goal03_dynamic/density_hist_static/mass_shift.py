"""Screen on a deterministic grid, univariate zero mode fixed, not a certificate."""
from cond import *
from itertools import combinations_with_replacement as cw
z0=H.O
b=F('.824')
q0=q[H.O]
@cache
def inventory(k,cam='A'):
    vis={i for j in view(cam)for i in (j,neg(j))}
    ret=[]
    for d in (2,3):
        for w in ow.words(k,d):
            if z0 in w or not set(w)-vis:continue
            ret.append((w,[(i,w[:w.index(i)]+w[w.index(i)+1:])for i in set(w)-vis]))
    return ret
def C(z):
    f=z*z-1/q0
    rows={():F()}
    for i in K:
        if i==z0:continue
        rows[i,]=F()
        for j in K:
            if j<i or j==z0:continue
            k=diff(i,neg(j))
            if k in K:rows[i,j]=H.g(k,i,j)-z/2
    return rows
def update(dll,z):
    c=C(z)
    assert not dll.mode(len(c),rec(c))
    return c[()]
def Mpre(k,s,z,m,cam='A',zeta=F(1),add=F()):
    ret={}
    for w,ll in inventory(k,cam):
        d=len(w)
        if d==3:y=F(-1,2)
        else:y=2*(H.g(k,*w)+s*(q[w[0]]*H.h(w[0],k)+q[w[1]]*H.h(w[1],k))/2)-z
        def G(i):return q[i]+zeta*(-H.e1-2*H.g(i,i,z0)*z+(z*z-1/q0)/2)+add
        den=sum(G(i)for i in w if not (i in view(cam) or neg(i)in view(cam)))
        for i,W in ll:ret[W]=y/den
    ret[k,]=m
    return ret
def coeff(z):
    m=-(b+z/2)/(q0+b*z/2+z*z/6)
    return m
def testnode(dll,k,s,u,zeta=F(1),add=F()):
    z=F(round(float(u)*10000),10000)
    c=update(dll,z)
    m=coeff(z)
    M=Mpre(k,s,z,m,zeta=zeta,add=add)
    # Idealized visible component removed for the screen.
    L=grams0(dll,M,k,-m*c)
    for _,v in L:
        v[:,1:,:]=0;v[:,:,1:]=0
    B=energy(L,0)
    values=calc(B)
    print(float(z),float(m),float(c),k,s,values[0]**.5,values[1]**.25,values[2]**.125,flush=True)
    return values
def grams0(dll,M,k,c=0):
    assert not dll.shift(0,None)
    assert not dll.frame(len(M),rec(M),0,None,co.encode(k),co.ir(c))
    L=[];dll.cond.argtypes=[ct.c_int]+[ct.c_void_p]*3
    for d in range(1,6):
        n=ct.c_int64()
        x=np.empty((30000,2),np.int32)
        y=np.zeros((30000,5,5))
        rc=dll.cond(d,x.ctypes.data,y.ctypes.data,ct.byref(n));assert not rc,rc
        L.append((x[:n.value].copy(),y[:n.value].copy()))
    return L
if __name__=='__main__':
    with engine('cond.c')as dll:
        dll.mode.argtypes=[ct.c_int,ct.c_void_p]
        n=17
        z,w=np.polynomial.hermite_e.hermegauss(n)
        total=np.zeros(3)
        for i in np.argsort(abs(z)):
            if abs(z[i])>6.9:continue
            r=testnode(dll,view('A')[0],1,z[i]/sqrt(float(q0)))
            total+=r*w[i]/sqrt(2*np.pi)
        print(total,(total[1]+float(sigma)*sqrt(total[2]))**.25)
