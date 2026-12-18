"""Forward norm balls for gate_source/field.c. See SOURCE.md for assumptions."""
from decimal import Decimal, getcontext, ROUND_CEILING
ctx=getcontext()
ctx.prec=48
ctx.rounding=ROUND_CEILING
def D(x):return x if isinstance(x,Decimal) else Decimal(str(x))
def sq(x):return D(x).sqrt().next_plus()
rnd=D('2e-15')
tiny=D('1e-160')
N=D('11.1') # exceeds sqrt(123)
def prod(x,y,m,s):
    return min(x*s,y*m)
class V:
    def __init__(self,x,e=0,b=None,z=None):
        self.x,self.e=D(x),D(e)
        self.b,self.z=D(b if b is not None else x),D(z if z is not None else e)
    def __repr__(s):return ' '.join(f'{t:.4E}' for t in (s.x,s.e,s.b,s.z))
    def cut(s,x=None,b=None):return V(min(s.x,D(x)) if x is not None else s.x,s.e,min(s.b,D(b)) if b is not None else s.b,s.z)
    def round(s,u=rnd):return V(s.x,s.e+u*(s.x+s.e)+tiny,s.b,s.z+u*(s.b+s.z)+tiny)
    def __add__(s,t):
        t=arg(t)
        return V(s.x+t.x,s.e+t.e,s.b+t.b,s.z+t.z).round()
    __radd__=__add__
    def __mul__(s,t):
        t=arg(t)
        return V(prod(s.x,s.b,t.x,t.b),prod(s.x,s.b,t.e,t.z)+prod(s.e,s.z,t.x+t.e,t.b+t.z),
                 s.b*t.b,s.b*t.z+s.z*(t.b+t.z)).round()
    __rmul__=__mul__
    def norm(s,k=True):
        return V(s.x,s.e).round(D('2e-13') if k else D('2e-14'))
    def scale(s,q):
        return V(s.x*D(q),s.e*D(q)).round()
def arg(t):return t if isinstance(t,V) else V(t).round()
def dot(s,t,k=False):
    return V(s.x*t.x,s.e*(t.x+t.e)+s.x*t.e).round(D('2e-13') if k else D('2e-14'))
def expand(s):
    return V(s.x,s.e+D('5e-14')*(s.x+s.e)+tiny,N*s.x,N*s.e+D('4e-13')*(s.x+s.e)+tiny)
def project(s):
    return V(s.x,s.e+D('5e-14')*(s.x+s.e)+tiny)
def run():
    # x of norm <= 6.01. Log W filter implies integral x^4 < 861.
    x=V(6.01,'1.8e-14')
    init=expand(x)
    raw=(dot(x,x)*.3+dot(init*init,init*init,True)*arg(D(1)/24)).round()
    assert raw.e<D('1e-6')
    assert (D('.3')*x.x**2+D(25)+raw.e)*24<D(861)
    x=V('5.42','1.8e-14')
    X=expand(x);Q=x.scale(82);R=expand(Q)
    T=(X*X).cut(29.35)
    W=X*(R+X)
    log=(dot(x,x)*.3+dot(T,T,True)*arg(D(1)/24)).round()
    f=(project(W)*2+project(T).scale(81))*.01
    # Clipping: exact radial projection and rounded remainder.
    F=V('.132',D('.02237')*f.e+D('1e-14'))
    q=dot(F,F)
    V3=T*X
    G=Q+project(V3)*arg(D(1)/6)
    m=(x+G*.001).cut(x.x)
    M=expand(m)
    Qm=m.scale(82);R=expand(Qm)
    Dm=(M+X).cut(G.x*D('.001'),N*G.x*D('.001'))
    Tm=(M*M).cut(66)
    t=Tm+.246
    u=M*(Tm+.738)
    U=(R*t+M*25.98)*.00025+(u*2+X*3*t+V3)*arg(D(1)/12)
    a=project(U)
    b=project(u)
    c=(a+(Qm*.0005+b*arg(D('.001')/12)).scale(82))*.04472135954999579
    s=c.norm(False)
    assert s.e<D('.00001')
    c=c.cut('.401')
    avg=dot(R,u,True)+t.norm()*38.97
    off=dot(M+X,Dm*Dm*Dm,True)+dot(M,Dm,True)*1.476+arg(3)*.246*.246
    mu=((dot(Qm,Qm)+816.942+dot(G,G))*.00025+avg*arg(D('.001')/12)+off*arg(D(1)/24)).round(D('3e-15'))
    tb=dot(m,m)+.246
    sd=(t+tb).norm()
    Z=t*expand(b)+M*tb*1.476
    C=(Z.norm()+sd*V(M.b,M.z)*1.476+m.norm(False)*.168216)*arg(D('.000044721359549995794')/24)
    # Mixed norms H_k = sqrt(E_grid,xi[z^(2k)]). Compare shifted polynomials as L² vectors.
    # t4 pointwise sqrt. For k=3,4 use max bound on lower products.
    H4=V(67,2*(M.x+1+M.e)*M.z+D('3e-13'),3700,2*(M.b+1+M.z)*M.z+D('3e-11'))
    A=V(67,2*(M.x+1+M.e)*M.z+D('2e-11'))
    H6=V(4200,3*(A.x+A.e)*M.z+D('2e-13')*4200)
    H8=V(270000,4*(H6.x+H6.e)*M.z+D('2e-13')*270000)
    z6=H6*H6*arg(D('.001')/144)
    J=(H8*.25+V(sq(A.x),A.e*2)*H6*arg(D('3.331')/6))*arg(D('1e-6')*sq(123))
    # sqrt(Y)=L²(xi) norm of z*(h²Qz−h(z−x)).
    phi=R*.000001+Dm*.001
    Y=V((phi.b+D('.0005'))*(M.x+1),(phi.b+D('.0005')+phi.z)*M.e+(M.x+1)*phi.z,
         (phi.b+D('.0005'))*(M.b+1),(phi.b+D('.0005')+phi.z)*M.z+(M.b+1)*phi.z).round(D('1e-13'))
    p=dot(M,phi,True)+V('.000234','3e-19')
    cross=(tb*28.106151+p*408471)*.000001
    # beta as a Euclidean norm of sqrt(J) and width. J >= .0018.
    Jb=arg('.002042004183')+cross*2
    assert Jb.e<D('1e-6')
    width=arg(sq(408471)*D('1e-6'))*A+Y.norm()*arg(sq(123))
    beta=(V(sq(Jb.x),Jb.e*13)+width).round(D('1e-14'))
    assert beta.e<D('1e-5')
    # normalize c with unit vector perturbation, |c|>=.02499.
    d=V(1,c.e/D('.0249')+D('2.1e-14'))
    def direction(d):
        qd=d.scale(82)
        L=expand(qd)
        u=expand(d)
        a=(qd.scale(82).norm(False)+((H4*u).norm()*82+(H4*L).norm())*.5)*.000001
        return a+(Y*u).norm()+J*d.norm(False)
    L=direction(d)
    tv=expand(d)*.04472135954999579
    uv=expand(d.scale(82))*.04472135954999579
    aa=dot(uv,uv,True)*.00025
    aa=aa+(dot(M*R+12.99,tv*tv,True)+dot(uv*tv,t,True))*.00025
    aa=aa+dot((t+M*X).cut(50),tv*tv,True)*.25
    bb=(dot(R,tv*tv*tv,True)+dot(M*3*uv,tv*tv,True))*.001
    bb=(bb+dot(M*2+X,tv*tv*tv,True))*arg(D(1)/12)
    kk=dot(uv,tv*tv*tv,True)*arg(D('.001')/12)+dot(tv*tv,tv*tv,True)*arg(D(1)/24)
    d=V(F.x,F.e+D('4e-14'))
    n=dot(d,d)
    g=direction(d)
    de=expand(d)
    cen=dot(c,d)+dot(Z,de,True)*arg(D('.000044721359549995794')/24)
    nv=m.norm(False)
    # sqrt(tbar-B) has no cancellation protection when m is very small.
    nv=V(nv.x,nv.e+sq(D('2e-14')))
    rem=(sd*(M*de).norm()*1.476+nv*d.norm(False)*.168216)*arg(D('.000044721359549995794')/24)
    for k,z in zip('M Dm G U c F t u H4 A H6 H8 Y beta width'.split(),[M,Dm,G,U,c,F,t,u,H4,A,H6,H8,Y,beta,width]):print(k,z)
    names='log q mu a beta z C J L c2 c3 c4 n g cen rem'.split()
    rows=[log,q,mu,s,beta,z6,C,J,L,aa,bb,kk,n,g,cen,rem]
    for i,(k,x) in enumerate(zip(names,rows)):
        print(i,k,f'{x.e:.7E}')
    limits='1e-9 1e-11 2e-9 5e-10 1e-10 1e-9 1e-10 1e-10 2e-8 1e-8 1e-9 1e-11 1e-11 5e-11 1e-10 1e-11'.split()
    assert all(x.e<D(limit) for x,limit in zip(rows,limits))
    print("all guards ok")
if __name__=='__main__':run()
