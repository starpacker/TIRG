"""Evaluate quartic controls against the exact Gaussian translation before the gate."""
import calibrate as cal
from odd import *
import importlib.util
import time
base=Path(__file__).resolve().parent
r=cal.r
spec=importlib.util.spec_from_file_location('diag64',base/'stat.py')
st=importlib.util.module_from_spec(spec)
spec.loader.exec_module(st)
driver=st.setup
def prep():
    global active,baseline,sub,fac,T,odd
    driver()
    T=r.W[:64,:,0].T.copy()
    T[r.obs]=0
    fac=r.op if hasattr(r,'op') else 0
    idx,cut,pairs,Wick,ms,fac,obs,W=cal.poly.settings()
    odd=np.array([len(p)%2 for p in idx])
    # Trial applies only one visible power. Other two powers also appear in the shells.
    sub=T*fac[:,None]
    print('max power',abs(T[obs]).max(),abs(r.LO).max())
def initialize(x,fn):
    global explicit
    _,_,_,G,_,F,_=fn(x,x)
    e=x-h*G
    U=F*h
    zero=np.zeros(len(x))
    Y0=r.form(e/a)-r.form(x)
    P=r.form((e+U)/a)-r.form(x)
    M=r.form((e-U)/a)-r.form(x)
    def N(v):
        return np.split(v@np.column_stack((sub*(1-odd[:,None]),sub*odd[:,None])),2,axis=1)
    base,_=N(Y0)
    v,w=N(.5*(P+M))
    p,t=N(.5*(P-M))
    vis=force.vis
    B=-G[:,vis,None]+F[:,vis,None]*np.array([1.,-1.,0.])
    coef=x[:,vis,None]*2
    out=2.+((coef+h*B).conj()*B).real
    J=h*np.stack([out[:,K[vis]==i].mean(1) for i in r.tri],axis=1)
    # lam times the deterministic shift; other parts already subtracted in S.
    v+=t;w+=p
    hi=lam*np.stack((v,w,v-base),1)
    lo=lam*np.stack([((J[:,:,0]+J[:,:,1])/2)@r.LO, ((J[:,:,0]-J[:,:,1])/2)@r.LO, ((J[:,:,0]+J[:,:,1])/2-J[:,:,2])@r.LO],1)
    explicit=lo+hi
    return J
def residual(fn,x,y,bx):
    global cache
    if cache is not x:
        cache=x
        cacheJ[0]=initialize(x,fn)
    J0=cacheJ[0]
    _,_,ell,G,Y,F,J=fn(x,y)
    C=gaussian(G,x,y)
    al=np.exp(np.minimum(ell,0))
    E=scalar(y-x+h*G,F)/2
    p=np.exp(-h*norm(F)/4)
    o=C*p*np.sinh(E)
    e=C*p*np.cosh(E)
    D=r.form(y)-bx
    ve,vo=np.split(D@r.RO,2,1)
    lo=r.low(x,y,ell,G,F,J)*al[:,None,None]-lam*J0
    u=.5*((e+o)[:,None]*lo[:,:,0]+(e-o)[:,None]*lo[:,:,1])
    v=.5*((e+o)[:,None]*lo[:,:,0]-(e-o)[:,None]*lo[:,:,1])
    s=(al-lam)[:,None]
    even=s*(e[:,None]*ve+o[:,None]*vo)+u@r.LO
    odd_=s*(e[:,None]*vo+o[:,None]*ve)+v@r.LO
    center=s*((e-C)[:,None]*ve+o[:,None]*vo)+(u-C[:,None]*lo[:,:,2])@r.LO
    return np.stack((even,odd_,center),1)+explicit
cache=None
cacheJ=[None]
if __name__=='__main__':
    st.setup=prep
    # Avoid recursive invocation

    r.residual=residual
    st.pilot(*map(int,sys.argv[1:]),file='translated.npz')
