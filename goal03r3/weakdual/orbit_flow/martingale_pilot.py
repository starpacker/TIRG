"""Separate static design points, no integration claims."""
import hidden as h
from hidden import ether,st,np,K
def raw(x):
    H=lambda x:np.where(st.hi,x,-x)
    A=st.action
    def active(s):
        f=st.space(s)
        return .01*(2*st.spec(f*st.space(s*K))[:,st.ix]-K*st.spec(f*f)[:,st.ix])
    def clip(v):return v/np.maximum(1,np.sqrt(st.norm(v))/7.5)[:,None]
    F=active(x)
    xp=x.copy()
    xp[:,st.hi]=0
    R=active(xp)
    R[:,st.hi]=0
    R[:,61]=F[:,61]
    F,R=clip(F),clip(R)
    _,U,G,W,J=A(x)
    _,V,GT,WT,JT=A(H(x))
    e=F-R-G+J
    f=H(clip(active(H(x)))+H(R)-GT+JT)
    d=(e-f)/2
    y=d-R*(st.dot(d,R)/st.norm(R))[:,None]
    return np.column_stack([.3*st.norm(x)-U,W-U,.00025*st.norm(R),.0005*st.dot(R,e),.0005*st.norm(y)])

def potential(A,l,x,d):
    M=15*np.sqrt(A)*(2+np.sqrt(A))
    v=16*A*(1+A)
    u=.09*(1.138**2-1)/2
    p=2*l*.95*16*A
    return p,M,l*u*np.sqrt(v)+l*l/2*1.138**2*v+l*1.138*d*120*A*(1+A)/(4*x)
def proposal(data,A,l,x=.14,d=.0006,Q0=.044):
    y,m,a,c,k,ell,delta,w=data.T
    p,M,C=potential(A,l,x,d)
    D=np.minimum(np.abs(c),2)+2*np.maximum(2*a-.008,0)
    b=l*1.138*(x*D+(M-x)*np.maximum(D-d,0))+p*(a+c)-.95*l*np.minimum(k,A)
    T=w*(p*(y*delta+.13*delta*(2*ell+delta))+16*(m*b+30*(b+.00016)**2))
    result=T.mean()/w.mean()+p*Q0+C+16*.027**2/(4*30)
    return result,p*Q0,C,T.mean()/w.mean(),T.std()/w.mean()/1024
def trials(x,r):
    lw,b,a,c,k=r.T
    y,t=ether.trials(x)
    u=np.clip(y[:,15],.25,12)
    v=np.clip(y.mean(1),0,9)
    p=np.clip(t,.25,8)
    m=np.clip(ether.trials(np.where(st.hi,x,-x))[1],.25,8)
    initial=np.clip(np.log(p)-b,-24,6)
    delta=initial-np.clip(np.log((p+m)/2)-b,-24,6)
    return np.stack([u,v,a,c,k,np.log(u)-initial,delta,np.exp(lw)],axis=1)
if __name__=='__main__':
    rng=np.random.default_rng(510823740152)
    rows=[]
    for i in range(24):
        x=h.node(rng,128)
        rows.append(trials(x,raw(x)))
    z=np.vstack(rows)
    print('means',z.mean(0),'RMS',np.sqrt((z**2).mean(0)))
    print('a_o quantiles',np.percentile(z[:,4],[1,5,25,50,75,95,99]))
    for a in (.0004,.0006,.0008,.001,.0012,.0016,.002):
        best=min((*proposal(z,a,l,x,d),l,x,d) for l in np.arange(.1,.61,.05) for x in (.1,.15,.2) for d in (.0004,.0006,.0008))
        print(a,*(round(float(q),8) for q in best))
