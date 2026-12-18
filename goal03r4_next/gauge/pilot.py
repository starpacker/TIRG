"""Static sign-screening only, no simulation or confidence claim."""
import os,sys
from pathlib import Path
base=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(base/'goal03r3/weakdual/hidden'))
from diagnostic import st,np,ether,fourier,real,K
def fields(x):
    def active(s):
        f=st.space(s)
        return .01*(2*st.spec(f*st.space(s*K))[:,st.ix]-K*st.spec(f*f)[:,st.ix])
    def clip(v):return v/np.maximum(1,np.sqrt(st.norm(v))/7.5)[:,None]
    xp=np.where(st.hi,0.,x)
    fr=active(xp)
    fr[:,st.hi]=0
    ft=active(x)
    fr[:,61]=ft[:,61]
    fr=clip(fr)
    _,U,G,W,J=st.action(x)
    t,s=ether.trials(x)
    true=np.exp(.3*st.norm(x)-U)*np.clip(t[:,15],.25,12)
    ref=np.exp(.3*st.norm(x)-W)*np.clip(s,.25,8)
    return true,ref,clip(ft)-G+J-fr,fr-J+(K+1)*x
def batches(x,V):
    T=np.where(K==45,1.,-1.)
    O=np.ones(123)
    vs=[O,T,V,V*T]
    P,Q,D,N=map(np.stack,zip(*(fields(s*x) for s in vs)))
    D=real(D*np.array(vs)[:,None])
    N=real(N*np.array(vs)[:,None])
    # rows are labels, columns are unobserved samples
    r=P/P.sum(0);q=Q/Q.sum(0)
    KL=lambda r,q:(r*np.log(r/q)).sum(0)
    amp=lambda x:(x*x).sum(-1)
    mean=lambda w,x:np.einsum('gi,gij->ij',w,x)
    def info(a):return KL(a,np.full_like(a,.25))
    d=mean(r,D);n=mean(q,N)
    c=KL(r,q)
    g=.004*np.sum(r*amp(D),0)
    vis=.004*amp(mean(r,D+N)-n)
    nd=.004*np.sum(r*amp(N-n),0)
    gain=.004*np.sum(r*amp(D-d),0)
    full=.004*np.sum(r*amp(D+N-mean(r,D+N)),0)
    err=.004*amp(mean(r,N)-n)
    un=.004*amp(D.mean(0))
    tv=.004*np.mean(amp(N-N.mean(0)),0)
    return np.stack([np.ones(len(x)),c,g,vis,nd,info(r),gain,full,err,un,tv],1)*P.sum(0)[:,None]/4
def test(shells,n=640):
    x=fourier(np.random.default_rng(257076813).normal(size=(n,123)))/np.sqrt(K+1.6)
    for v in shells:
        assert not set(v).intersection([9,18,45])
        V=np.where(np.isin(K,v),-1.,1.)
        cols=np.concatenate([batches(x[i:i+128],V) for i in range(0,n,128)]).sum(0)
        print('V',','.join(map(str,v)) or 'T','C0,Pcost,visible,Qleak,prior,ideal,Vall,cross,unif,refvar',*np.round(cols[1:]*1e3/cols[0],4))
if __name__=='__main__':
    test([[],[81],[27],[54],[27,81],[36,54,72],[27,36,54,72,81],[27,36,54,72,81,0]])
