"""Outer derivative screen on the signed time-integrated tail of one unread root."""
from dilation import *
sys.path.insert(0,str(here.parent/'density_lag_four'))
from tighter import circular,fees
sigma=.4251917227372341
grad=sqrt(5.251417394241615+144*sigma**2-2.88)
def rate(s,p):
    lam=2.974+(9 if s=='a'else 18)
    return min((2*b-(4*(1-1/p)-2*e)*lam)/p for b,e in [(40.497,.68261479),(43.27802432937124,.632310375)])
def functional(s,T,amp):
    # amp[chaos,t] covers the terminal F(t). Physical times T.
    src=json.loads((here/'kernel.json').read_bytes())[s]
    def calc(p):return circular(amp*amp,p)*np.exp(rate(s,p)*T)
    def holder(field):
        return np.min([calc(2*n/(n-2))*val for n,val in [(int(k),v)for k,v in src[field].items()] if n>2],axis=0)
    pure=src['moments']['2']*calc(2)
    mass=sigma*holder('moments')
    angular=2*grad*holder('omega')
    return np.stack([pure,mass,angular])
def segments(T):
    M=np.zeros((len(T)+1,len(T)))
    L=np.polynomial.legendre.legvander(x,steps-1).T*(w*.5)[None,:]*(2.*np.arange(steps)+1)[:,None]
    for i,t in enumerate((0.,*T)):
        for j in range(3):
            if t>=j+1:continue
            if t<=j:z=w*.5
            else:
                a=2*(t-j)-1
                p=np.polynomial.legendre.legvander(a,steps)[0]
                z=np.r_[1-a,(p[:-2]-p[2:])/(1+2*np.arange(1,steps))]*.5@L
            M[i,j*steps:j*steps+steps]=z
    return M
def curves(rows,op,M):
    y=np.zeros((len(branch),8,len(M)))
    for j,k,T,V in rows:
        F=(M@T)[None,:,:,:]@V[:,None,:,:]
        from shape import simplex
        y[j]+=simplex(F.transpose(0,2,1,3).reshape(-1,len(T),8),4).reshape(8,len(M))
    return np.stack([bill(np.sqrt(np.maximum(0,t)),op).sum(axis=1)for t in y.transpose(2,0,1)],axis=1)
def marks(s,A):
    k=(0,0,1)if s=='a'else(0,1,1)
    val=json.loads((here.parent/'density_multiplier_t/inputs.json').read_bytes())['moments'][str(k)]
    norm=lambda p:float(circular(A[:,None]**2,p)[0])
    return [norm(2),norm(4),min(norm(2*p/(p-2))*float(val[str(p)])for p in range(4,25,2)),float(val['2'])]
def run(work):
    sys.path.insert(0,str(adj))
    terms={}
    for s in 'ad':
        rows,op=start(work,s)
        q=2.974+(9 if s=='a'else 18)
        e=np.exp(q*.004*tau)
        M=segments(tau)*e
        M[1:]/=e[:,None]
        # Time-integrated signed tail and prefix.
        M=np.vstack([M,M[1:]-M[:1]/e[:,None]])
        A=curves(rows,op,M)
        now=marks(s,A[:,0]);t=.004*tau
        tail=functional(s,t,A[:,1:31]);head=functional(s,t,A[:,31:])
        print(s,now,tail@weights*.004,head@weights*.004,flush=True)
        terms[s]=dict(mark=now,tail=(tail@weights*.004).tolist(),head=(head@weights*.004).tolist(),profile=A.tolist())
    row=fees([terms['a']['mark'],[0,0,0,0],terms['d']['mark']])
    print(row)
    return dict(terms=terms,aggr=row,charge=row['total']+sum(sum(d['tail'])for d in terms.values()))
if __name__=='__main__':
    ans=run(Path(sys.argv[1]))
    if '--write'in sys.argv:
        with (here/'endpoint.json').open('x')as f:json.dump(ans,f,separators=(',',':'));f.write('\n')
