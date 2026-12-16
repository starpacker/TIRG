from envelope import *
def grid():
    t=np.r_[np.arange(.125,2,.125),np.arange(2.,6.1,.25)]
    a=np.arange(.75,3.76,.25)
    return np.array([(u,v) for u in t for v in a if .08<=u/v<=2.5])
def price(x,probs,cap,details=False):
    # Two truncated scores per test, price second moment tail of a single upper.
    i=np.argsort(x)
    m=np.minimum.accumulate(probs[i])
    take=i[np.r_[True,m[1:]<m[:-1]]]
    y=x[take]
    prev=np.r_[1,probs[take][:-1]]
    diff=np.diff(np.maximum(0,np.r_[0,y*y]-cap))
    cost=prev*diff
    if details:
        for k in np.argsort(-cost)[:8]:print('cost, amp, prob, row',cost[k],y[k],prev[k],take[k])
        print('last',y[-1],probs[take[-1]])
    return cost.sum()
class Layout:
    def __init__(self):
        with np.load(base/'forms.npz') as a:self.w=a['weight'];self.LO=a['LO']
def calc(raw,formal=2**23,margin=1.,f=upper):
    env=Layout()
    t,b=grid().T
    nr=len(raw[0])
    idx=np.array([1,4,16,64,256])
    idx=idx[idx<=nr]
    ans=[]
    for a in range(0,nr,256):
        pack=[v[a:a+256] for v in raw]
        v=f(env,pack,t/b,t)
        if not ans:best=v
        else:best=np.vstack([best,v])
        best=np.sort(best,axis=0)[-idx[-1]:]
        ans.append(1)
    v=best[-idx]
    p=betaincinv(idx,formal-idx+1,1-np.exp(-17))
    q=ndtri(np.minimum(1,p[:,None]*np.exp(b*b)))
    pp=ndtr(q-t)
    print('pilot size',nr,'budget',formal,'stats projected at the same ranks, optimistic')
    for j in range(2):
        amp=margin*v[:,j]
        for p0 in (1e-3,1e-5,1e-6,1e-7,1e-8,1e-9,1e-10,1e-11,1e-12,1e-14,1e-18,1e-22):
            m=np.where(pp>p0,np.inf,amp)
            i,h1=np.unravel_index(m.argmin(),amp.shape)
            print('%5g %10.3g %2d %.2f %.2f'%(p0,m[i,h1],idx[i],t[h1],b[h1]))
        print('price')
        for cap in [25000,50000,100000,200000,400000,800000,1600000]:
            e=price(amp.ravel(),pp.ravel(),cap,False)
            fee=10*cap/.9/4194304
            print('cap %7d tail %.3g log %.3g'%(cap,e,fee))
if __name__=='__main__':
    with np.load(base/'envelope.npz') as a:calc(list(a.values()))
