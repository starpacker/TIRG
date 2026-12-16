"""Pre-test order-statistic feasibility with projected sample counts."""
from protect import *
from scipy.special import ndtr,ndtri,betaincinv
def grid():
    t=np.r_[0.,np.arange(.1,1.2,.1),np.arange(1.2,2.25,.15),np.arange(2.4,4.21,.2),np.arange(4.5,7.51,.25)]
    pairs=[(0.,0.)]
    for x in t[1:]:
        co=.73+.96*np.sqrt(x)-.06*x
        pairs.extend((x,b) for b in np.arange(.75,3.51,.125) if abs(b-co)<.41 and .08<=x/b<=3.3)
    return np.array(pairs)
ranks=np.array([1,2,4,8,16,32,64,128])
def evaluate(raw):
    t,a=grid().T
    out=[]
    top=np.zeros((128,3,len(t)))
    for i in range(0,len(raw[0]),128):
        x=bound([z[i:i+128] for z in raw],t/np.maximum(a,1e-6),t)
        top=np.sort(np.concatenate([top,x]),axis=0)[-128:]
    return top[-ranks]
def targets(x,p):
    keep=p<1
    x=x[keep];p=p[keep]
    u=np.argsort(x)
    pp=np.minimum.accumulate(p[u])
    ids=u[np.r_[True,pp[1:]<pp[:-1]]]
    return x[ids],p[ids]
def report(y,N,margin=1.,eps=17,tail=1e-20,pers=1.):
    print('N, margin, actual risk, columns',N,margin,len(grid())*len(ranks)*3*np.exp(-eps),len(grid()))
    t,a=grid().T
    p=betaincinv(ranks,N-ranks+1,1-np.exp(-eps))
    pp=ndtr(ndtri(np.minimum(1.,p[:,None]*np.exp(a**2)*pers))-t)
    for j in range(3):
        xx=y[:,j]*margin
        v,prob=targets(xx,pp)
        costs=[]
        for cap in ([5e4,1e5,2e5,4e5,8e5] if j<2 else [1e4,2e4,4e4,8e4]):
            x=np.maximum(0,(v*v if j<2 else v)-cap)
            charge=np.diff(np.r_[0,x])*np.r_[1.,prob[:-1]]
            charge[np.r_[False,prob[:-1]<tail]]=0.
            costs.append((cap,round(charge.sum(),5),round(9*cap/.95/4194304,4)))
        print('parity/mean',j,'(clip,tail,log)',costs)
        gridp=[1e-5,1e-6,1e-7,1e-8,1e-9,1e-10,1e-12,1e-15,1e-18,tail]
        for tp in gridp:
            masked=np.where(pp>tp,np.inf,xx)
            i,k=np.unravel_index(masked.argmin(),masked.shape)
            print('%5.0g %9.3g %3d %.2f %.3g'%(tp,masked[i,k],ranks[i],t[k],a[k]))
if __name__=='__main__':
    raw=read(range(int(sys.argv[1])))
    t=time.perf_counter()
    result=evaluate(raw)
    print('n sec',len(raw[0]),time.perf_counter()-t)
    np.savez_compressed(here/'explore.npz',y=result)
    report(result,2**23)

