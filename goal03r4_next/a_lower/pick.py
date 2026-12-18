from reach import *
import retest
from scipy.special import betainccinv
import time
def tier():
    top,idx,t,s=L.checked(512)
    p=np.array([float(L.order(512*16384,r)) for r in L.ranks])
    v=L.tube.guess(p[:,None],t[None,1:],t[None,1:]/s[None,1:],0,0,False)
    pp=np.column_stack((p,ndtr(v)))
    return top,idx,t,s,pp
def priorities(tier):
    top,idx,t,s,pp=tier
    out={}
    for j in range(3):
        cap=L.caps[2*j]
        cost,trace=L.integrate(L.schedule(top,pp,j),j,cap)
        for (rank,k),z,p,d in trace:
            if s[k]<=0:continue
            for i in idx[-rank:,j,k]:
                out[int(i)]=out.get(int(i),0.)+float(d/cost)/rank
    return sorted(out,key=out.get,reverse=True)
if __name__=='__main__':
    T=tier()
    order=priorities(T)
    print('priority count',len(order),order[:10],flush=True)
    print('overlap',len(set(order[:80])&set(retest.table(512))))
    import tiles
    env=tiles.Pupil()
    b,i,x=next(retest.grouped(order[:1]))
    rng=np.random.Generator(np.random.PCG64DXSM(np.random.SeedSequence([81660277900159289266854,b,i])))
    _,g=tiles.draw(rng,64,True)
    start=time.time()
    co=tiles.coeffs(env,np.tile(x,(64,1)),g)
    print('time',time.time()-start)
    z=tiles.bound(co,tiles.scale,tiles.t)
    for j in (0,1):
        for l in (12,36,57,74,88,103,115,126):
            print(j,l,round(tiles.t[l],3),round(tiles.scale[l],3),np.percentile(z[:,j,l],[0,5,25,50,90,100]).astype(int),T[0][-1,j,l],T[0][0,j,l])
