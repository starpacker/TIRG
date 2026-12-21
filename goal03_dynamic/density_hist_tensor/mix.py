"""Mixed x tr G estimate in the Gaussian reference. Diagnostic only."""
from pilot import *
from low import inputs
import gzip
import math
from itertools import islice
def tables(cam,tag):
    tab=json.loads(gzip.decompress((base.parent/'density_hist_gram'/(cam+'_'+tag+'.gz')).read_bytes()))
    t3=json.loads(gzip.decompress((base.parent/'density_hist_blocks'/(cam+'_'+tag+'3.gz')).read_bytes()))['0']
    four=json.loads(gzip.decompress((base.parent/'density_hist_gram'/(cam+'_r4_'+tag+'.gz')).read_bytes()))[0]
    def f(d):return {3:slice(0,1),4:slice(1,2),5:slice(2,10),6:slice(10,18)}[d]
    def scalar(p):return 1024*p[0]+32*p[1]+p[2]
    data={}
    for d in range(1,7):
        x,v=tab['trace'][str(d)]
        data[d,0]={0:4*x/(1e16*fac(d))}
        data[d,1]={scalar(k):4*z/(d*1e16*fac(d))for k,z in zip(q,v)if z}
        if d>=2:data[d,2]={int(k):4*int(v)**.5/(1e16*fac(d)*comb(d,2))for k,v in tab['self2'][str(d)].items()}
    def dot(x,y):return sum(a*y.get(i,0)for i,a in x.items())
    def short(d,r):
        if r<=2:return data[d,r]
        if d-r<=2:return data[d,d-r]
        assert d==6 and r==3
        return {0:(sum(sum(row[10:18])for row in t3[0][10:18]))**.5*4/(3*fac(6)*comb(6,3)*1e16)}
    @cache
    def squared(a,b,r):
        den=fac(a)*fac(b)*comb(a,r)*comb(b,r)*1e32/16
        if r<2:return dot(short(a,r),short(b,r))
        if r==2:return tab['cross'][0][a][b]/den
        if r==3:return sum(sum(sum(row[f(b)])for row in t[f(a)])for t in t3)/den/max(a-3,1)/max(b-3,1)
        return four[r-4][a][b]/den
    def joint(R):
        @cache
        def RQ(d,r):
            rr=min(r,d-r)
            col=Counter()
            for h,x in R.items():
                if len(h)!=d:continue
                c=float(x)**2*prod(fac(i)for i in Counter(h).values())/prod(float(q[i])for i in h)/fac(d)
                if rr:
                    for k in h:col[scalar(k)]+=c/d
                else:col[0]+=c
            return col
        @cache
        def S(a,b,i):return dot(short(a,i),RQ(b,i))
        v=0
        for a,b,c,d in cartesian(range(1,7),range(1,4),range(1,7),range(1,4)):
            if (a+b+c+d)%2:continue
            for i in range(min(a,b)+1):
                s=(c+d-a-b+2*i)//2
                if not 0<=s<=min(c,d):continue
                for j in range(min(a-i,c-s)+1):
                    k=a-i-j;l=c-s-j;m=b-i-l
                    if min(k,l,m)<0:continue
                    T=prod(fac(p)for p in (a,b,c,d))/prod(fac(p)for p in (i,j,k,l,m,s))
                    v+=T*min(S(a,b,i)*S(c,d,s),squared(a,c,j)*dot(RQ(b,m),RQ(d,m)),S(a,d,k)*S(c,b,l))**.5
        return v
    return joint
def calc(cam,s,bit):
    tag='plus'if s==1 else'minus'
    b=coefficients(cam,s,bit)
    R=Counter()
    for k in obs(cam):R.update(source(cam,s,b,k,neg(k)))
    z0=float(R.pop(()))
    z=Counter()
    for h,v in R.items():z[canon(bytes(idx[i]for i in h))]+=v
    er=float(solve(z)['lower'])
    var=0
    for h,v in R.items():var+=float(v)**2*prod(fac(i)for i in Counter(h).values())/prod(float(q[i])for i in h)
    cv=0
    for n,(w,v,e)in enumerate(islice(inputs(cam,s),4)):
        for wh,x in zip(w,v):
            h=tuple(list(q)[i]for i in wh)
            cv+=2*int(x)/1e9*float(R[h])*prod(fac(i)for i in Counter(h).values())/prod(float(q[i])**.5 for i in h)
    g=read('density_hist_hs/moments')[cam][tag]
    a=float(g['second'])
    v=tables(cam,tag)(R)
    cost=a*z0+cv+a*er-float(sigma)*(v-cv*cv)**.5
    print(cam,s,bit,'ref',a*z0,'cv',cv,'Reta',a*er,'var',v,'penalty',float(sigma)*(v-cv*cv)**.5,'ideal x',cost,flush=True)
if __name__=='__main__':
    for s in (1,-1):calc('A',s,1)
