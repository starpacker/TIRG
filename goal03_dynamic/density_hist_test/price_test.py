"""Price the exact stored polynomial using independent frequency sums and a direct box."""
from reconstruct import *
from math import ceil
from functools import cache
sys.path.insert(0,str(base.parent/'density_hist_scale'))
import spectral as old
D,T,W=10**12,10**16,10**20
def upper(a):
    p=isqrt(int(a*10**60))
    return F(p+int(p*p<a*10**60),10**30)
def rounded(a,t):
    assert F(t)==F(ceil(a*10**24),10**24),(float(a),float(t),float(a-F(t)))
@cache
def constants(j):
    l=F(j,500)
    alpha=F('0.010689625')/F('.357')
    h=l-144
    assert h!=0
    d=h+(alpha*l if h>0 else 0)
    div=F('.357')*144-F('43.27802432937124')+F('.056')*d
    assert div>0
    a=isqrt(int(d*d*W*W/abs(h)))
    return div,a if h>0 else -a
def reconstruct(root,H,names):
    ys={}
    for j,h in enumerate(H):ys[h]=[]
    for name in names:
        blob=(root/(name+'.i8')).read_bytes()
        for i,p in enumerate(struct.iter_unpack('<qq',blob)):
            ys[H[i]].append(p)
    for n in (7,8):
        data=(root/f'selected{n}.bin').read_bytes()
        for rec in struct.iter_unpack('<8s4qii',data):
            h=rec[0][:n]
            assert h not in ys
            scale=F(rec[-1],1)/prod(Q[v]for v in h)
            z=scale*(F(T,(1<<38)*144000)**2)
            e=2+isqrt(int(z*(rec[-2]+(1<<23))**2))
            ys[h]=[((-1 if p<0 else 1)*isqrt(int(z*(p*(1<<23))**2)),e)for p in rec[1:5]]
    return ys
def inside(y,target,words,act,col,beta):
    assert beta>=0
    T0=int(y[-1])
    tau=F(T0,D)
    acc={}
    b,a=beta.denominator,beta.numerator
    s=np.array([1487+4500*t for t in E],np.int64).tolist()
    for h,k,(g,e) in zip(words,y[:-7960],target.tolist(),strict=True):
        n=sum(s[i]for i in h)
        v,w=constants(n)
        q,r=act[h][col] if len(h)<=8 else (0,0)
        assert e>=0 and r>=0
        f=T0*g*(W//T)-w*k
        df=T0*e*(W//T)+abs(k)
        u=q*D*(W//T)
        du=r*D*(W//T)
        j=acc.setdefault(n,[0,0,0,0])
        j[0]+=(abs(f)+df)**2
        j[1]+=2*(abs(f)+df)*(abs(u)+du)-4*max(0,-f*u)
        j[2]+=(abs(u)+du)**2
        j[3]+=(abs(b*f+a*u)+b*df+a*du)**2
    x=[sum(F(r[i],(D*W)**2)/constants(n)[0]for n,r in acc.items())/(4*tau)for i in range(4)]
    x[3]/=b*b
    assert x[3]<=x[0]+beta*(x[1]+beta*x[2])
    return x
def tail(root,c,t,tau,prev,n,source):
    ex=read(root,'high'+str(n))
    j0=20 if n==7 else 18
    data={int(v):F(p)for v,p in ex['sums'][c+t].items()}
    assert ex['seen']==read(base.parent/'density_phase_current',f'rank{n}')['counts']
    assert all(j0<j<=9*n and j%2==0 for j in data)
    a,b,d=[F()]*3
    if n==7:
        for i,s in enumerate(source[0]):
            j=2*i
            if j<=20:continue
            mass=F(s,3*10**36)
            v=constants(1487*n+4500*j)[0]
            a+=tau*mass/(4*v)
            b+=upper(mass*data.get(j,F()))/(2*v)
    else:
        cut=min(source[1][8])
        q=constants(1487*n+90_000)[0]
        a=tau*cut/(4*q)
        norm=sum(f/(constants(1487*n+4500*j)[0]**2)for j,f in data.items())
        b=upper(norm*cut)/2
    d=sum(f/constants(1487*n+4500*j)[0]for j,f in data.items())/(4*tau)
    for v,u in zip((a,b,d),prev['high'][str(n)],strict=True):rounded(v,u)
    return b,d
def run(work,root):
    H,names,xx=inputs(root)
    act=reconstruct(root,H,names)
    words=old.wordlist(work)
    assert set(act)=={h for h in words if len(h)<=8}
    orig=old.read('density_hist_scale/scale')
    check=read(root,'checked')
    output={}
    for col,(c,t) in enumerate(old.records()):
        name=c+t
        assert name==names[col]
        current=check[c][t]
        y=np.frombuffer(gzip.decompress((old.site/('301'+name+'.gz')).read_bytes()),'<i8').tolist()
        tau=F(y[-1],D)
        C=F(read(root,'exact')[name]['upper'])/tau
        rounded(C,current['center'])
        beta=F(current['beta'])
        cost=inside(y,old.target(work,c,t)[3],words,act,col,beta)
        for v,u in zip(cost[:3],current['inside'],strict=True):rounded(v,u)
        a=cost[1]+C;b=cost[2]
        clip=old.tails(work,c,t)
        for n in [7,8]:
            x,z=tail(root,c,t,tau,current,n,clip)
            a+=x;b+=z
        assert b>0 and beta>=0 and abs(beta-max(0,-a/(2*b)))<=F(1,2*10**10)
        rounded(a,current['linear']);rounded(b,current['quadratic'])
        price=F(orig[c][t]['actual_fourth'])+beta*(a+beta*b)
        rounded(price,current['actual_fourth'])
        diff=cost[0]+beta*(cost[1]+beta*cost[2])-cost[3]
        out=dict(fourth=current['actual_fourth'],beta=str(beta),box_saving=str(F(ceil(diff*10**24),10**24)))
        print(name,out,flush=True)
        output[name]=out
    return output
if __name__=='__main__':save('price',run(*map(Path,sys.argv[1:3])))
