"""Use stationary test freedom against the remaining dual error, with all cross terms."""
from proposed_states import *
import runpy,struct
basis=runpy.run_path(str(home/'receipt.py'))
profile,rootup,fmt,L=(basis[k]for k in ('profile','root','output','L'))
c0=param(301)
def fetch_new(root2,hs):
    coeff=json.loads((root2/'exact.json').read_bytes())
    labels=(root2/'keys.bin').read_bytes()
    assert sha256(labels).hexdigest()==coeff['keys']
    rows={h:i for i,h in enumerate(hs)}
    low=[rows[labels[i:i+6].rstrip(b'\xff')]for i in range(0,len(labels),6)]
    assert len(low)==len(set(low))==177558
    other=[];gram={}
    for n in (7,8):
        r=json.loads((root2/('high%d.json'%n)).read_bytes())
        gram[n]=r
        data=(root2/('selected%d.bin'%n)).read_bytes()
        assert sha256(data).hexdigest()==r['sha']
        check=set()
        for h,*rest in struct.iter_unpack('<8s4qii',data):
            v=rest[:4]
            e,mo=rest[4:]
            h=h[:n]
            assert h not in check and min(e,mo)>=0
            check.add(h)
            a=mo*500**n*FG**2
            den=r['grid']*144000
            b=den**2*prod(q[j]for j in h)
            assert mo==len(orbit(h))*prod(factorial(k) for k in Counter(h).values())
            err=2+isqrt(((e+(1<<23))**2*a)//b)
            u=[isqrt(((z<<23)**2*a)//b)*(1 if z>=0 else -1)for z in v]
            other.append((rows[h],u,err))
        assert check==set(h for h in hs if len(h)==n)
    return coeff,low,other,gram
def act(root2,name,col,stuff,count):
    coeff,low,other,gram=stuff
    d=coeff[name]
    tab=(root2/(name+'.i8')).read_bytes()
    assert sha256(tab).hexdigest()==d['output'] and d['grid']==FG
    T=[(0,0)]*count
    for j,pair in zip(low,struct.iter_unpack('<qq',tab),strict=True):T[j]=pair
    for j,v,e in other:T[j]=(v[col],e)
    return F(d['upper']),T
def outer(clip,gram,name,tau):
    seven,sealed,caps=clip
    cost=outside(c0,clip)
    rows={}
    for n in (7,8):
        h={int(k):F(v)for k,v in gram[n]['sums'][name].items()}
        w2=w=F()
        for j,d in h.items():
            assert j>caps[n-7] and j%2==0 and d>0
            v=F(1487*n,500)+9*j
            a=price(c0,v)
            w2+=d/a
            if n==7:w+=rootup(d*F(seven[j//2],3*10**36))/a
            else:w+=d/(a*a)
        if n==8:w=rootup(w*min(sealed[n]))
        rows[n]=[tau*cost[n]/4,w/2,w2/(4*tau)]
    return rows
def one(work,folder,affine,setup,col,cam,tag):
    src=read('density_hist_scale/scale')[cam][tag]
    nm=cam+tag
    center,action=act(folder,nm,col,setup,len(affine))
    pv=np.frombuffer(gzip.decompress((site/('301'+nm+'.gz')).read_bytes()),'<i8').tolist()
    y=pv[:-7960];t=pv[-1];tau=F(t,D)
    assert F(src['tau'])==tau and L%FG==0
    m,_,_,f=target(work,cam,tag)
    totals={}
    for (p,_,_),wi,(v,er),(add,ee)in zip(affine,y,f.tolist(),action,strict=True):
        assert er>=0 and ee>=0
        a,b0=profile(p)
        r=t*v*(L//FG)-wi*a
        d=t*er*(L//FG)+abs(wi)
        x=add*(D*L//FG)
        e=ee*(D*L//FG)
        s=totals.setdefault(p,[0,0,0])
        s[0]+=(abs(r)+d)**2
        s[1]+=2*(r*x+d*abs(x)+abs(r)*e+d*e)
        s[2]+=(abs(x)+e)**2
    zz=[sum(F(v[j],(D*L)**2)/price(c0,144+F(p,500)) for p,v in totals.items())/(4*tau)for j in range(3)]
    assert 0<=sum(map(F,src['known']))-zz[0]<F(2,10**24)
    extra=outer(tails(work,cam,tag),setup[-1],nm,tau)
    for n,row in extra.items():assert fmt(row[0])==src['by_rank'][str(n)]
    lin=center/tau+zz[1]+sum(x[1]for x in extra.values())
    quad=zz[2]+sum(x[2]for x in extra.values())
    assert quad>0
    beta=max(F(),F(round((-lin/(2*quad))*10**10),10**10))
    src0=F(src['actual_fourth'])
    top=src0+beta*(lin+beta*quad)
    print(cam,tag,float(top),float(beta),flush=True)
    return dict(base=fmt(src0),center=fmt(center/tau),inside=list(map(fmt,zz)),high={str(n):list(map(fmt,y))for n,y in extra.items()},
                linear=fmt(lin),quadratic=fmt(quad),beta=str(beta),actual_fourth=fmt(top))
def run(work,folder):
    hs=wordlist(work)
    aff=setting(work).tolist()
    setup=fetch_new(folder,hs)
    table={c:{}for c in 'AB'}
    for i,(cam,tag)in enumerate(records()):
        table[cam][tag]=one(work,folder,aff,setup,i,cam,tag)
    p=folder/'checked.json'
    if p.exists():assert json.loads(p.read_bytes())==table
    else:
        with p.open('x')as f:json.dump(table,f,indent=1)
if __name__=='__main__':run(*map(Path,sys.argv[1:3]))
