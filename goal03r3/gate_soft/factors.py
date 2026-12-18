"""Products with an analytic top-up under the actual 053 source law."""
from scan import check_freeze,here,base,np,json,sys,units
sys.path.insert(0,str(here.parent/'gate_fix'))
import price
p=price.p
D=10**12
B=99*D//100
scales=(24,30,36)
def loglo(u,v):
    assert u>0 and v>0
    x=u-v; y=u+v
    if abs(x)*1024<=y:
        # 2(t+t^3/3) with a rigorous two-sided remainder.
        n=2*x*(3*y*y+x*x)*5*(y*y-x*x)-6*abs(x)**5
        d=15*y**3*(y*y-x*x)
        return n*10**13//d
    # For the remaining rows reduce to [1,2) and |t|<=1/3.
    k=u.bit_length()-v.bit_length()
    if k>=0:v=v<<k
    else:u=u<<(-k)
    if u<v:u=u<<1;k-=1
    assert v<=u<2*v
    x=u-v; y=u+v
    scale=10**22
    # Integer lower approximations to t^(2i+1).
    a=scale*x//y
    w=0
    for i in range(18):
        w+=2*a//(2*i+1)
        a=a*x*x//(y*y)
    klog=6931471805599453094172 if k>=0 else 6931471805599453094173
    return (w+k*klog)//10**9
def extra(c,f,q1,v):
    E=1<<128
    P=8*f
    assert 0<P<E
    # top-up in units (c/1000)/D, rounded upwards
    n=D*q1*v*1000*E-B*P*price.D*units*c
    z=price.D*units*c*(E-P)
    return max(0,min(B,(n+z-1)//z))
def factor(c,f,q0,q1,v,a,b,broad,fine):
    h=extra(c,f,q1,v)
    if not broad:return loglo(D-h,D)
    denom=128*c*f*price.D
    cap=(B-h)*denom
    def at(q):
        u=min(cap,628*D*q*a)
        if fine:
            z=min(cap,628*D*q*b)
            u-=8*(u-z)
        return h*denom+u
    w=at(q1)
    if fine:w=max(w,at(q0))
    assert w<=B*denom
    return loglo(D*denom-w,D*denom)
def block(j,trigger):
    def load(k):
        return np.load(base/f'research{k:03}'/(('block' if k==53 else 'extra')+f'{j:03}.npz'))
    with load(53) as a:
        rng=np.random.default_rng(0)
        rng.bit_generator.state=json.loads(a['before'].item())[2]
        probs=a['probs']
        q0,q1=price.qbounds(price.radius(a))
    assert len(probs)==4096 and probs.min()>0 and probs.max()<.125
    r=rng.random(len(probs))
    broad=r<8*probs
    fine=r<probs
    old={}
    for k in (53,161,176):
        with load(k) as data:
            rows=data['select'] if k==53 else data['rows']
            old.update(dict(zip(rows,p.matrix_sum(data['vals']))))
    assert sorted(old)==np.flatnonzero(broad).tolist()
    other={}
    for k in (199,204):
        with load(k) as data:
            rows=data['rows']
            assert np.array_equal(rows,np.flatnonzero(broad if k==199 else fine))
            other[k]=dict(zip(rows,p.matrix_sum(data['vals'])))
    sub={c:[0,0,0,0] for c in scales}
    for i in range(len(probs)):
        x,y,z=0,0,0
        if broad[i]:
            x=old[i]
            y=min(x,other[199][i])
            z=min(y,other[204][i]) if fine[i] else y
        f=p.fixed(probs[i]); v=int(trigger[i])
        w0,w1=int(q0[i]),int(q1[i])
        for c in scales:
            h=extra(c,f,w1,v)
            if h>0:
                sub[c][0]+=1
                sub[c][1]+=h
            elif not broad[i]:continue
            for l,a in enumerate((x,y)):
                sub[c][2+l]+=factor(c,f,w0,w1,v,a,z,broad[i],fine[i])
    return (j,int(broad.sum()),int(fine.sum()),*[v for c in scales for v in sub[c]])
def products():
    check_freeze()
    with np.load(here/'triggers.npz') as data:
        T=data['trigger']
    assert T.shape==(96,4096) and T.min()>0
    rows=[block(j,v) for j,v in enumerate(T)]
    assert sum(r[1] for r in rows)==83397 and sum(r[2] for r in rows)==10420
    raw=''.join(','.join(map(str,row))+'\n' for row in rows).encode('ascii')
    path=here/'products.csv'
    if path.is_file():assert path.read_bytes().replace(b'\r\n',b'\n')==raw
    else:path.write_bytes(raw)
    for i,c in enumerate(scales):print(c,[sum(row[h] for row in rows) for h in range(3+4*i,7+4*i)])
if __name__=='__main__':products()
