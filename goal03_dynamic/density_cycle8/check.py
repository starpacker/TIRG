"""Separate real-frequency reverse checks of both increments in the eighth rank."""
from cycle import *
import lift
from itertools import permutations
def ordered(H):
    L=Counter()
    o=len(cart.orbit(H))
    for i,j in sorted(set(permutations(H,2))):
        p=cart.total([i,j])
        if p not in cart.num:continue
        k=cart.num[p]
        C=H.replace(bytes([i]),b'',1).replace(bytes([j]),b'',1)
        R=cart.orbit(C+bytes([k]))
        W=min(R)
        dot=sum(a*b for a,b in zip(V[i],V[j]))
        L[W]+=F((-90*dot-206)*o*(1+C.count(k)),len(R)*cart.rate(W))
    return L
def data(w,need):
    assert digest(w/'ans7b')==config('density_cycle/checked')['sha256']
    assert digest(w/'out7')==config('density_seven/checked')['sha256']
    X={}
    with (w/'out7').open('rb')as f,(w/'ans7b').open('rb')as g:
        while raw:=f.read(40*50000):
            trial=g.read(len(raw))
            for i in range(0,len(raw),40):
                k=raw[i:i+7]
                if k in need:
                    assert k not in X
                    X[k]=signed(trial[i:i+16])
    assert X.keys()==need
    return X
def get(f,i):
    f.seek(i*24)
    x,e=struct.unpack('<16sQ',f.read(24))
    return signed(x),e
def within(x,old,new):
    m=new[0]-old[0];e=new[1]-old[1]
    assert abs(x-m)<=e
    d=(x-m)*10**8
    return [m,e,d//1,-(-d//1)]
def check(w):
    for name,value in [('b8',config('density_oct/basis')['b8']),
            ('r8_3',config('density_oct_force_check/r8_3')['price']['sha256']),
            ('cycle68',meta('cycle68')['price']['sha256']),('cycle678',meta('cycle678')['price']['sha256'])]:
        assert digest(w/name)==value
    indices=set(map(int,config('density_oct_check/lift')['verified']))
    indices.update(config('density_oct_force_check/r8_3')['extreme'])
    for n in ('cycle68','cycle678'):indices.update(meta(n)['price']['extreme'])
    with (w/'b8').open('rb')as f:D={i:lift.row(f,i)for i in sorted(indices)}
    W6={i:lift.directed(H)for i,H in D.items()}
    W7={i:ordered(H)for i,H in D.items()}
    need6={J for A in W6.values()for J in A}
    need7={J for A in W7.values()for J in A}
    raw=gzip.decompress((home.parent/'density_third/trial.gz').read_bytes())
    assert hashlib.sha256(raw).hexdigest()==config('density_third/checked')['trial_sha256']
    X6={J:F(500*signed(x),cart.rate(J))for J,x in struct.iter_unpack('<6s2x16s',raw)if J in need6}
    X7=data(w,need7)
    assert X6.keys()==need6
    rows={}
    with (w/'r8_3').open('rb')as a,(w/'cycle68').open('rb')as b,(w/'cycle678').open('rb')as c:
        for i,H in D.items():
            l,m,r=get(a,i),get(b,i),get(c,i)
            v6=-sum((X6[J]*k for J,k in W6[i].items()),F())/6
            v7=sum((X7[J]*k for J,k in W7[i].items()),F())
            rows[str(i)]=dict(H=H.hex(),six=within(v6,l,m),seven=within(v7,m,r))
    return dict(counts=[len(X6),len(X7)],rows=rows)
if __name__=='__main__':
    x=check(Path(sys.argv[1]))
    emit('audit',x)
    print(len(x['rows']),x['counts'])
