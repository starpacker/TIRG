"""Direct raw-output inverse equations without context headers or shell replacement weights."""
from norm import *
from independent import Z,orbit,total,num,pair,rate,combinations,struct,cache
import lift

S=10**18
ell=F('1.974')-(F('.824')**2+sum(F(500,t)for t in cart.q))/2
def readint(z):return int.from_bytes(z,'little',signed=True)
@cache
def canonical(J):
    T=orbit(J)
    return min(T),len(T)
def choose(H):
    # For one fixed raw OUTPUT, deleting an unordered fresh pair gives one old context.
    K7=Counter()
    K8=Counter({H:8*ell})
    o=len(orbit(H))
    for u,v in sorted(set(combinations(H,2))):
        C=H.replace(bytes([u]),b'',1).replace(bytes([v]),b'',1)
        p=total((u,v))
        ordered=1+(u!=v)
        if p in num:
            r=num[p]
            K,w=canonical(C+bytes([r]))
            dot=sum(x*y for x,y in zip(V[u],V[v]))
            K7[K]+=F(o*ordered*(1+C.count(r))*(-90*dot-206),w*500)
        for i,j in pair()[p]:
            J,w=canonical(C+bytes([i,j]))
            # Keep labelled choices of derivative and contraction positions.
            raw=C+bytes([i,j])
            charge=F()
            for a,b in combinations(range(8),2):
                if sorted((raw[a],raw[b]))!=[i,j]:continue
                charge+=F(500,cart.q[raw[a]])+F(500,cart.q[raw[b]])
            K8[J]-=F(o*ordered,2*w)*charge
    return K7,K8
def load(work,n,need):
    p=work/f'source{n}'
    cfg=config('density_middle/sources')[n-6]
    assert digest(p)==cfg['sha256']
    keep={}
    with p.open('rb')as f:
        while chunk:=f.read(24*60000):
            for H,z in struct.iter_unpack('<8s16s',chunk):
                H=H[:n]
                if H in need:
                    assert H not in keep
                    keep[H]=(readint(z),readint(z)+2)
    return keep
def trial7(work,need):
    raw=work/'out7';trial=work/'ans7_7'
    assert digest(raw)==config('density_seven/checked')['sha256']
    assert digest(trial)==config('density_pair7/checked')['sha256']
    known={}
    with raw.open('rb')as f,trial.open('rb')as g:
        while part:=f.read(40*50000):
            v=g.read(len(part))
            for i in range(0,len(part),40):
                H=part[i:i+7]
                if H in need:
                    assert H not in known
                    known[H]=F(500*readint(v[i:i+16]),rate(H))
    assert set(known)==need
    return known
def get_positions(work,keys):
    result={}
    with (work/'b8').open('rb')as f:
        for H in keys:
            a,b=0,31142228
            while a<b:
                i=(a+b)//2
                f.seek(16*i)
                if f.read(8)<H:a=i+1
                else:b=i
            f.seek(16*a)
            assert f.read(8)==H
            result[H]=a
    return result
def trial8(work,step,positions):
    p=work/f'x8_{step}'
    prev=work/f'x8_{step-1}'if step>1 else None
    rhs=work/(f'r8_{step-1}'if step>1 else 'rhs8')
    def get(f,i,n):
        f.seek(n*i)
        z=f.read(16)
        assert len(z)==16
        return readint(z)
    ans={}
    with p.open('rb')as f,rhs.open('rb')as g,(prev or p).open('rb')as h:
        for J,i in positions.items():
            z=get(g,i,24)
            expected=get(h,i,16)+int(F(766*z,1000))if prev else z
            x=get(f,i,16)
            assert expected==x
            ans[J]=x
    key=digest(p)
    for path in (here.parent/'density_oct').glob('action*.json'):
        for r in json.loads(path.read_bytes())['steps']:
            if r['i']==step:assert key==r['trial']
    return key,ans
def apply(weights,source,fixed):
    lo=hi=F()
    for H,w in weights.items():
        a,b=source.get(H,(0,0))
        t=fixed.get(H,0)
        l,r=w*(a+t),w*(b+t)
        lo+=min(l,r);hi+=max(l,r)
    return lo,hi
def check(w,name):
    rec=json.loads((here/(name+'.json')).read_bytes())
    assert digest(w/name)==rec['price']['sha256']
    return rec
def readrow(f,i):
    f.seek(24*i)
    z,e=struct.unpack('<16sQ',f.read(24))
    return readint(z),e
def show(interval,stored):
    l,r=interval
    z,e=stored
    assert z-e<=l<=r<=z+e,(z,e,l-z,r-z)
    return [z,e,(l-z)*10**6//1,-(-(r-z)*10**6//1)]
def run(w,name):
    meta=check(w,name)
    step=0 if name=='rhs8'else int(name.split('_')[1])
    original=check(w,'rhs8')if step else meta
    targets={*meta['extreme'],*original['extreme']}
    targets.update(map(int,config('density_oct_check/lift')['verified']))
    with (w/'b8').open('rb')as f:D={i:lift.row(f,i)for i in sorted(targets)}
    W6={i:lift.directed(H)for i,H in D.items()}
    W={i:choose(H)for i,H in D.items()}
    need6={k for L in W6.values()for k in L}
    need7={k for A,B in W.values()for k in A}
    need8={k for A,B in W.values()for k in B}
    _,src6=lift.sources(w,need6)
    src7=load(w,7,need7)
    src8=load(w,8,need8)
    v7=trial7(w,need7)
    trial=None
    if step:
        trial,x=trial8(w,step,get_positions(w,need8))
        divide={H:F(500*v,rate(H))for H,v in x.items()}
    result={}
    with (w/'rhs8').open('rb')as f,(w/name).open('rb')as g:
        for i,H in D.items():
            A,B=W[i]
            a,b=apply({k:F(-v,6)for k,v in W6[i].items()},src6,{})
            c,d=apply(A,src7,v7)
            e,h=apply(B,src8,{})
            l,r=a+c+e,b+d+h
            res=dict(H=H.hex(),preimages=[len(W6[i]),len(A),len(B)],
                     source=show((l,r),readrow(f,i)))
            if step:
                shift=sum(B[J]*divide[J]for J in B)-x[H]
                res['residual']=show((l+shift,r+shift),readrow(g,i))
            result[str(i)]=res
    return dict(trial=trial,rank_counts=[len(need6),len(need7),len(need8)],
                old_nonzero=[len(src7),len(src8)],rows=result)
if __name__=='__main__':
    for name in [n for n in sys.argv[2:]if not n.startswith('--')]:
        result=run(Path(sys.argv[1]),name)
        record('reverse_'+name,result)
        print(name,len(result['rows']),result['rank_counts'],flush=True)
