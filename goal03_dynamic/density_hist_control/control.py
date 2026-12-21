"""Same physical density, add μLψ=0 before the change of measure."""
from low import base,S,F,prod,M,sys,np,json,cache,ceil
import struct,gzip
from math import isqrt
from collections import Counter

def load(x):
    return json.loads((base.parent/(x+'.json')).read_bytes())
sigma=F(load('density_prefix/tail')['sigma'])
def root(x):
    b=10**30
    y=isqrt(int(x*b*b))
    return F(y+(y*y<x*b*b),b)
def out(x):
    a=ceil(x*10**21)
    return '%s%d.%021d'%('-'if a<0 else'',abs(a)//10**21,abs(a)%10**21)
def inputs(cam,tag,degree=4):
    key=cam+('1'if tag=='plus'else'-1')
    data=load('density_hist_control/'+key)
    if degree==5:data+=json.loads(gzip.decompress((base/(key+'_five.json.gz')).read_bytes()))
    assert degree in (4,5)
    return [(bytes.fromhex(h),F(M.fact(bytes.fromhex(h)),l),F(4*x,S*S),F(4*r,S*S))
            for h,l,x,r in data]
@cache
def columns(degree):
    raw=gzip.decompress((base.parent/'density_patch/operator.gz').read_bytes())
    n,=struct.unpack_from('<Q',raw)
    den,H,C=json.loads(raw[8:8+n])
    keys=[bytes.fromhex(h)for h in H]
    ptr=np.frombuffer(raw,'<u4',len(H),8+n)
    off=8+n+4*len(H)
    inds=np.frombuffer(raw,'<u2',int(ptr[-1]),off)
    codes=np.frombuffer(raw,'<u4',int(ptr[-1]),off+2*int(ptr[-1]))
    col={}
    for i,h in enumerate(keys[1:]):
        if len(h)>degree:break
        w=Counter()
        for j in range(ptr[i],ptr[i+1]):
            z=keys[inds[j]]
            assert len(z)<=len(h)+2
            w[z]+=F(C[codes[j]],den)
        col[h]=w
    return col
@cache
def white(h):return 1/prod(M.m.q[M.K[j]]for j in h)

def trial(data,columns,high):
    # Floating proposal only.
    X=np.array([[float(c[h])for c in columns.values()] for h,w,x,r in data])
    X*=np.array([float(w*white(h))**.5 for h,w,x,r in data])[:,None]
    y=np.array([float(x)*float(w)**.5 for h,w,x,r in data])
    m=np.array([float(c[b''])for c in columns.values()])
    G=X.T@X
    a=np.linalg.solve(G,-X.T@y)
    e=np.linalg.solve(G,m)
    a-=e*((float(high)+np.linalg.norm(y+X@a)**2)/(float(sigma)**2-m@e))**.5
    return {h:round(float(t)*10**15)for h,t in zip(columns,a)}

def cert(data,columns,basis):
    # Absolute enclosures, including sign of a generator column after whitening.
    L=Counter()
    for h,t in basis.items():
        for j,u in columns[h].items():L[j]+=u*t/F(10**15)
    assert set(L)<={v[0]for v in data}|{b''}
    ys=[]
    for h,w,x,r in data:
        a=L[h];d=white(h)
        y=root(d)
        # sqrt(d) in [y-1e-30,y].
        ys.append((len(h),w,x,r,y*a,F(abs(a),10**30),a*a*d))
    return L[b''],ys
def row_values(ys,t):
    by=Counter()
    for n,w,x,r,z,e,_ in ys:
        by[n]+=w*(abs(x+t*z)+r+t*e)**2
    return by

@cache
def fit(cam,tag,degree=4):
    data=inputs(cam,tag,degree)
    d=max(len(r[0]) for r in data)
    costs=load('density_hist_energy/rotated')[cam][tag]['by_degree']
    high=16*sum(map(F,costs[d+1:]))
    columns0=columns(d-2)
    path=base/('checked.json'if d==4 else'five_checked.json')
    if path.exists():
        proposal={bytes.fromhex(h):int(v)for h,v in json.loads(path.read_bytes())[cam][tag]['trial'].items()}
        assert set(proposal)==set(columns0)
    else:proposal=trial(data,columns0,high)
    shift,ys=cert(data,columns0,proposal)
    norm2=sum(w*c for n,w,x,r,z,e,c in ys)
    vals=[]
    for i in range(17):
        t=F(i,16)
        by=row_values(ys,t)
        v=high+sum(by.values())
        vals.append((t,shift*t,v,norm2*t*t,dict(by)))
    return high,proposal,vals
def matrix(b,v,shift,lc2,lam,info,z):
    # F=R x², EγF≤b. lc2 bounds the centered generator-control variance.
    u=root(v)/(2*sigma)
    d=1-(2*b+lam)/(4*u)
    assert d>0 and 0<=z<=lam
    a2=lc2/(4*u*u)
    if 2*z>=lam or a2*(lam-2*z)**2<=4*d*d*z*(lam-z):
        penalty=-d*z+root(a2*z*(lam-z))
    else:
        penalty=lam*(root(d*d+a2)-d)/2
    return b+shift+u*sigma**2+v/(4*u)+lam*info+penalty
def price(cam,tag,lam=None,info=None,k=8,degree=4):
    assert tag in ('plus','minus')and cam in 'AB'and k>=8
    prior=load('density_hist_energy/checked')[cam]['P'if tag=='plus'else'N']
    lam=F(prior['lam'])if lam is None else F(lam)
    info=F(prior['entropy'])if info is None else F(info)
    assert lam>0 and info>=0
    row=load('density_hist_hs/moments')[cam][tag]
    b=F(row['fourth'])
    x=F(row['second_lower'])-b/(4*k**2)
    assert x>0
    z=max(F(),x*x/(1+(b+F(row['trace']))/lam)-F(row['matrix']))
    hi,proposal,vals=fit(cam,tag,degree)
    seq=[]
    for t,shift,v,lc,by in vals:
        p=matrix(b,v,shift,lc,lam,info,z)
        seq.append((p,t))
    p,t=min(seq)
    a=min(b+g+sigma*root(v)for _,g,v,_,_ in vals)
    return dict(rotated_norm2=out(b*b+vals[0][2]),actual_fourth=out(a),actual_norm4sq=out(root(a)),
            matrix_rms=out(root(p)),matrix_no_control=out(root(seq[0][0])),usage=str(t),
            without_control=out(b+sigma*root(vals[0][2])),
            constant_shift=out(vals[-1][1]),generator_sd=out(root(vals[-1][3])),
            high=out(hi),raw=[out(x)for x in vals[0][-1].values()],
            residual=[out(x)for x in vals[-1][-1].values()],trial={h.hex():v for h,v in proposal.items()})
def matrix_best(row):
    return min(F(row['actual_norm4sq']),F(row['matrix_rms']))

if __name__=='__main__':
    d=5 if '--five'in sys.argv else 4
    ans={cam:{tag:price(cam,tag,degree=d)for tag in ('plus','minus')}for cam in 'AB'}
    for cam,z in ans.items():print(cam,[(row['actual_fourth'],row['matrix_rms'])for row in z.values()])
    file=base/('checked.json'if d==4 else'five_checked.json')
    if file.exists():assert json.loads(file.read_bytes())==ans
    else:
        with file.open('x')as f:
            json.dump(ans,f,indent=1)
            f.write('\n')
