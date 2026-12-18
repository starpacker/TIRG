"""Adaptive analytical price for an existing table. Raw replay uses 053/195/199/204."""
import sys,json,hashlib
from pair import prices,here
sys.path.insert(0,str(here.parent/'gate_soft'))
import factors as fixed
from factors import price,p,np,base,B,D,scales,extra,loglo
def verify():
    assert __debug__
    fixed.check_freeze()
    for row in (here/'freeze.sha256').read_text('utf-8-sig').splitlines():
        dig,name=row.split()
        raw=(here/name).read_bytes()
        if not name.endswith('.npz'):raw=raw.replace(b'\r\n',b'\n')
        assert hashlib.sha256(raw).hexdigest()==dig,name
sys.path.insert(0,str(here.parent/'gate_moment'))
import scan_moment as calc
def direct(Y):
    v=calc.moment(Y)
    err=np.max(abs(calc.fft(Y[:2])-v[:,:2])/(1+v[:,:2]))
    assert np.isfinite(v).all() and v.min()>=0 and err<1e-10
    u=1.0002*1e-7*np.maximum(v[-1],v[-2])+5001e-7*(.092**3/.12)**2
    x=np.array([(k/1000)**2 for _,k in prices[:-1]])
    return np.searchsorted(x,u-1e-10),np.searchsorted(x,u+1e-10),v,err
def static(a):
    # Read the archived 053 order. Build the 123 conjugate coefficients directly.
    rng=np.random.default_rng(0)
    rng.bit_generator.state=json.loads(a['before'].item())[0]
    z=rng.standard_normal((int(a['total']),123))[a['ids']]
    assert rng.bit_generator.state==json.loads(a['after'].item())[0]
    p=price.replay.m
    keys={tuple(k):i for i,k in enumerate(calc.force.wave)}
    ids=[keys[tuple(k)] for k in p]
    inv=[keys[tuple(-k)] for k in p]
    B=(z[:,1::2]+1j*z[:,2::2])/np.sqrt(2*(1.55+9*np.sum(p*p,axis=1)))
    y=np.empty(z.shape,complex)
    y[:,keys[(0,0,0)]]=z[:,0]/np.sqrt(1.55)
    y[:,ids]=B
    y[:,inv]=np.conj(B)
    assert np.array_equal(y[:,::-1],np.conj(y))
    return direct(y)
def ranges(w0,w1):
    assert np.all(np.isfinite(w0+w1)) and np.min([w0,w1])>0
    # Exact selector uses the field alone. Floating ambiguity is covered both ways.
    u=1.0002*.00025*(w0+.0912*w1)**2+5001e-7*(.092**3/.12)**2
    x=np.array([(v/1000)**2 for _,v in prices[:-1]])
    return np.searchsorted(x,u-1e-8),np.searchsorted(x,u+1e-8)
def factor(c,f,q0,q1,v,a,b,broad,fine,g):
    h=extra(c,f,q1,v)
    if not broad:return loglo(D-h,D)
    denom=128*c*f*price.D
    cap=(B-h)*denom
    def at(q):
        u=min(cap,g*D*q*a)
        if fine:
            z=min(cap,g*D*q*b)
            u-=8*(u-z)
        return h*denom+u
    w=at(q1)
    if fine:w=max(w,at(q0))
    assert w<=B*denom
    return loglo(D*denom-w,D*denom)
def block(j,T):
    old=np.load(base/f'research162/state{j:03}.npy').T
    assert old.shape==(12,4096)
    u,v=ranges(*old[8:10])
    def load(k):
        return np.load(base/f'research{k:03}'/(('block' if k==53 else 'extra')+f'{j:03}.npz'))
    with load(53) as a:
        rng=np.random.default_rng(0)
        rng.bit_generator.state=json.loads(a['before'].item())[2]
        probs=a['probs']
        R=price.radius(a)
        assert abs(old[0]**2-R).max()<1e-8
        q0,q1=price.qbounds(R)
        left,right,V,err=static(a)
        assert np.all((0<=left)&(left<=right)&(right<len(prices)))
        assert np.all(left<=v)
        dif=max(abs(V[0]-R).max(),abs(np.sqrt(V[4])-old[10]).max(),abs(V[1]-R-old[11]**2).max())
        assert dif<1e-8
    assert len(probs)==4096 and probs.min()>0 and probs.max()<.125
    r=rng.random(len(probs))
    broad=r<8*probs
    fine=r<probs
    first={}
    for k in (53,161,176):
        with load(k) as data:
            rows=data['select'] if k==53 else data['rows']
            first.update(dict(zip(rows,p.matrix_sum(data['vals']))))
    assert sorted(first)==np.flatnonzero(broad).tolist()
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
            x=first[i]
            y=min(x,other[199][i])
            z=min(y,other[204][i]) if fine[i] else y
        f=p.fixed(probs[i]);v=int(T[i])
        w0,w1=int(q0[i]),int(q1[i])
        possible=prices[left[i]:right[i]+1]
        for c in scales:
            h=extra(c,f,w1,v)
            if h>0:
                sub[c][0]+=1
                sub[c][1]+=h
            elif not broad[i]:continue
            for l,a in enumerate((x,y)):
                sub[c][2+l]+=min(factor(c,f,w0,w1,v,a,z,broad[i],fine[i],g) for g,_ in possible)
    grades=np.bincount(left,minlength=len(prices))
    sha=hashlib.sha256(np.array([left,right],dtype='u1').tobytes()).hexdigest()
    return (j,int(broad.sum()),int(fine.sum()),*[v for c in scales for v in sub[c]],*grades,int((left!=right).sum()),sha,repr(float(dif)),repr(float(err)))
def products():
    verify()
    calc.ctx['prepare']()
    with np.load(fixed.here/'triggers.npz') as data:T=data['trigger']
    assert T.shape==(96,4096) and T.min()>0
    rows=[block(j,t) for j,t in enumerate(T)]
    assert sum(r[1] for r in rows)==83397 and sum(r[2] for r in rows)==10420
    raw=''.join(','.join(map(str,row))+'\n' for row in rows).encode('ascii')
    path=here/'products.csv'
    if path.is_file():assert path.read_bytes().replace(b'\r\n',b'\n')==raw
    else:path.write_bytes(raw)
    for i,c in enumerate(scales):print('scale, extra rows, sum, log lower sums',c,[sum(row[h] for row in rows) for h in range(3+4*i,7+4*i)])
    print('grade counts, ambiguous rows',[sum(row[h] for row in rows) for h in range(15,22)])
if __name__=='__main__':products()
