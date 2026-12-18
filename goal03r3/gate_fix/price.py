"""Weighted paired products from the original 053 generator and screened rows."""
import sys,json
from pathlib import Path
here=Path(__file__).resolve().parent
root=here.parents[1]
sys.path.insert(0,str(root/'goal03r3/visible/ashen'))
import prefix as p
from prefix import np,iv,R
sys.path.insert(0,str(root/'research053'))
import replay
from weight import correction
N=393216
D=1<<40
def qbounds(v):
    raw=np.maximum(0,v-1e-8)
    lo=np.exp(.1375*np.minimum(0,raw-11.25))-1e-10
    hi=np.exp(.1375*np.minimum(0,v+1e-8-11.25))+1e-10
    q0=np.maximum(0,np.floor(lo*D)).astype(np.int64)
    q1=np.minimum(D,np.ceil(hi*D)).astype(np.int64)
    assert np.all((0<q0)&(q0<=q1)&(q1<=D))
    return q0,q1
def radius(data):
    # The 123 independent real normals are in stored proposal order.
    rng=np.random.default_rng(0)
    rng.bit_generator.state=json.loads(data['before'].item())[0]
    wave=np.repeat((replay.m**2).sum(1),2)
    assert wave.shape==(122,)
    weights=1/(1.55+9*np.r_[0,wave])
    x=rng.standard_normal((int(data['total']),123))[data['ids']]
    assert rng.bit_generator.state==json.loads(data['after'].item())[0]
    return (x*x)@weights
def run():
    cols=(22,24,26,28)
    table={c:[0,0] for c in cols}
    all_rows=[];nh=ns=0
    for j in range(96):
        def load(k):
            return np.load(root/f'research{k:03}'/(('block' if k==53 else 'extra')+f'{j:03}.npz'))
        with load(53) as a:
            g=np.random.default_rng(0)
            g.bit_generator.state=json.loads(a['before'].item())[2]
            probs=a['probs']
            q0,q1=qbounds(radius(a))
        assert len(probs)==4096 and probs.min()>0 and probs.max()<.125
        r=g.random(len(probs))
        mask=r<8*probs
        fine=r<probs
        ns+=int(mask.sum())
        nh+=int(fine.sum())
        first={}
        for k in (53,161,176):
            with load(k) as data:
                rows=data['select'] if k==53 else data['rows']
                first.update(dict(zip(rows,p.matrix_sum(data['vals']))))
        assert sorted(first)==np.flatnonzero(mask).tolist()
        other={}
        for k in (199,204,283):
            with load(k) as data:
                rows=data['rows']
                assert np.array_equal(rows,np.flatnonzero(mask if k==199 else fine))
                other[k]=dict(zip(rows,p.matrix_sum(data['vals'])))
        sub={c:[0,0] for c in cols}
        for i,x in first.items():
            y=min(x,other[199][i])
            hit=fine[i]
            z=min(y,other[204][i],other[283][i]) if hit else y
            f=p.fixed(probs[i])
            for c in cols:
                denom=128*c*f
                floor=min(denom,100*z)
                for l,m in enumerate((x,y)):
                    high=min(denom,100*m)
                    charge=high-(8*(high-floor) if hit else 0)
                    w=int(q1[i] if charge>=0 else q0[i])
                    numerator=denom*D-charge*w
                    sub[c][l]+=p.loglo(numerator,denom*D)
        all_rows.append((j,int(mask.sum()),int(fine.sum()),*[v for c in cols for v in sub[c]]))
        for c in cols:
            for i in range(2):table[c][i]+=sub[c][i]
    assert nh==10420 and ns==83397
    print('observed screens',ns,nh)
    payload=''.join(','.join(map(str,row))+'\n' for row in all_rows).encode('ascii')
    path=here/'products.csv'
    if path.is_file(): assert path.read_bytes().replace(b'\r\n',b'\n')==payload
    else:path.write_bytes(payload)
def price():
    import csv
    with (here/'products.csv').open() as fp:
        rows=[tuple(map(int,s)) for s in csv.reader(fp)]
    assert [s[0] for s in rows]==list(range(96))
    assert sum(t[1] for t in rows)==83397 and sum(t[2] for t in rows)==10420
    w,tail=correction()
    best=None
    for i,c in enumerate((22,24,26,28)):
        a,b=[sum(t[3+2*i+j] for t in rows) for j in range(2)]
        product=(iv.exp(R(a)/10**13)+iv.exp(R(b)/10**13))/2
        u=1-iv.exp((iv.log(product)-11)/N)
        total=R(c)*(w*u+tail)/100
        print('c, log products, before and after correction',c,a,b,u.b,total.b)
        if best is None or total.b<best:best=total.b
    return best
if __name__=='__main__':
    if 'rebuild' in sys.argv:run()
    print('single step upper',price())
