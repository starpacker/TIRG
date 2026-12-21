"""Prove upper bounds for all nonlinear emissions not stored as signed coefficients."""
from make import *
from itertools import combinations_with_replacement
from math import comb
from hashlib import sha256
import ctypes as ct
unit=1<<38
def high(folder,n):
    trial=np.load(folder/'low.npz',allow_pickle=False)
    with g.library('../density_hist_poisson/high')as a:
        z=g.st.Matrix()
        first=z.cols[1:]
        data=b''.join(h.ljust(7,b'\0')+bytes([len(h)])for h in first)
        count=a.setup(len(first),data,0.,0.)
        assert count==177558
        words=np.empty((count-len(first),8),'u1')
        scratch=[np.empty(count,'d')for _ in range(3)]
        assert a.dump(words.ctypes.data,*(i.ctypes.data for i in scratch))==len(first)
        keys=b''.join(h.ljust(6,b'\xff')for h in first)+words[:,:6].tobytes()
        proof=json.loads((folder/'exact.json').read_bytes())
        assert sha256(keys).hexdigest()==proof['keys']
        X=np.zeros((count,4),'<i8')
        names=[i+j for i,j in records()]
        for j,name in enumerate(names):
            x=trial[name]
            assert np.max(abs(x))<32 and sha256(x.tobytes()).hexdigest()==proof[name]['input']
            X[:,j]=np.rint(x*unit)
            assert np.max(abs(X[:,j]-x*unit))<=0.5
        data=ct.create_string_buffer(16*4*16384)
        kept=ct.create_string_buffer(48*50000)
        stats=np.zeros(2,'<i8')
        a.allrows.argtypes=[ct.c_int]+[ct.c_void_p]*4
        size=a.allrows(n,X.ctypes.data,data,kept,stats.ctypes.data)
        print(n,size,stats.tolist(),flush=True)
        assert size>0 and stats.tolist()==read('density_phase_current/rank'+str(n))['counts']
    t=kept.raw[:48*size]
    f=folder/('selected%d.bin'%n)
    if f.exists():assert f.read_bytes()==t
    else:
        with f.open('xb')as fp:fp.write(t)
    a=data.raw
    coeff=[int.from_bytes(a[i:i+16],'little',signed=True)for i in range(0,len(a),16)]
    assert min(coeff)>=0
    used=set()
    totals={k:Counter()for k in names}
    for h in combinations_with_replacement(range(9),n):
        j=sum(comb(y+i,i+1)for i,y in enumerate(h))
        assert j not in used and j<16384
        used.add(j)
        power=[i+int(i>=7)for i in h]
        key=sum(power)
        g0=F(500**n,unit**2*prod(1487+4500*x for x in power))
        for i,k in enumerate(names):
            t0=coeff[4*j+i]
            if t0:
                assert not key%2 and key>(20 if n==7 else 18)
                totals[k][key]+=g0*t0
    assert len(used)==comb(8+n,n) and all(i//4 in used or x==0 for i,x in enumerate(coeff))
    out=dict(degree=n,grid=unit,seen=stats.tolist(),kept=size,sha=sha256(t).hexdigest(),
             sums={k:{str(p):str(F(-((-v*10**28)//1),10**28))for p,v in sorted(row.items())}for k,row in totals.items()})
    p=folder/('high%d.json'%n)
    if p.is_file():assert out==json.loads(p.read_bytes())
    else:
        with p.open('x')as fp:json.dump(out,fp,indent=1)
    print(n,[float(sum(j.values()))for j in totals.values()],flush=True)
if __name__=='__main__':
    for n in map(int,sys.argv[3:]):high(Path(sys.argv[2]),n)
