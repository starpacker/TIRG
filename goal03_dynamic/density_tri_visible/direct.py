"""True visible current against J, full degree-five stationary correction."""
from pathlib import Path
import gzip,hashlib,sys
folder=Path(__file__).resolve().parent
sys.path.insert(0,str(folder.parent/'density_patch_exact'))
import exact_lift as lift
import staged_transfer as st
sys.path.insert(0,str(folder))
from current import *
assert z.B==st.c.B and st.grid==10**28
grid=st.grid
def get(mat,S):
    dest=here/'direct_trial.json.gz'
    if '--propose'in sys.argv:
        data=mat.solve({H:(round(y*grid),)*2 for H,y in S.items()})
        packed=json.dumps([[h.hex(),x]for h,x in data.items()],separators=(',',':')).encode('ascii')
        with dest.open('xb')as t:t.write(gzip.compress(packed,mtime=0))
    data={bytes.fromhex(h):x for h,x in json.loads(gzip.decompress(dest.read_bytes()))}
    assert list(data)==mat.cols[1:] and all(isinstance(x,int)for x in data.values())
    return data
def low(mat,S,data):
    raw,b=initial(S)
    C=Counter()
    den=b*grid*z.B
    for h,x in raw.items():C[h]=x*grid*z.B
    for x,row in zip(data.values(),mat,strict=True):
        for i,v in row:C[mat.cols[i]]+=x*v*b
    return F(C[b''],den),variance(C,den)
def upper(data):
    # Accumulate actual six and seven, with the shared six branch merged first.
    counts=Counter();oriented=Counter();acc=Counter();maxima={}
    T=10**54
    digest=hashlib.sha256()
    with lift.tempfile.TemporaryDirectory(prefix='tirg-trivis-')as p:
        a=lift.compile_lift(Path(p))
        try:
            for batch in lift.run_api(a,data):
                digest.update(batch)
                for w,n,v,_,hits,o,_ in lift.row.iter_unpack(batch):
                    H=w[:n];assert n in(6,7)
                    x=int.from_bytes(v,'little',signed=True)
                    counts[n]+=1;oriented[n]+=o
                    if not x:continue
                    m=n,H.count(61)
                    if m not in maxima or abs(maxima[m][1])<abs(x):maxima[m]=(H,x)
                    k=1;r=1
                    for i in range(1,n):
                        r=r+1 if H[i]==H[i-1]else 1
                        k*=r
                    a1=x*x*k*500**n
                    b1=o*prod(z.q[i]for i in H)*lift.scale**2
                    acc[n]+=(T*a1+b1-1)//b1
        finally:
            a.done()
            if lift.os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(a._handle)
    from verify_lift import reverse
    for H,x in maxima.values():assert reverse(H,data)==x
    info=read('density_phase_audit/counts')
    for i in counts:
        assert counts[i]==info['orbit'][i] and oriented[i]==info['oriented'][i]
    return {n:F(x,T)for n,x in acc.items()},dict(counts=counts,oriented=oriented,
              reverse_checks=len(maxima),sha256=digest.hexdigest())
def run():
    S=current()
    assert S[b'']==labels()['J2'][b'']
    sigma=F(read('density_mark_center/mass_checked')['sigma'])
    mat=st.Matrix()
    data=get(mat,S)
    m,parts=low(mat,S,data)
    assert all(i<=5 for i in parts)
    print('Center, low norms',float(m),[float(sqrt(v))for v in parts.values()],flush=True)
    cost,extra=upper(data)
    parts.update(cost)
    err=sigma*sqrt(sum(parts.values()))
    ans=dict(controls=len(data),source=Counter(map(len,S)),mean=high(S[b'']),center=[lo(m),high(m)],
             rank_rms={j:high(sqrt(v))for j,v in sorted(parts.items())},upper_rows=extra,
             error=high(err),limits=[lo(m-err),high(m+err)])
    return json.loads(json.dumps(ans))
if __name__=='__main__':
    res=run()
    print(json.dumps(res,indent=1))
    if '--store'in sys.argv:
        with (here/'direct.json').open('x')as t:json.dump(res,t,indent=1);t.write('\n')
    else:assert res==read('density_tri_visible/direct')
