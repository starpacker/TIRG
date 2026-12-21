"""Assemble the complete static plus terminal orbit source, eliminate ranks 1 to 5."""
import numpy as np,json,sys
from pathlib import Path
from hashlib import sha256
here=Path(__file__).resolve().parent
pair=np.dtype([('tag','u8'),('live','f8'),('full','f8'),('update','f8')])
field=np.dtype([('tag','u8'),('a','f8'),('b','8f8'),('z','f8')])
def digest(p):return sha256(p.read_bytes()).hexdigest()
import subprocess,gzip
def packh(h):
    tag=0
    for i in h:tag=128*tag+i
    return tag+(len(h)<<56)
def inputs(path):
    sys.path.insert(0,str(here.parent/'density_triad'))
    import solve
    st=solve.st;c=st.c
    grid=solve.grid
    rows=st.s.selection()
    old=st.s.selection
    try:
        st.s.selection=lambda:rows
        coeff=solve.inputs(True)
    finally:st.s.selection=old
    for h,(a,b)in rows[0].items():
        if len(h)<6:
            assert h not in coeff
            coeff[h]=(a*grid*10**6//1,-(-b*grid*10**6//1))
    info=json.loads((here/'push.json').read_bytes())
    assert digest(path)==info['sha256']
    A=np.memmap(path,dtype=pair,mode='r')
    data={int(v['tag']):(float(v['live']),float(v['full']))for v in A[A['tag']<(6<<56)]}
    M=st.Matrix()
    return st,M,coeff,data,info
def invert(path,dest):
    st,M,coeff,data,info=inputs(path)
    c=st.c;grid=st.grid
    x=json.loads((here.parent/'density_all_pre/low.json').read_bytes())
    y=json.loads((here.parent/'density_all_pre/five.json').read_bytes())
    check=np.r_[sum(np.array(v)for v in x['pre_by_group'].values()),y['fifth']]
    actual=np.array([data.get(packh(h),(0,0))[0]for h in M.cols])
    ws=np.array([(c.mul(h)*500**len(h)/(c.orbit(h)*st.r.prod(c.q[i]for i in h)))**.5 if h else 1 for h in M.cols])
    error=(actual-check)*ws
    assert np.linalg.norm(error)<1e-8,np.linalg.norm(error)
    assert set(coeff)<=set(M.cols)
    full={h:(round(grid*data.get(packh(h),(0,0))[1]),)*2 for h in M.cols}
    change=st.join(full,coeff)
    trial=M.solve(change)
    residual=np.array([sum(change[h])/(2*grid)for h in M.cols])
    rates=np.array([c.rate(h)/500. for h in M.cols[1:]])
    def prices(arr):
        vals=(arr*ws)**2
        return [arr[0],np.linalg.norm(arr[1:]*ws[1:]),np.sqrt((vals[1:]/rates).sum())]
    center=prices(residual)
    n=len(M.cols)
    tab=np.array([x/c.B for x in M.table])
    mat=st.r.csc_matrix((tab[M.codes],M.inds,M.ptr),shape=(n,n-1))
    residual+=mat@np.array([trial[h]/grid for h in M.cols[1:]])
    assert prices(residual)[1]<1e-8
    out=np.zeros(n-1,dtype=field)
    out['tag']=[packh(h)for h in M.cols[1:]]
    out['z']=[trial[h]/grid for h in M.cols[1:]]
    with dest.open('xb')as f:out.tofile(f)
    return dict(source_orbits=len(coeff),source=info['sha256'],matches=len(data),diff_l2=np.linalg.norm(error),
        gamma_live=actual[0],pre=prices(np.array([data.get(packh(h),(0,0))[1]for h in M.cols])),
        combined=center,trial=prices(residual),control=digest(dest))
if __name__=='__main__':print(json.dumps(invert(*map(Path,sys.argv[1:3])),indent=1))
