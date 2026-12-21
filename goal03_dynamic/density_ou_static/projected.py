"""Exact rational check of the projected Poisson correction against the fixed live array."""
from pathlib import Path
import os,sys
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent/'density_mark_project'))
import run as r
from math import prod,factorial,ceil,isqrt
from fractions import Fraction as F
import gzip,json,tempfile,hashlib
import numpy as np
def read(s):
    return json.loads((root.parent/(s+'.json')).read_bytes(),parse_float=lambda x:F(float(x)))
def ht(x):
    return hashlib.sha256(x).hexdigest()
def up(x):
    a=ceil(x*10**22)
    return ('-' if a<0 else '')+str(abs(a)//10**22)+'.'+str(abs(a)%10**22).zfill(22)
def sqrt(x):
    y=isqrt(x*10**48//1)
    return F(y+(y*y<x*10**48),10**24)
def refresh(art,dst):
    with tempfile.TemporaryDirectory(prefix='tirg-low-mark-')as tmp:
        api=r.library(tmp)
        try:
            r.setup(api)
            low=r.initial(api,art,5,5)
            assert len(low)==11593
            print('low terms',len(low),flush=True)
        finally:r.close(api)
    baseline=r.read('density_mark_project/move5')
    values,check=r.control(low)
    assert check==baseline['low'],(check,baseline['low'])
    print('reference',check,flush=True)
    with dst.open('xb')as f:f.write(gzip.compress(low.tobytes()+values.tobytes(),compresslevel=6,mtime=0))
def aligned(arr):
    row=[]
    for z in arr:
        x=F(float(z))*(1<<190)
        assert x.denominator==1
        row.append(int(x))
    return row
def verify(path):
    a=gzip.decompress(path.read_bytes())
    raw=np.frombuffer(a,dtype=r.pair)
    assert len(raw)==23185
    low=raw[:11593];val=raw[11593:]
    M=r.st.Matrix();c=r.c;cols=M.cols
    assert np.array_equal(val['tag'],[r.tag(h)for h in cols[1:]])
    inputs=dict(zip(low['tag'].tolist(),aligned(low['live'])))
    x=aligned(val['live'])
    out=[inputs[r.tag(h)]*c.B for h in cols]
    for y,col in zip(x,M):
        for j,t in col:out[j]+=t*y
    den=c.B*(1<<190)
    neg=[F()]*6;grad=[F()]*6;G=10**62
    for h,y,u in zip(cols[1:],out[1:],x):
        m=len(h);w=F(c.mul(h)*500**m,c.orbit(h)*prod(c.q[j]for j in h))
        q=F(c.rate(h),500)
        neg[m]+=F(ceil(G*w*y*y/(q*den**2)),G)
        grad[m]+=F(ceil(G*w*q*u*u/2**380),G)
    center=F(out[0],den)
    return dict(sha256=ht(a),matrix=ht(r.st.path.read_bytes()),center=[str(F(-ceil(-center*10**22),10**22)),up(center)],
      residual=up(sqrt(sum(neg))),grad=[up(sqrt(v))for v in grad],rows=len(out))
if __name__=='__main__':
    path=root/'trial.gz'
    if '--refresh'in sys.argv:refresh(Path(sys.argv[1]),path)
    out=verify(path)
    print(json.dumps(out,indent=1))
    json0=root/'projected.json'
    if '--write'in sys.argv:
        with json0.open('x')as f:json.dump(out,f,indent=1);f.write('\n')
    assert out==json.loads(json0.read_bytes())
