"""Time-node majorants for high D3 order (7,8) without an eigensolver."""
import os,sys
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
from pathlib import Path
import numpy as np
from fractions import Fraction as F
from itertools import product
from math import factorial as fac,comb,ceil
from collections import defaultdict
import json,hashlib
root=Path(__file__).resolve().parent
hooks=((4,0),(3,0),(3,1),(2,1),(2,2),(1,2),(1,3))
branches=((7,3),(8,3),(7,2))
modes={'a':88,'c':98,'d':29}
family={'da':['dac','da'],'dc':['dc'],'dd':['ddc','dd'],'ac':['ac']}
low=[0,1,1,1,1,1,4,2,1,0,0]
def op(m):
    sphere=[sum(x*x for x in k)for k in product(range(-3,4),repeat=3)if sum(x*x for x in k)<=9]
    assert len(sphere)==123
    q=[F('2.974')+9*k for k in sphere]
    b0=-F('.824')-F('.824')**3/6+sum((F('.18')*k-F('.412'))/v for k,v in zip(sphere,q))
    b1=F('1.974')-F('.824')**2/2-sum(F(1,2)/v for v in q)
    x=[(m-a+b,j,F(fac(m-a+b)*fac(m),fac(m-a)**2))for j,(a,b)in enumerate(hooks)]
    return x+[(m-2,7,123*m*(m-1)*b1*b1),(m-1,7,m*F('2.974')*b0*b0),(m,7,m*m*b1*b1)]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def check_counts():
    worst=F()
    for K in product([0,1,2,3,4,5,6,8,9],repeat=3):
        v=[(1487+4500*k)*(-206+45*(sum(K)-2*k))for k in K]
        for a in range(1,4):
            assert sum(v[:a])
            worst=max(worst,F(sum(map(abs,v[:a])),abs(sum(v[:a]))))
    assert worst<16000
    depth=sum(comb(122+j,j)*2**j for j in range(4))
    assert depth<2600000
    sizes={}
    for E in ('da','dc','ac','dd','ddc','dac'):
        v=json.loads((root.parent/'density_ou_guard'/(E+'_scalar.json')).read_bytes())['meta']
        sizes[E]=v['records']
        assert sizes[E]<1_000_000
    return dict(conditional=str(worst),force=depth,words=sizes)
def metrics(A,L,G,B,tilt,eps=None):
    # Time columns are blocked by individual 10-node label. Retain the old
    # Frobenius-scale weighting across all labels for comparability.
    r=G.shape[2];N=len(L[0])//10
    assert G.shape==B.shape==(3,64,r,r,8)and L.shape==(189,10*N,r) and r<=24
    assert all(np.isfinite(a).all()and abs(a).max()<=1 for a in (B,G,L))
    assert np.array_equal(B,B.swapaxes(2,3)) and np.array_equal(G,G.swapaxes(2,3))
    if eps is None:eps=5e-7 if tilt else 5e-9
    parity=int('a'in A or 'c'in A) if A!='ac'else 0
    out=np.zeros((3,8,N,10,10))
    radius=np.zeros((3,8,N,10))
    for t,(m,b)in enumerate(branches):
        T=L[54:117]if m==7 else L[117:]
        for k in range(64):
            I=G[t,k].transpose(2,0,1)
            J=B[t,k].transpose(2,0,1).copy()
            if not I.any():
                assert not J.any()
                continue
            y=np.arange(max(k,1),min(9*m,k+9*b)+1)
            y=y[y%2==parity]
            assert len(y)
            P=T[y-1]
            Z=(np.concatenate((P[:1]+P[-1:],np.diff(P,axis=0)),axis=0)*.5).reshape(len(y),N,10,r)
            d=I.diagonal(axis1=1,axis2=2)
            assert np.all(d>=0.)
            assert (abs(J)<=16*np.sqrt(d[:,:,None]*d[:,None,:])).all()
            J[:,np.arange(r),np.arange(r)]+=r*eps*d
            M=Z.reshape(-1,r)
            diag=(r*d@(M*M).T).reshape(8,len(y),N,10)
            M=(M@J).reshape(8,len(y),N,10,r)
            term=M@Z.swapaxes(-1,-2)[None]
            trace=term.diagonal(axis1=-1,axis2=-2).sum((2,3))
            c=np.maximum(np.sqrt(np.maximum(0,trace)),1.e-60)
            w=c.sum(axis=1)[:,None]/c
            assert np.isfinite(w).all()and w.max()<1.e70
            out[t]+=(w[:,:,None,None,None]*term).sum(axis=1)
            radius[t]+=(w[:,:,None,None]*diag).sum(axis=1)
    result=defaultdict(list)
    for t,(m,b)in enumerate(branches):
        for n,j,a in op(m):
            H=(out[t,j]+out[t,j].swapaxes(1,2))*(float(a)*.5)
            if eps:
                H[:,np.arange(10),np.arange(10)]+=float(a)*1.e-9*radius[t,j]+1.e-98
            result[n].append(H)
    return result
def assemble(work):
    path=root.parent/'density_bern_two/forms.npz'
    data={};layout={};files={}
    with np.load(path)as old:
        for A,EE in family.items():
            for E in EE:
                suffix=E+'_'+A+'.npz'
                tag=work/('angles_'+suffix)
                files[tag.name]=sha(tag)
                with np.load(tag)as inp:
                    L=inp['L'];G=inp['G'];names=inp['labels'].tolist()
                for mark in [None,*sorted(set(modes[s]for s in A)|set(122-modes[s]for s in A))]:
                    if mark is None:B=G
                    else:
                        p=work/('mark'+str(mark)+'_'+suffix)
                        files[p.name]=sha(p)
                        with np.load(p)as tilted:B=tilted['M']
                    blocks=metrics(A,L,G,B,mark is not None)
                    for j,s in enumerate(names):
                        h=modes[s[1]]
                        if mark is not None and mark not in (h,122-h):continue
                        row=(0 if mark is None else int(mark!=h)+1)
                        for n in range(1,11):
                            k=f'{s}_{row}_{n}'
                            layout[k]=low[n]
                            if k not in data:data[k]=[]
                            data[k].extend(X[j]for X in blocks[n])
                print(A,E,len(names),flush=True)
        assert len(data)==990 and set(data)==set(old.files)
        for k,z in data.items():
            a=np.array(z).reshape(-1,10,10)
            before=old[k][layout[k]:]
            assert before.shape==a.shape, (k,before.shape,a.shape)
            data[k]=a
    return data,layout,files
def diagnose(data,layout):
    def norms(a):
        x=a.diagonal(axis1=1,axis2=2)
        return np.sqrt(np.maximum(x,0.)).sum(0)
    delta=np.zeros(3);prev=np.zeros(3);new=np.zeros(3);maxrate=0.
    mineig=1.;minrel=1.
    with np.load(root.parent/'density_bern_two/forms.npz')as old:
        for k,a in data.items():
            if not len(a):continue
            tag=int(k.split('_')[1])
            z=old[k][layout[k]:]
            y=norms(a);x=norms(z)
            delta[tag]+=float(sum((y-x)**2));new[tag]+=float(sum(y*y));prev[tag]+=float(sum(x*x))
            maxrate=max(maxrate,float(max(y/(x+1e-9))))
            u=np.linalg.eigvalsh(a)[:,0];mx=np.abs(a).max((1,2))
            mineig=min(mineig,min(u));minrel=min(minrel,min(u/mx))
    return dict(ratio=(np.sqrt(new/prev)).tolist(),change=np.sqrt(delta).tolist(),size=np.sqrt(prev).tolist(),
                maxratio=float(maxrate),mineig=float(mineig),minrel=float(minrel))
if __name__=='__main__':
    data,layout,files=assemble(Path(sys.argv[1]))
    out=dict(count=check_counts(),diagnostic=diagnose(data,layout),sha256=files)
    print(out['count'],out['diagnostic'])
    path=root/'high.npz'
    if '--write'in sys.argv:
        with path.open('xb')as f:np.savez_compressed(f,**data)
        for name,x in [('layout',layout),('audit',out)]:
            with (root/(name+'.json')).open('x')as f:json.dump(x,f,sort_keys=True,indent=1);f.write('\n')
    if path.exists():
        assert layout==json.loads((root/'layout.json').read_bytes())
        assert files==json.loads((root/'audit.json').read_bytes())['sha256']
        with np.load(path)as z:
            for k,a in data.items():np.testing.assert_allclose(a,z[k],rtol=5.e-13,atol=1e-70)
