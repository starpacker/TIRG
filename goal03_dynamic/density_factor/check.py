"""Analytic deterministic tests for the shifted fixed-point certificate."""
import json,sys,tempfile
import numpy as np
import factor as f

Q = 1 << 40
def small():
    def call(a, expected, **kwargs):
        arr = np.array(a, dtype=np.int64)
        old = arr.copy()
        report = {}
        assert f.factor(arr, report=report, **kwargs) is expected
        assert np.array_equal(arr, old)
        if expected:
            assert 0 <= report['max_row'] < report['limit']
            assert report['lower_numerator'] > 0
        else:
            assert not report
        return report
    delta = 1 << (40-18)
    call([[Q]],True)
    call([[delta+1]],True)
    call([[delta]],False)
    call([[delta-1]],False)
    call([[0]],False)
    call([[-Q]],False)
    call([[Q,0],[Q,Q]],False)
    call([[Q,0],[Q+1,Q]],False)
    call([[Q,0],[Q-1,Q]],False) # SPD but the requested shift is too large.
    call([[Q,0],[Q-delta-1,Q]],True)
    call([[Q,0],[-(1<<63),Q]],False)
    call([[(1<<63)-1]],True,shift=9)
    call([[Q]],False,shift=41)
    call([[Q]],False,shift=-1)
    call([[Q]],False,bits=37)
    call([[Q]],False,block=0)
    call([[Q,Q]],False)
    assert f.factor(np.eye(2)) is False
    # A rank-one update, one very large diagonal, poison in the upper triangle.
    x = np.array([1,-2,1,-3,-1,2,7,11,-14,16,13,-19,9,-8,10,4,-3],dtype=np.int64)
    a = np.eye(len(x),dtype=np.int64)*Q + np.outer(x,x)*(Q//1024)
    a[2,2] += 999*Q
    a[np.triu_indices(len(x),1)] = -(1<<63)
    r = call(a,True,block=5)
    assert r == call(a,True,block=5,integer=True)
    assert r['bits']==32
    a[:] = np.tril(a)
    assert r == call(a,True,block=5)
    return r


def product():
    # Check signed carries with Python arbitrary-width integers, using deliberately
    # large limb sums and cancellation. No dependence on the proposal.
    n = 8192
    base, half = f.BASE, f.HALF
    i = np.arange(n,dtype=np.int64)
    h = np.stack([i*0-half,i*0+half,((7919*i+17)%base)-half])
    l = np.stack([i*0-half,i*0-half,((8543*i+9)%base)-half])
    for dtype in (np.int64,np.float64):
        p = tuple(x.astype(dtype) for x in (h,l,h+l))
        high,low=f._product(p,p)
        rows = (h*base+l).tolist()
        for j,x in enumerate(rows):
            for k,y in enumerate(rows):
                expected=sum(u*v for u,v in zip(x,y))
                assert int(high[j,k])*base**2+int(low[j,k])==expected
    # Threshold equality fails even if the trial itself is exact arithmetic.
    limit = 1 << 54
    for d in (limit-1,limit,limit+1,0,-limit+1,-limit,-limit-1):
        t,r=divmod(-d,base**2)
        b,c=f._absolute(np.array([[0]],dtype=np.int64),
                   (np.array([[t]],dtype=np.int64),np.array([[r]],dtype=np.int64)),36,18)
        assert (int(b[0,0])<<38)+int(c[0,0])==abs(d)
        assert f._accumulate([0],0,(b,c),1,limit)==(abs(d)<limit)
    return dict(max_dot=2**51,products=18,threshold_tests=7)


def oracle():
    # Reconstruct every MM entry, every signed residual and every row total
    # independently using Python integers including the original powers of two.
    n, block, shift = 37, 7, 12
    delta = 1 << (40-shift)
    totals = {}
    for bits in (20,27,31,36):
        scale = 1 << (2*bits-40)
        t = 1 << bits
        x = [[0 if j>i else t if i==j else ((i+17)*(j+7)*9182381 % (t//4))-t//8
              for j in range(n)] for i in range(n)]
        p = [[sum(a*b for a,b in zip(u,v)) for v in x] for u in x]
        g = np.full((n,n),-(1<<63),dtype=np.int64)
        for i in range(n):
            for j in range(i+1):
                g[i,j] = p[i][j]//scale + (i==j)*delta + ((i+j)%23)-11
        expected=max(sum(abs((int(g[max(i,j),min(i,j)])-(i==j)*delta)*scale-p[i][j])
                         for j in range(n)) for i in range(n))
        a = np.array(x,dtype=np.float64)/t
        assert f._quantize(a,block,bits,1.0)==bits
        r = {}
        for integer in (False,True):
            assert f._check(g,a,block,bits,shift,integer,r)
            assert r['max_row']==expected and r['limit']==delta*scale
        totals[bits] = expected
        g[-1,0] -= 2*delta
        assert not f._check(g,a,block,bits,shift,False,r)
    return totals


def big(n):
    assert 1<=n<=4000
    with tempfile.TemporaryFile() as fp:
        fp.truncate(8*n*n)
        a = np.memmap(fp, mode='r+', dtype=np.int64, shape=(n,n))
        # G=diag(d)+uu^T/256, d_i>=1 and max d_i=1000.
        u = (np.arange(n,dtype=np.int64)*313 % 7)-3
        for k in range(n):
            a[k,:k+1]=u[k]*u[:k+1]*(Q//256)
            a[k,k]+=1000*Q if k%127==0 else Q+(k%17)*(Q//32)
            a[k,k+1:]=-(1<<63)
        r={}
        assert f.factor(a,shift=12,report=r) is True
        assert r['bits']==32
        # Flip an off-diagonal near the last block to create a negative minor.
        a[-1,-2]=2010*Q
        assert f.factor(a,shift=12) is False
        del a
    return dict(n=n,shift=12,negative_minor_rejected=True,**r)

if __name__=='__main__':
    assert __debug__
    x = dict(products=product(),small=small(),oracle=oracle())
    if '--large' in sys.argv:
        x['large']=big(3889)
    print(json.dumps(x,indent=1))
