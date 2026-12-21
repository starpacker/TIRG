"""Moving-weight price floor from the two highest occupied parity levels."""
from floor import *
def end_two(E,read):
    if not read:return np.ones(10)
    qprod=prod(iv[idx[k]]for k in read)
    w=np.zeros(10)
    if len(read)==1:
        w[6:8]=.5
        w[8:]=1.
    else:
        assert len(read)==2
        G=f.stab((active(E),))
        d=max(len(set(sym[list(G),idx[t]]))for t in read)
        # Keep a small part of the highest-order gain. Uniform over either parity.
        for m in [6,7]:
            b=(m+2)/d
            w[m]=1./(2+b/.84)
        w[8:]=.16
    return qprod*w
def check():
    for n in range(11):
        for excess in range(n+1):
            rank=(n-excess)//2+1
            a=np.arange(rank)
            J=np.diag(2*a+1.+excess)
            r=np.sqrt(a[1:]*(a[1:]+excess))
            J+=np.diag(r,k=1)+np.diag(r,k=-1)
            J[-1,-1]-=1.
            if rank>1:J[-2,-2]-=.5
            assert np.linalg.eigvalsh(J)[0]>=-1.e-12
def run(data):
    check()
    result=price0(data,end_two)
    print(result['movement'])
    return result
if __name__=='__main__':
    data=json.loads((site0/'dual.json').read_bytes())
    result=run(data)
    p=site0/'laguerre.json'
    if '--store'in sys.argv:
        with p.open('x')as g:json.dump(result,g,indent=1);g.write('\n')
    else:
        old=json.loads(p.read_bytes())
        for n in ['direct','movement']:np.testing.assert_allclose(result[n]['matrix'],old[n]['matrix'],rtol=1.e-8)
