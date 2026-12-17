"""Cold replay of three complete block fingerprints with independent spot checks."""
from pathlib import Path
from hashlib import sha256
from fractions import Fraction as F
import rows as r
from rows import np
def verify():
    path=Path(__file__).with_name("opposite.npz")
    assert sha256(path.read_bytes()).hexdigest()=="0222b1da8a22c39e02746e91b3bc730b410cc31b075bbbb99580744d7ee6bd0a"
    q1,point=r.prepare()
    q2,fn=r.cone()
    with np.load(path) as data:
        assert np.array_equal(data['j'],np.arange(256))
        assert sum(map(int,data['lower']))==-606536441380726
        assert data['hits'].sum()==0
        for j in [0,137,255]:
            gen=np.random.Generator(np.random.PCG64DXSM(np.random.SeedSequence([r.seed,j])))
            digest=sha256()
            total=0
            max_diff=0.
            for i in range(128):
                t=r.pair2(point(r.field(gen,512)))
                if i in (0,127):
                    npval=r.small(t,r.a,r.b,r.k,r.tau,r.L,r.T,r.x0,r.n)[0]
                    max_diff=max(max_diff,np.max(np.abs(fn(t)-npval)))
                y=r.prices(t,fn)
                assert np.max(y)<1.
                eps=np.log1p(-.95*(y*(1+1e-6)+1e-8)/62)-2e-12
                z=np.floor(eps*2**44).astype(np.int64)
                total+=sum(map(int,z))
                digest.update(z.tobytes())
            assert max_diff<1e-10
            assert digest.hexdigest()==data['sha'][j] and total==data['lower'][j]
            print(j,total,digest.hexdigest(),max_diff,flush=True)
        price=(F('7.70')+F(606536441380726,2**44))*62/F('.95')/(2**24)/F('1.273')
        tail=F(2559,1000)**10*9**9/(10**10*8**9)
        assert price+tail<F('.000132360765690')
        print('exact static upper',price+tail)
if __name__=='__main__':verify()
