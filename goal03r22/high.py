"""Unweighted derivative prices for displacement near the ultraviolet edge."""
from sharp import *
from concurrent.futures import ThreadPoolExecutor
seed=int((home/'seed.txt').read_text().strip(),16)
def part(j):
    z=sample(np.random.default_rng(np.random.SeedSequence(seed,spawn_key=(j,))),512)
    def group(z):
        pad=np.zeros((len(z),124),complex)
        pad[:,:123]=z
        a=np.ascontiguousarray(z.T)
        zz=(square@(a[ii]*a[jj])).T
        G=np.ascontiguousarray(-.5*zz[:,h.diff[A]]+pad[:,shift]*h.grad[A])
        G[:,rows,A]+=2
        return bound(G@G.conj().transpose(0,2,1))
    return np.concatenate([group(x) for x in np.array_split(z,8)])
if __name__=='__main__':
    start=time.perf_counter()
    out=[]
    with ThreadPoolExecutor(4) as pool:
        for j,v in enumerate(pool.map(part,range(352))):
            out.extend(v)
            if j%32==0:print(j,np.mean(out),time.perf_counter()-start,flush=True)
    np.save(home/'high.npy',out)
