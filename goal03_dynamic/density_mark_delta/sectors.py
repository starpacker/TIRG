"""Compute per-shape ten-node spectra for analyzing temporal transfers."""
from prepare import *
def run(space):
    D=groups(space)
    N=e.Nodes(10)
    W=j.spectra()
    by={}
    with (space/'staticmark_Q').open('xb')as f:
        for (i,s),H in D.items():
            X=sorted(set(x for key,G in H for x in G))
            for key,t,B in j.grams(H,X,j.stab((i,)+s),W,{'all':j.variants['all']}):
                f.write(B.astype('<f8').tobytes())
                by[j.shape_name(*key)]=j.cost(N,key,B)
            print(''.join(j.abc[x]for x in (i,)+s),j.account(by)['total'],flush=True)
    assert abs(j.account(by)['total']-j.read('density_mark/joint10.json')['all']['total'])<1.e-7
    print(sorted(by.items(),key=lambda x:-x[1][0])[:12],flush=True)
if __name__=='__main__':run(Path(sys.argv[1]))
