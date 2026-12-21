"""Single ten-node propagation for the conditional histories and the signed endpoint."""
import sys,json,struct
from pathlib import Path
here0=Path(__file__).resolve().parent
sys.path.insert(0,str(here0.parent/'density_mark'))
import endpoint2 as e
import joint as j
import numpy as np
def prepare(space):
    N=e.Nodes(10)
    P=e.Propagate(N).all(e.inputs(N))
    d,W,S,R=e.interface(P)
    print(d,flush=True)
    with (space/'staticmark_WSR.json').open('x',encoding='ascii')as f:
        json.dump(e.columns(W,S,R),f,separators=(',',':'));f.write('\n')
    with (space/'staticmark_H').open('xb')as f:
        for (i,s,k),G in P.G.items():
            f.write(bytes([e.idx[i],k,len(s)]+[t for v,r in s for t in [e.idx[v],r]]))
            f.write(struct.pack('<I',len(G)))
            for H,x in G.items():
                assert x.shape==(3,10)
                f.write(bytes([len(H)])+e.enc(H)+x.astype('<f8').tobytes())
def groups(space):
    A={}
    with (space/'staticmark_H').open('rb')as f:
        while rec:=f.read(3):
            v,k,n=rec
            S=tuple((e.modes[x],r)for x,r in struct.iter_unpack('BB',f.read(2*n)))
            i=e.modes[v]
            K=(i,tuple(x for x,r in S))
            H=A.setdefault(K,[])
            B={}
            H.append(((i,S,k),B))
            for t in range(int.from_bytes(f.read(4),'little')):
                h=tuple(e.modes[x]for x in f.read(f.read(1)[0]))
                B[h]=np.frombuffer(f.read(240),'<f8').reshape((3,10))
    assert sum(len(x)for x in A.values())==84
    return A
if __name__=='__main__':prepare(Path(sys.argv[1]))
